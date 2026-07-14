"""
pvacrank: Immunogenicity scoring and composite ranking for pVACtools.

Adds PRIME-based TCR-recognition scores and composite ranking
to pVACseq filtered output.
"""

import pandas as pd
import numpy as np
from pathlib import Path


class PRIMEScorer:
    """
    Placeholder PRIME scorer.
    
    PRIME (Peptide immunogenicity prediction) uses scikit-learn models
    trained on TCR recognition data. CPU-only, ~1ms/peptide.
    
    TODO: Replace with actual PRIME model or IEDB API call.
    """
    
    def __init__(self, model_path=None):
        self.model_path = model_path
        self.model = None
        if model_path and Path(model_path).exists():
            self._load_model()
    
    def _load_model(self):
        """Load PRIME model from disk."""
        import joblib
        self.model = joblib.load(self.model_path)
    
    def score(self, peptide, hla_allele=None):
        """
        Score a single peptide for immunogenicity.
        
        Returns float 0-1 where higher = more immunogenic.
        """
        if self.model is not None:
            features = self._extract_features(peptide, hla_allele)
            return float(self.model.predict_proba([features])[0][1])
        
        return self._heuristic_score(peptide)
    
    def _extract_features(self, peptide, hla_allele):
        """Extract features for PRIME model."""
        return [len(peptide), peptide.count('A'), peptide.count('V')]
    
    def _heuristic_score(self, peptide):
        """Simple heuristic when PRIME model unavailable."""
        length_score = 1.0 if 9 <= len(peptide) <= 10 else 0.7
        hydrophobic = sum(1 for aa in peptide if aa in 'VILFMWY')
        hydro_score = min(hydrophobic / len(peptide) * 2, 1.0) if len(peptide) > 0 else 0.0
        return (length_score + hydro_score) / 2
    
    def score_dataframe(self, df, peptide_col='MT Epitope Seq', 
                        hla_col='HLA Allele'):
        """
        Score all peptides in a DataFrame.
        
        Returns DataFrame with new 'immunogenicity_score' column.
        """
        scores = []
        for _, row in df.iterrows():
            score = self.score(row[peptide_col], row.get(hla_col))
            scores.append(score)
        
        result = df.copy()
        result['immunogenicity_score'] = scores
        return result


class CompositeRanker:
    """
    Composite ranker combining multiple features into a single score.
    
    Weights are configurable via CLI.
    """
    
    DEFAULT_WEIGHTS = {
        'ic50': 0.30,
        'percentile': 0.20,
        'expression': 0.20,
        'vaf': 0.15,
        'immunogenicity': 0.15
    }
    
    def __init__(self, weights=None, ic50_max=500):
        self.weights = weights or self.DEFAULT_WEIGHTS.copy()
        self.ic50_max = ic50_max
    
    def rank(self, df):
        """
        Compute composite rank for each row.
        """
        result = df.copy()
        
        # Handle NA values - fill with neutral/median values
        result['Best MT IC50 Score'] = pd.to_numeric(result['Best MT IC50 Score'], errors='coerce').fillna(self.ic50_max)
        result['Best MT Percentile'] = pd.to_numeric(result['Best MT Percentile'], errors='coerce').fillna(50)
        result['Gene Expression'] = pd.to_numeric(result['Gene Expression'], errors='coerce').fillna(0)
        result['Tumor DNA VAF'] = pd.to_numeric(result['Tumor DNA VAF'], errors='coerce').fillna(0)
        
        # Normalize IC50 (invert: lower is better)
        result['ic50_norm'] = 1 - (result['Best MT IC50 Score'].clip(0, self.ic50_max) / self.ic50_max)
        
        # Normalize percentile (invert: lower is better)
        result['percentile_norm'] = 1 - (result['Best MT Percentile'].clip(0, 100) / 100)
        
        # Normalize expression (higher is better)
        expr_max = result['Gene Expression'].max() or 1
        result['expression_norm'] = result['Gene Expression'].clip(0) / expr_max
        
        # Normalize VAF (higher is better)
        vaf_max = result['Tumor DNA VAF'].max() or 1
        result['vaf_norm'] = result['Tumor DNA VAF'].clip(0) / vaf_max
        
        # Immunogenicity already 0-1
        result['immunogenicity_norm'] = result.get('immunogenicity_score', 0.5).fillna(0.5)
        
        # Composite score
        result['composite_score'] = (
            self.weights['ic50'] * result['ic50_norm'] +
            self.weights['percentile'] * result['percentile_norm'] +
            self.weights['expression'] * result['expression_norm'] +
            self.weights['vaf'] * result['vaf_norm'] +
            self.weights['immunogenicity'] * result['immunogenicity_norm']
        )
        
        # Rank (1 = best) - handle NaN in composite_score
        result['composite_score'] = result['composite_score'].fillna(0)
        result['composite_rank'] = result['composite_score'].rank(ascending=False, method='min').astype(int)
        
        # Sort by rank
        result = result.sort_values('composite_rank')
        
        return result


def run_pvacrank(input_file, output_file, weights=None, 
                 model_path=None, peptide_col='MT Epitope Seq'):
    """
    Main entry point: read TSV, score, rank, write TSV.
    """
    print(f"Reading {input_file}...")
    df = pd.read_csv(input_file, sep='\t', na_values=["NA", "NaN", ""])
    
    print(f"Scoring {len(df)} peptides...")
    scorer = PRIMEScorer(model_path)
    df = scorer.score_dataframe(df)
    
    print("Computing composite ranks...")
    ranker = CompositeRanker(weights)
    df = ranker.rank(df)
    
    print(f"Writing {output_file}...")
    df.to_csv(output_file, sep='\t', index=False, na_rep='NA')
    print("Done.")
    
    return df
