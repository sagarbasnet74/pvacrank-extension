import unittest
import tempfile
import os
import pandas as pd
from pvactools.lib.pvacrank import PRIMEScorer, CompositeRanker, run_pvacrank


class TestPRIMEScorer(unittest.TestCase):
    def test_heuristic_score(self):
        scorer = PRIMEScorer()
        score = scorer.score("SIINFEKL")
        self.assertGreaterEqual(score, 0)
        self.assertLessEqual(score, 1)
    
    def test_score_dataframe(self):
        df = pd.DataFrame({
            'MT Epitope Seq': ['SIINFEKL', 'GILGFVFTL'],
            'HLA Allele': ['HLA-A*02:01', 'HLA-A*01:01'],
        })
        scorer = PRIMEScorer()
        result = scorer.score_dataframe(df)
        self.assertIn('immunogenicity_score', result.columns)
        self.assertEqual(len(result), 2)


class TestCompositeRanker(unittest.TestCase):
    def test_rank(self):
        df = pd.DataFrame({
            'MT Epitope Seq': ['A', 'B', 'C'],
            'Best MT IC50 Score': [50, 500, 150],
            'Best MT Percentile': [0.5, 5.0, 2.0],
            'Gene Expression': [100, 10, 50],
            'Tumor DNA VAF': [0.5, 0.1, 0.3],
        })
        scorer = PRIMEScorer()
        df = scorer.score_dataframe(df)
        ranker = CompositeRanker()
        result = ranker.rank(df)
        self.assertIn('composite_score', result.columns)
        self.assertIn('composite_rank', result.columns)
        self.assertEqual(result.iloc[0]['composite_rank'], 1)  # Best should be rank 1


class TestRunPvacrank(unittest.TestCase):
    def test_end_to_end(self):
        # Create minimal test input
        with tempfile.NamedTemporaryFile(mode='w', suffix='.tsv', delete=False) as f:
            f.write("MT Epitope Seq\tBest MT IC50 Score\tBest MT Percentile\tGene Expression\tTumor DNA VAF\n")
            f.write("SIINFEKL\t50\t0.5\t100\t0.5\n")
            f.write("GILGFVFTL\t500\t5.0\t10\t0.1\n")
            input_file = f.name
        
        with tempfile.NamedTemporaryFile(mode='w', suffix='.tsv', delete=False) as f:
            output_file = f.name
        
        try:
            run_pvacrank(input_file, output_file)
            result = pd.read_csv(output_file, sep='\t')
            self.assertIn('immunogenicity_score', result.columns)
            self.assertIn('composite_rank', result.columns)
            self.assertEqual(len(result), 2)
        finally:
            os.unlink(input_file)
            os.unlink(output_file)


if __name__ == '__main__':
    unittest.main()
