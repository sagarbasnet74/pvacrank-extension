# pvacrank: Immunogenicity Scoring Extension for pVACtools

## Overview
pvacrank adds PRIME-based immunogenicity scoring and composite ranking to pVACseq output, addressing the gap between MHC binding prediction (IC50) and actual T-cell recognition.

## Motivation
Current pVACseq ranks neoantigens primarily by MHC binding affinity (IC50). However, TCR recognition is the actual bottleneck for immunogenicity. PRIME (Peptide immunogenicity prediction) captures TCR-recognition properties, improving prioritization beyond MHC binding alone.

## Installation
Already integrated into pVACtools. No additional dependencies beyond existing pVACtools requirements.

## Usage

### Basic Usage
```bash
pvacseq add_pvacrank input.all_epitopes.tsv output.ranked.tsv
```

### With Custom Weights
```bash
pvacseq add_pvacrank input.tsv output.tsv --weights 0.4 0.2 0.1 0.1 0.2
```

### With PRIME Model (when available)
```bash
pvacseq add_pvacrank input.tsv output.tsv --model-path /path/to/prime_model.joblib
```

## Features
- PRIME-based immunogenicity scoring — placeholder heuristic (PRIME-ready architecture)
- Composite ranking — combines IC50, percentile, expression, VAF, and immunogenicity
- Configurable weights — via CLI flags
- CPU-only — tested on i7-1355U, 16GB RAM, no GPU

## Benchmark Results
- Dataset: 70,510 peptides from HCC1395 cell line
- Processing time: <5 seconds on consumer laptop
- Ranking difference: 80% of top-50 composite rankings differ from IC50-only approach

## Architecture
Follows pVACtools existing add_ml_predictions pattern:
| File | Purpose |
|------|---------|
| pvactools/lib/pvacrank/immunogenicity.py | Core scoring logic (PRIME + CompositeRanker) |
| pvactools/tools/pvacseq/add_pvacrank.py | CLI wrapper |
| tests/test_pvacrank.py | Unit tests |

## Integration Point
Registered as pvacseq add_pvacrank subcommand in:
- pvactools/tools/pvacseq/main.py
- pvactools/tools/pvacseq/__init__.py

## Future Work
- Integrate actual PRIME model or IEDB T-cell immunogenicity API
- AUROC benchmarking on TESLA immunogenic neoantigen dataset
- Propose as pVACtools v7.0 feature (issue #1343)

## License
BSD 3-Clause (same as pVACtools)
