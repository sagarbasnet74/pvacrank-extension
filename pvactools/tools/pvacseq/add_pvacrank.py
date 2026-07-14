import os
import sys
import argparse

from pvactools.lib.pvacrank import run_pvacrank


def define_parser():
    parser = argparse.ArgumentParser(
        "pvacseq add_pvacrank",
        description="Add PRIME-based immunogenicity scores and composite ranking to pVACseq output.",
    )
    
    parser.add_argument(
        "input_file",
        help="Input TSV file (e.g., .all_epitopes.aggregated.tsv or filtered output)",
    )
    parser.add_argument(
        "output_file",
        help="Output TSV file with immunogenicity_score and composite_rank columns",
    )
    parser.add_argument(
        "--model-path",
        help="Path to PRIME model file (joblib). If not provided, uses heuristic scoring.",
        default=None,
    )
    parser.add_argument(
        "--weights",
        nargs=5,
        type=float,
        metavar=('IC50', 'PERCENTILE', 'EXPRESSION', 'VAF', 'IMMUNOGENICITY'),
        help="Custom weights for composite ranking (must sum to ~1.0)",
        default=None,
    )
    parser.add_argument(
        "--ic50-max",
        type=float,
        default=500,
        help="Max IC50 value for normalization (default: 500)",
    )
    
    return parser


def main(args_input=sys.argv[1:]):
    # Called from pvacseq main.py with args_input as list of remaining args
    # or standalone with sys.argv[1:]
    parser = define_parser()
    args = parser.parse_args(args_input)
    
    weights = None
    if args.weights:
        keys = ['ic50', 'percentile', 'expression', 'vaf', 'immunogenicity']
        weights = dict(zip(keys, args.weights))
    
    run_pvacrank(
        args.input_file,
        args.output_file,
        weights=weights,
        model_path=args.model_path,
    )


if __name__ == "__main__":
    main()
