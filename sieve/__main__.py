"""Entry point for `python -m sieve` and the `sieve` CLI command."""

import argparse
import sys


def main() -> None:
    parser = argparse.ArgumentParser(
        description="crispr-sieve: score CRISPR indel candidates from WGS data"
    )
    subparsers = parser.add_subparsers(dest="command")

    score_p = subparsers.add_parser("score", help="Score an indel TSV from find_edited_reads.py")
    score_p.add_argument("--input", required=True, help="Input TSV (find_edited_reads.py output)")
    score_p.add_argument("--edited-bam", required=True, help="Edited BAM/CRAM")
    score_p.add_argument("--control-bam", required=True, help="Control BAM/CRAM")
    score_p.add_argument("--reference", required=True, help="Reference FASTA")
    score_p.add_argument("--target-vcf", required=True, help="Target sites VCF")
    score_p.add_argument("--model", default="models/sieve.pkl", help="Trained model .pkl")
    score_p.add_argument("--output", required=True, help="Output enriched TSV")

    train_p = subparsers.add_parser("train", help="Train XGBoost classifier")
    train_p.add_argument("--features", required=True, help="Feature matrix TSV")
    train_p.add_argument("--output", default="models/sieve.pkl", help="Output model .pkl")

    args = parser.parse_args()
    if args.command is None:
        parser.print_help()
        sys.exit(0)

    if args.command == "score":
        from sieve.classify import score_tsv
        score_tsv(args)
    elif args.command == "train":
        from sieve.classify import train_model
        train_model(args)


if __name__ == "__main__":
    main()
