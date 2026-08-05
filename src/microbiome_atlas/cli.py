import argparse
from .core import read_abundance_table, write_report


def main():
    parser = argparse.ArgumentParser(description="Create a microbiome ecology report from a TSV.")
    parser.add_argument("table")
    parser.add_argument("--out", default="microbiome-report.md")
    args = parser.parse_args()
    profiles = read_abundance_table(args.table)
    write_report(profiles, args.out)
    print(f"Wrote {args.out} for {len(profiles)} samples")


if __name__ == "__main__":
    main()
