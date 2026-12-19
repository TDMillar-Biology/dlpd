import argparse
import sys

import pandas as pd
import pdb

import argparse
import sys

import pandas as pd


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description="Mean nodes added with ISO1 fixed first.")
    parser.add_argument("input_path")
    parser.add_argument("-o", "--output", default="rarefaction_summary.csv")
    return parser.parse_args(argv)


def summarize_findings(df):
    subsets = df[df["genomes_in_subset"].str.split(",").map(lambda names: "ISO1" in names)]
    means = subsets.groupby("k_genomes")["node_count"].mean()
    return means


def write_output(means, output_path):
    added = means.diff()
    summary = means.to_frame("mean_node_count")
    summary["mean_nodes_added"] = added
    summary.to_csv(output_path, float_format="%.3f")
    print(f"First addition (1 → 2): {added[2]:,.3f} nodes")
    print(f"Final addition (8 → 9): {added[9]:,.3f} nodes")


def main(argv=None) -> int:
    args = parse_args(argv)
    df = pd.read_csv(args.input_path, sep="\t")
    write_output(summarize_findings(df), args.output)
    return 0


if __name__ == "__main__":
    sys.exit(main())


if __name__ == "__main__":
    sys.exit(main())
