#!/usr/bin/env python3
import argparse
import os
import sys
import pandas as pd


def parse_info(info_str, key):
    """Extracts a specific key value from a VCF INFO string."""
    if pd.isna(info_str) or info_str == ".":
        return "."
    for part in str(info_str).split(";"):
        if part.startswith(f"{key}="):
            return part.split("=", 1)[1]
    return "."


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Process bedtools intersect -wao overlap files with expression"
            " data, generating candidate hits and strain-exclusive XOR hits."
        )
    )
    parser.add_argument(
        "--expression",
        required=True,
        help="Path to candidate expression TSV file.",
    )
    parser.add_argument(
        "--overlap-dir",
        required=True,
        help="Directory containing strain .overlaps.tsv files.",
    )
    parser.add_argument(
        "--output", required=True, help="Path for final candidate variant hits."
    )
    parser.add_argument(
        "--strains",
        nargs="+",
        default=["BL36303", "BL36304"],
        help="List of strain/stock names.",
    )

    args = parser.parse_args()

    if not os.path.exists(args.expression):
        print(
            f"Error: Expression file not found at {args.expression}",
            file=sys.stderr,
        )
        sys.exit(1)

    expr_df = pd.read_csv(args.expression, sep="\t")
    expr_gene_col = expr_df.columns[0]

    combined_dfs = []

    for strain in args.strains:
        overlap_file = os.path.join(args.overlap_dir, f"{strain}.overlaps.tsv")
        if not os.path.exists(overlap_file):
            print(
                f"Warning: Overlap file not found: {overlap_file}",
                file=sys.stderr,
            )
            continue

        df = pd.read_csv(overlap_file, sep="\t", header=None, low_memory=False)

        strain_data = pd.DataFrame(
            {
                "gene_id": df[3],
                "gene_chrom": df[0],
                "gene_start_bed": df[1],
                "gene_end_bed": df[2],
                "stock": strain,
                "sv_chrom": df[6],
                "sv_pos": df[7],
                "sv_id": df[8],
                "svtype": df[13].apply(lambda x: parse_info(x, "SVTYPE")),
                "svlen": df[13].apply(lambda x: parse_info(x, "SVLEN")),
                "filter": df[12],
                "info": df[13],
                "overlap_bp": df.iloc[:, -1],
            }
        )

        merged = pd.merge(
            expr_df,
            strain_data,
            left_on=expr_gene_col,
            right_on="gene_id",
            how="inner",
        )

        expr_cols = list(expr_df.columns)
        output_cols = expr_cols + [
            "gene_chrom",
            "gene_start_bed",
            "gene_end_bed",
            "stock",
            "sv_chrom",
            "sv_pos",
            "sv_id",
            "svtype",
            "svlen",
            "filter",
            "info",
            "overlap_bp",
        ]

        strain_out = merged[output_cols]
        strain_out_file = os.path.join(
            args.overlap_dir, f"{strain}.expression_sv.tsv"
        )
        strain_out.to_csv(strain_out_file, sep="\t", index=False)
        combined_dfs.append(strain_out)

    if combined_dfs:
        combined_df = pd.concat(combined_dfs, ignore_index=True)
        combined_file = os.path.join(args.overlap_dir, "combined.expression_sv.tsv")
        combined_df.to_csv(combined_file, sep="\t", index=False)

        # 1. Save all candidate variant hits (sv_chrom != '.')
        filtered_df = combined_df[combined_df["sv_chrom"] != "."]
        filtered_df.to_csv(args.output, sep="\t", index=False)
        print(
            f"Successfully processed workflow. Found {len(filtered_df)} total"
            f" hits. Saved to {args.output}"
        )

        # 2. Automatically extract and save strictly XOR (strain-exclusive) hits
        stock_counts = filtered_df.groupby("Geneid")["stock"].nunique()
        xor_genes = stock_counts[stock_counts == 1].index
        xor_df = filtered_df[filtered_df["Geneid"].isin(xor_genes)]

        xor_output = os.path.join(os.path.dirname(args.output), "xor_variant_hits.tsv")
        xor_df.to_csv(xor_output, sep="\t", index=False)
        print(
            f"Extracted {len(xor_df)} XOR hits across"
            f" {xor_df['Geneid'].nunique()} unique genes. Saved to {xor_output}"
        )


if __name__ == "__main__":
    main()