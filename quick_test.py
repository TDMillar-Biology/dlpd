#!/usr/bin/env python3
import os
import pandas as pd


def main():
    slop0_path = (
        "results/expression_variant_overlap/BL36303_vs_BL36304_slop0/"
        "candidate_variant_hits.tsv"
    )
    slop5k_path = (
        "results/expression_variant_overlap/BL36303_vs_BL36304_slop5000/"
        "candidate_variant_hits.tsv"
    )

    if not os.path.exists(slop0_path) or not os.path.exists(slop5k_path):
        print("Error: Could not find one or both candidate_variant_hits.tsv files.")
        return

    # Load datasets
    df_0 = pd.read_csv(slop0_path, sep="\t")
    df_5k = pd.read_csv(slop5k_path, sep="\t")

    print("==================================================")
    print("         SLOP 0 vs SLOP 5000 COMPARISON           ")
    print("==================================================")
    print(f"Total Hits (Slop 0):   {len(df_0)}")
    print(f"Total Hits (Slop 5k):  {len(df_5k)}")
    print(f"Unique Genes (Slop 0): {df_0['Geneid'].nunique()}")
    print(f"Unique Genes (Slop 5k):{df_5k['Geneid'].nunique()}")

# Find newly captured genes in slop 5000
    genes_0 = set(df_0["Geneid"])
    genes_5k = set(df_5k["Geneid"])
    new_genes = genes_5k - genes_0
    print(f"\nNew Unique Genes captured by 5kb window: {len(new_genes)}")
    if new_genes:
        print(list(new_genes))

    # --- XOR vs Shared Breakdown (Slop 5k) ---
    stock_counts = df_5k.groupby("Geneid")["stock"].unique()
    xor_genes = stock_counts[stock_counts.apply(len) == 1]
    shared_genes = stock_counts[stock_counts.apply(len) > 1]

    print("\n--- XOR vs Shared Breakdown (Slop 5k) ---")
    print(
        f"Strictly XOR (exclusive to 1 stock): {len(xor_genes)} unique genes"
    )
    print(
        f"Shared (present in both stocks): {len(shared_genes)} unique genes"
    )

    # Detailed breakdown of XOR genes by individual stock
    xor_df = df_5k[df_5k["Geneid"].isin(xor_genes.index)]
    print("\nXOR Gene Count by Exclusive Stock:")
    print(xor_df.groupby("stock")["Geneid"].nunique())

    print("\n--- Variant Types Breakdown (Slop 5k) ---")
    if "svtype" in df_5k.columns:
        print(df_5k["svtype"].value_counts())

    print("\n--- Stock Breakdown (Slop 5k) ---")
    if "stock" in df_5k.columns:
        print(df_5k["stock"].value_counts())

    print("==================================================")


if __name__ == "__main__":
    main()
