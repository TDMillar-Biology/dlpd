#!/usr/bin/env bash
set -euo pipefail

rna="../dlpd_rna"
raw_bed="$rna/results/expression/BL36303_vs_BL36304_candidates.bed"
expression="$rna/results/expression/BL36303_vs_BL36304_candidates.tsv"
genome_file="data/reference_genomes/ISO1-r6/genome.size"

# Run workflow for both strict gene bodies (0 bp slop) and expanded tolerance (5000 bp slop)
for slop in 0 5000; do
    out="results/expression_variant_overlap/BL36303_vs_BL36304_slop${slop}"
    mkdir -p "$out"

    echo "=== Running workflow with slop = ${slop} bp ==="

    if [ "$slop" -eq 0 ]; then
        target_bed="$raw_bed"
    else
        target_bed="$out/candidates_padded_${slop}bp.bed"
        bedtools slop \
            -i "$raw_bed" \
            -g "$genome_file" \
            -b "$slop" \
            > "$target_bed"
    fi

    # Step 1: Run bedtools intersect for both strains
    for strain in BL36303 BL36304; do
        bedtools intersect \
            -a "$target_bed" \
            -b "results/${strain}/variants/${strain}.svmu2.vcf" \
            -wao \
            > "$out/${strain}.overlaps.tsv"
    done

    # Step 2: Run Python script (automatically generates candidate_variant_hits.tsv and xor_variant_hits.tsv)
    python3 process_expression_overlaps.py \
        --expression "$expression" \
        --overlap-dir "$out" \
        --output "$out/candidate_variant_hits.tsv"
    
    echo ""
done

echo "All pipeline runs completed successfully!"
