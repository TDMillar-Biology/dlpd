rna="../dlpd_rna"
bed="$rna/results/expression/BL36303_vs_BL36304_candidates.bed"
ref="$rna/data/references/ISO1_r6.58/dmel-all-chromosome-r6.58.fasta"
out="results/expression_variant_overlap/BL36303_vs_BL36304_5kb"

mkdir -p "$out"

# Reference chromosome lengths let bedtools clip windows at chromosome ends.
if [ ! -s "${ref}.fai" ]; then
    samtools faidx "$ref"
fi

cut -f1,2 "${ref}.fai" > "$out/genome.sizes"

bedtools slop \
    -i "$bed" \
    -g "$out/genome.sizes" \
    -b 5000 \
    > "$out/candidates.5kb.bed"

for strain in BL36303 BL36304; do
    bedtools intersect \
        -a "$out/candidates.5kb.bed" \
        -b "results/${strain}/variants/${strain}.svmu2.vcf" \
        -wao \
        > "$out/${strain}.overlaps.tsv"

    # Keep actual variant records, including insertions with zero overlap_bp.
    awk -F '\t' '$7 != "." && ($8 + 0) > 0' \
        "$out/${strain}.overlaps.tsv" \
        > "$out/${strain}.hits.tsv"

    # Select TE-associated records from those hits.
    awk -F '\t' '$14 ~ /(^|;)TE(;|$)/' \
        "$out/${strain}.hits.tsv" \
        > "$out/${strain}.TE_hits.tsv"

done
