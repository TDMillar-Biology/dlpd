# Save as workflow/rules/euchromatin_comparison.smk
# Include from Snakefile: include: "rules/euchromatin_comparison.smk"

EU_COMPARE = ["BL25211", "BL3605", "BL36303", "BL36304",
              "BL54591", "BL5905", "BL5", "BL64349"]

rule extract_iso1_euchromatin:
    input:
        fasta="data/reference_genomes/ISO1-r6/ISO1-r6.58.fasta",
        bed="config/euchromatin_boundaries.bed",
        script="workflow/scripts/euchromatin_partition.py"
    output:
        fasta="results/aggregate/iso1_euchromatin/ISO1.euchromatin.fasta",
        table="results/aggregate/iso1_euchromatin/ISO1.partition.tsv"
    container:
        "workflow/containers/images/svmu2.sif"
    threads: 1
    resources:
        mem_mb=8000, runtime=30
    shell:
        """
        python {input.script:q} \
          --fasta {input.fasta:q} --bed {input.bed:q} --strain ISO1 \
          --out-fasta {output.fasta:q} --out-tsv {output.table:q}
        """

rule extract_strain_euchromatin:
    input:
        fasta="results/{strain}/scaffold/{strain}.scaffolded.fasta",
        bed="results/{strain}/euchromatin/{strain}.euchromatin.bed",
        boundaries="results/{strain}/euchromatin/{strain}.boundaries.tsv",
        script="workflow/scripts/euchromatin_partition.py"
    output:
        fasta="results/{strain}/euchromatin/{strain}.euchromatin.fasta",
        table="results/{strain}/euchromatin/{strain}.partition.tsv"
    container:
        "workflow/containers/images/svmu2.sif"
    threads: 1
    resources:
        mem_mb=8000, runtime=30
    shell:
        """
        python {input.script:q} \
          --fasta {input.fasta:q} --bed {input.bed:q} \
          --strain {wildcards.strain:q} \
          --boundaries {input.boundaries:q} \
          --out-fasta {output.fasta:q} --out-tsv {output.table:q}
        """

rule summarize_euchromatin_scaffold_sizes:
    input:
        tables=["results/aggregate/iso1_euchromatin/ISO1.partition.tsv"] + expand(
            "results/{strain}/euchromatin/{strain}.partition.tsv",
            strain=EU_COMPARE),
        script="workflow/scripts/summarize_euchromatin.py"
    output:
        euc="results/aggregate/tables/euchromatin_main_scaffold_sizes.tsv",
        outside="results/aggregate/tables/outside_euchromatin_main_scaffold_sizes.tsv",
        outside_nonN="results/aggregate/tables/outside_euchromatin_nonN_main_scaffold_sizes.tsv",
        gain="results/aggregate/tables/outside_euchromatin_nonN_gain_vs_ISO1.tsv"
    container:
        "workflow/containers/images/svmu2.sif"
    threads: 1
    resources:
        mem_mb=1000, runtime=10
    shell:
        """
        python {input.script:q} --tables {input.tables:q} \
          --outdir results/aggregate/tables
        """
