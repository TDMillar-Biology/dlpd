from pathlib import Path

REF_FASTA = Path(config["references"]["ISO1"]["full"])
REF_FASTA_BASENAME = REF_FASTA.name


rule align_iso1_to_assembly:
    input:
        target_assembly="results/{strain}/curated_assembly/{strain}.curated.fasta",
        query_iso1=config["references"]["ISO1"]["full"]
    output:
        paf="results/{strain}/mapping/ISO1_to_{strain}.raw.paf"
    threads: 8
    resources:
        mem_mb=16000,
        runtime=60,
        ntasks=1,
        slurm_partition="medium"
    container:
        "workflow/containers/images/mapping_qc.sif"
    log:
        "logs/mapping/ISO1_to_{strain}.log"
    shell:
        """
        mkdir -p results/{wildcards.strain}/mapping logs/mapping

        # Direct PAF emission with --cs for paftools.js compatibility
        minimap2 -cx asm5 --cs --secondary=no -t {threads} \
            {input.target_assembly} {input.query_iso1} \
            > {output.paf} 2> {log}
        """

rule svmu_filter_main_diagonal:
    input:
        paf="results/{strain}/mapping/ISO1_to_{strain}.raw.paf"
    output:
        filtered_paf=temp("results/{strain}/mapping/ISO1_to_{strain}.filtered.paf"),
        sorted_paf="results/{strain}/mapping/ISO1_to_{strain}.filtered.sorted.paf"
    threads: 8
    resources:
        mem_mb=8000,
        runtime=30,
        ntasks=1,
        slurm_partition="short"
    container:
        "workflow/containers/images/svmu2.sif"
    log:
        "logs/mapping/svmu_filter_{strain}.log"
    shell:
        """
        # 1. Filter PAF to the main diagonal using native PAF format
        svmu2 filter \
            -a {input.paf} \
            --format paf \
            -o {output.filtered_paf} \
            > {log} 2>&1

        # 2. Sort directly by Target Name (k6) and Target Start (k8) for paftools.js
        sort -k6,6 -k8,8n {output.filtered_paf} > {output.sorted_paf} 2>> {log}
        """

rule paftools_call_micro_variants:
    """
    Calls small indels and SNPs from the purified, sorted syntenic PAF.
    """
    input:
        target_assembly="results/{strain}/curated_assembly/{strain}.curated.fasta",
        paf="results/{strain}/mapping/ISO1_to_{strain}.filtered.sorted.paf"
    output:
        vcf="results/{strain}/mappable_variants/ISO1_to_{strain}.paftools_micro.vcf"
    threads: 8
    resources:
        mem_mb=8000,
        runtime=30,
        ntasks=1,
        slurm_partition="short"
    container:
        "workflow/containers/images/mapping_qc.sif"
    log:
        "logs/variants/paftools_call_{strain}.log"
    shell:
        """
        mkdir -p results/{wildcards.strain}/variants logs/variants
        paftools.js call -f {input.target_assembly} {input.paf} > {output.vcf} 2> {log}
        """

rule svmu_call:
    input:
        delta = "results/{strain}/mummer/{strain}_r6_main_scaffolded.delta",
        reference_repeatmasker = f"results/reference/repeats/{REF_FASTA_BASENAME}.out",
        query_repeatmasker = "results/{strain}/repeats/{strain}.scaffolded.fasta.out"
    output:
        vcf = "results/{strain}/variants/{strain}.svmu2.vcf",
        bedpe = "results/{strain}/variants/{strain}.svmu2.bedpe",
        plots = directory("results/{strain}/variants/svmu2_call_plots")
    resources:
        mem_mb = 128000,
        runtime = 60,
        ntasks = 1,
        slurm_partition = "short"
    log:
        "logs/variants/svmu2_call_{strain}.log"
    container:
        "workflow/containers/images/svmu2.sif"
    shell:
        """
        mkdir -p results/{wildcards.strain}/variants logs/variants

        svmu2 call \
            --alignment {input.delta} \
            --format delta \
            --out {output.vcf} \
            --sample {wildcards.strain} \
            --reference-repeatmasker {input.reference_repeatmasker} \
            --query-repeatmasker {input.query_repeatmasker} \
            --write-bedpe \
            --plot-svs \
            > {log} 2>&1
        """

rule summarize_sv_bedpe:
    input:
        bedpe="results/{strain}/variants/{strain}.svmu2.bedpe",
        script="workflow/scripts/summarize_svs.py"
    output:
        chromosome="results/{strain}/variants/{strain}.chromosome_summary.tsv",
        sample="results/{strain}/variants/{strain}.sample_summary.tsv"
    resources:
        mem_mb=4000,
        runtime=15,
        ntasks=1
    container:
        "workflow/containers/images/python_mummer.sif"
    shell:
        """
        python {input.script} \
            --bedpe {input.bedpe} \
            --sample {wildcards.strain} \
            --out-prefix results/{wildcards.strain}/variants/{wildcards.strain}
        """

rule svmu_plot:
    input:
        delta="results/{strain}/mummer/{strain}_r6_main_scaffolded.delta",
        ref_bed="config/euchromatin_boundaries.bed",
        qry_bed="results/{strain}/euchromatin/{strain}.euchromatin.bed"
    output:
        plots=directory("results/{strain}/variants/svmu2_synteny_plots")
    resources:
        mem_mb=32000,
        runtime=60,
        ntasks=1,
        slurm_partition="short"
    log:
        "logs/variants/svmu2_plot_{strain}.log"
    container:
        "workflow/containers/images/svmu2.sif"
    shell:
        r"""
        mkdir -p {output.plots:q} logs/variants

        svmu2 plot \
            --alignment {input.delta:q} \
            --format delta \
            --out_dir {output.plots:q} \
            --img-format pdf \
            --ref-bed {input.ref_bed:q} \
            --qry-bed {input.qry_bed:q} \
            > {log:q} 2>&1
        """

rule plot_structural_geometry:
    input:
        geometry="results/{strain}/variants/{strain}.sv_geometry.tsv",
        script="workflow/scripts/plot_structural_geometry.py"
    output:
        span="results/{strain}/variants/{strain}.span_geometry.png",
        theta="results/{strain}/variants/{strain}.theta_distribution.png"
    resources:
        mem_mb=4000,
        runtime=15,
        ntasks=1
    container:
        "workflow/containers/images/python_mummer.sif"
    shell:
        """
        python {input.script} \
            --input {input.geometry} \
            --out-prefix results/{wildcards.strain}/variants/{wildcards.strain}
        """

rule project_euchromatin:
    input:
        delta="results/{strain}/mummer/{strain}_r6_main_scaffolded.delta",
        bed="config/euchromatin_boundaries.bed",
        script="workflow/scripts/project_euchromatin.py"
    output:
        bed="results/{strain}/euchromatin/{strain}.euchromatin.bed",
        boundaries="results/{strain}/euchromatin/{strain}.boundaries.tsv"
    params:
        prefix="results/{strain}/euchromatin/{strain}"
    threads: 1
    resources:
        mem_mb=50000,
        runtime=60,
        ntasks=1
    container:
        "workflow/containers/images/svmu2.sif"
    log:
        "logs/euchromatin/{strain}.log"
    shell:
        r"""
        mkdir -p results/{wildcards.strain}/euchromatin logs/euchromatin

        python {input.script:q} \
            --delta {input.delta:q} \
            --bed {input.bed:q} \
            --out-prefix {params.prefix:q} \
            > {log:q} 2>&1
        """

rule filter_svmu_euchromatin:
    input:
        vcf = "results/{strain}/variants/{strain}.svmu2.vcf",
        bed = "config/euchromatin_boundaries.bed"
    output:
        vcf = "results/{strain}/variants/{strain}.svmu2.euchromatin.vcf"
    threads: 1
    resources:
        mem_mb = 4000,
        runtime = 30
    log:
        "logs/variants/filter_svmu_euchromatin_{strain}.log"
    container:
        "workflow/containers/images/genomic_features.sif"
    shell:
        """
        mkdir -p logs/variants

        bcftools sort \
            -Oz \
            -o {output.vcf}.gz \
            {input.vcf} \
            2> {log}

        bcftools index \
            -t {output.vcf}.gz \
            2>> {log}

        bcftools view \
            -R {input.bed} \
            --regions-overlap record \
            -Ov \
            -o {output.vcf} \
            {output.vcf}.gz \
            2>> {log}

        rm {output.vcf}.gz {output.vcf}.gz.tbi
        """

rule jasmine_merge_cohort:
    input:
        vcfs = expand(
            "results/{strain}/variants/{strain}.svmu2.euchromatin.vcf",
            strain=STRAINS
        )
    output:
        vcf = "results/variants/jasmine/cohort11.merged.vcf",
        samples = "results/variants/jasmine/cohort11.samples.txt"
    threads: 4
    resources:
        mem_mb = 16000,
        runtime = 120
    log:
        "logs/variants/jasmine_merge_cohort.log"
    container:
        "workflow/containers/images/jasmine.sif"
    shell:
        """
        mkdir -p results/variants/jasmine logs/variants

        printf '%s\\n' {input.vcfs:q} > {output.samples:q}

        jasmine \
            file_list={output.samples:q} \
            out_file={output.vcf:q} \
            max_dist=100 \
            --centroid_merging \
            threads={threads} \
            > {log:q} 2>&1
        """

rule jasmine_cohort_qc:
    input:
        vcf="results/variants/jasmine/cohort11.merged.vcf",
        samples="results/variants/jasmine/cohort11.samples.txt",
        script="workflow/scripts/jasmine_cohort_qc.py"
    output:
        summary="results/variants/jasmine/cohort11.qc_summary.tsv",
        private="results/variants/jasmine/cohort11.private_by_strain.tsv",
        te="results/variants/jasmine/cohort11.te_enrichment.tsv",
        report="results/variants/jasmine/cohort11.qc_report.md"
    threads: 1
    resources:
        mem_mb=2000,
        runtime=15
    log:
        "logs/variants/jasmine_cohort_qc.log"
    shell:
        """
        mkdir -p logs/variants

        python {input.script:q} \
            --vcf {input.vcf:q} \
            --samples {input.samples:q} \
            --summary {output.summary:q} \
            --private {output.private:q} \
            --te {output.te:q} \
            --report {output.report:q} \
            > {log:q} 2>&1
        """

RNA_STRAINS = [
    "BL5905",
    "BL3605",
    "BL36303",
    "BL36304"
]

RNA_STRAINS = [
    "BL5905",
    "BL3605",
    "BL36303",
    "BL36304"
]


rule jasmine_rna_presence_matrix:
    input:
        vcf = "results/variants/jasmine/cohort11.merged.vcf",
        samples = "results/variants/jasmine/cohort11.samples.txt"
    output:
        matrix = "results/variants/jasmine/rna4.presence.tsv",
        detected = "results/variants/jasmine/rna4.detected.presence.tsv",
        summary = "results/variants/jasmine/rna4.summary.txt"
    run:
        import csv
        from pathlib import Path
        import pandas as pd

        # Recover exact strain ordering used by Jasmine.
        with open(input.samples) as f:
            cohort = [
                Path(line.strip()).name.split(".")[0]
                for line in f if line.strip()
            ]

        if len(cohort) != 11 or len(set(cohort)) != 11:
            raise ValueError(f"Unexpected Jasmine cohort: {cohort}")

        indices = [cohort.index(s) for s in RNA_STRAINS]

        columns = [
            "ID", "CHROM", "POS", "END",
            "SVTYPE", "SVLEN", "SUPP",
            *RNA_STRAINS
        ]

        # 1. Construct presence/absence matrix.
        with open(input.vcf) as source, \
             open(output.matrix, "w") as dest:

            writer = csv.writer(dest, delimiter="\t")
            writer.writerow(columns)

            for line in source:
                if line.startswith("#"):
                    continue

                fields = line.rstrip("\n").split("\t")

                info = {}
                for item in fields[7].split(";"):
                    if "=" in item:
                        key, value = item.split("=", 1)
                        info[key] = value

                vector = info["SUPP_VEC"]

                if len(vector) != len(cohort):
                    raise ValueError(
                        f"{fields[2]}: Invalid SUPP_VEC length"
                    )

                if any(v not in "01" for v in vector):
                    raise ValueError(
                        f"{fields[2]}: Non-binary SUPP_VEC"
                    )

                if sum(map(int, vector)) != int(info["SUPP"]):
                    raise ValueError(
                        f"{fields[2]}: SUPP disagrees with SUPP_VEC"
                    )

                writer.writerow([
                    fields[2],
                    fields[0],
                    fields[1],
                    info.get("END", "."),
                    info.get("SVTYPE", "."),
                    info.get("SVLEN", "."),
                    int(info["SUPP"]),
                    *[int(vector[i]) for i in indices]
                ])

        # 2. Load the matrix.
        df = pd.read_csv(output.matrix, sep="\t")

        df["rna_support"] = df[RNA_STRAINS].sum(axis=1)

        # 3. Save only clusters detected in RNA strains.
        rna_variants = df.loc[
            df["rna_support"] > 0
        ].copy()

        rna_variants.to_csv(
            output.detected,
            sep="\t",
            index=False
        )

        # 4. Generate summary statistics.
        with open(output.summary, "w") as f:

            print("FOUR-STRAIN SV CALL-PRESENCE SUMMARY", file=f)
            print("=" * 45, file=f)

            print(
                f"\nTotal cohort SV clusters: {len(df):,}",
                file=f
            )

            print(
                f"Detected in >=1 RNA strain: {len(rna_variants):,}",
                file=f
            )

            print("\nSV sharing across RNA strains:", file=f)
            print(
                df["rna_support"]
                .value_counts()
                .sort_index()
                .to_string(),
                file=f
            )

            print("\nSVTYPE by RNA-strain support:", file=f)
            print(
                pd.crosstab(
                    df["SVTYPE"],
                    df["rna_support"]
                ).to_string(),
                file=f
            )

            print("\nSV calls detected per strain:", file=f)
            print(
                df[RNA_STRAINS]
                .sum()
                .sort_values(ascending=False)
                .to_string(),
                file=f
            )

            # 5. Pairwise comparisons.
            pairs = [
                ("BL5905", "BL3605"),
                ("BL36303", "BL36304")
            ]

            print("\nPAIRWISE COMPARISONS", file=f)
            print("-" * 45, file=f)

            for a, b in pairs:

                shared = (
                    (df[a] == 1) &
                    (df[b] == 1)
                ).sum()

                a_only = (
                    (df[a] == 1) &
                    (df[b] == 0)
                ).sum()

                b_only = (
                    (df[a] == 0) &
                    (df[b] == 1)
                ).sum()

                print(f"\n{a} vs {b}", file=f)
                print(f"  Shared:       {shared:,}", file=f)
                print(f"  {a} only: {a_only:,}", file=f)
                print(f"  {b} only: {b_only:,}", file=f)

            print(
                "\nNote: 0 indicates not detected, "
                "not a validated reference genotype.",
                file=f
            )