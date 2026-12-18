rule prepare_functional_gff:
    input:
        gff="data/reference_genomes/dmel-all-r6.58.gff"
    output:
        gff="data/reference_genomes/dmel-r6.58.functional.gff"
    resources:
        mem_mb=1000,
        runtime=15,
        ntasks=1
    container:
        "workflow/containers/images/genomic_features.sif"
    log:
        "logs/variants/prepare_functional_gff.log"
    shell:
        r"""
        mkdir -p logs/variants
        exec 2> {log:q}

        awk -F '\t' '
            BEGIN {{ print "##gff-version 3" }}
            /^##FASTA/ {{ exit }}
            /^#/ {{ next }}
            NF == 9 {{
                text = tolower($2 "\t" $3 "\t" $9)
                if (text ~ /chip_seq|redfly|promoter/ || $3 == "TF_binding_site" || $3 == "regulatory_region" || $3 == "exon")
                    print
            }}
        ' {input.gff:q} > {output.gff:q}
        """

rule subset_sv_euchromatin:
    input:
        vcf="results/{strain}/variants/{strain}.svmu2.vcf",
        bed="config/euchromatin_boundaries.bed"
    output:
        vcf="results/{strain}/variants/{strain}.euchromatic.svmu2.vcf.gz",
        index="results/{strain}/variants/{strain}.euchromatic.svmu2.vcf.gz.csi"
    resources:
        mem_mb=4000,
        runtime=15,
        ntasks=1
    container:
        "workflow/containers/images/genomic_features.sif"
    log:
        "logs/variants/{strain}.subset_euchromatin.log"
    shell:
        r"""
        mkdir -p results/{wildcards.strain}/variants logs/variants
        exec > {log:q} 2>&1

        bcftools view \
            --targets-file {input.bed:q} \
            --targets-overlap 1 \
            --output-type u \
            {input.vcf:q} | \
        bcftools sort \
            --max-mem 1G \
            --output-type z \
            --output {output.vcf:q}

        bcftools index --force --csi {output.vcf:q}
        """

rule intersect_sv_functional_annotations:
    input:
        vcf="results/{strain}/variants/{strain}.euchromatic.svmu2.vcf.gz",
        index="results/{strain}/variants/{strain}.euchromatic.svmu2.vcf.gz.csi",
        gff="data/reference_genomes/dmel-r6.58.functional.gff"
    output:
        overlaps="results/{strain}/variants/{strain}.sv_gff_overlaps.tsv"
    resources:
        mem_mb=16000,
        runtime=60,
        ntasks=1
    container:
        "workflow/containers/images/genomic_features.sif"
    log:
        "logs/variants/{strain}.functional_intersect.log"
    shell:
        r"""
        mkdir -p results/{wildcards.strain}/variants logs/variants
        exec 2> {log:q}

        bedtools intersect \
            -a {input.vcf:q} \
            -b {input.gff:q} \
            -wa -wb \
            > {output.overlaps:q}
        """

rule gene_sv_overlap:
    input:
        genes = "iso1.gene_body.bed",
        vcf = "results/{strain}/variants/{strain}.svmu2.euchromatin.vcf",
        genome = "data/reference_genomes/ISO1-r6/genome.size"
    output:
        body = "results/expression/sv_burden/overlaps/{strain}.body.tsv",
        padded = "results/expression/sv_burden/overlaps/{strain}.within5kb.tsv"
    threads: 1
    resources:
        mem_mb = 4000,
        runtime = 30
    log:
        "logs/expression/gene_sv_overlap_{strain}.log"
    container:
        "workflow/containers/images/genomic_features.sif"
    shell:
        """
        mkdir -p results/expression/sv_burden/overlaps
        mkdir -p logs/expression

        # Gene-body overlap
        bedtools intersect \
            -a {input.genes} \
            -b {input.vcf} \
            -wao \
            > {output.body}

        # Gene body expanded by 5 kb in either direction
        bedtools slop \
            -i {input.genes} \
            -g {input.genome} \
            -b 5000 \
        | bedtools intersect \
            -a stdin \
            -b {input.vcf} \
            -wao \
            > {output.padded}
        """