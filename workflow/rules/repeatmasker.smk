# Include this file from the workflow Snakefile.
# Input chromosome names must be 2L, 2R, 3L, 3R, 4, and X in both FASTA and AGP.

from pathlib import Path

REF_FASTA = Path(config["references"]["ISO1"]["full"])
REF_FASTA_BASENAME = REF_FASTA.name

rule repeatmask_scaffolded:
    input:
        fasta="results/{strain}/scaffold/{strain}.scaffolded.fasta",
        library="data/repeat_library/LarracuenteLab.Repeat.library.specieslib_mod2_Mel_042623.fasta"
    output:
        rm_out="results/{strain}/repeats/{strain}.scaffolded.fasta.out",
        normalized="results/{strain}/repeats/{strain}.rm.tsv"
    params:
        outdir="results/{strain}/repeats"
    threads: 8
    resources:
        mem_mb=32000,
        runtime=720,
        ntasks=1
    container:
        "workflow/containers/images/repeatmasker.sif"
    log:
        "logs/repeats/{strain}.repeatmasker.log"
    shell:
        r"""
        mkdir -p {params.outdir:q} logs/repeats
        exec > {log:q} 2>&1

        if [ {threads} -lt 4 ]; then
            echo "RepeatMasker with RMBlast needs at least 4 allocated cores." >&2
            exit 1
        fi
        parallel_jobs=$(( {threads} / 4 ))

        # Resolve input paths before changing working directory.
        rm_fasta=$(realpath {input.fasta:q})
        rm_library=$(realpath {input.library:q})

        RepeatMasker -v

        (
            cd {params.outdir:q}

            RepeatMasker \
                -engine rmblast \
                -famdb_dir "" \
                -lib "$rm_library" \
                -pa "$parallel_jobs" \
                -dir . \
                "$rm_fasta"
        )

        rmtools normalize \
            --rm-out {output.rm_out:q} \
            --out {output.normalized:q} \
            --strain {wildcards.strain:q}
        """


rule plot_repeat_panels:
    input:
        rm="results/{strain}/repeats/{strain}.rm.tsv",
        agp="results/{strain}/scaffold/{strain}.scaffolded.agp"
    output:
        plots=expand(
            "results/{{strain}}/repeats/plots/{chrom}.panel.pdf",
            chrom=["2L", "2R", "3L", "3R", "4", "X"]
        )
    params:
        outdir="results/{strain}/repeats/plots",
        taxonomy="class",
        rm_bin=50000
    threads: 1
    resources:
        mem_mb=8000,
        runtime=120,
        ntasks=1
    container:
        "workflow/containers/images/repeatmasker.sif"
    log:
        "logs/repeats/{strain}.panels.log"
    shell:
        r"""
        mkdir -p {params.outdir:q} logs/repeats
        exec > {log:q} 2>&1

        # Both tracks are in scaffold coordinates. AGP supplies the full extent,
        # including sequence beyond the last repeat annotation.
        for chrom in 2L 2R 3L 3R 4 X; do
            rmtools panel \
                --rm {input.rm:q} \
                --agp {input.agp:q} \
                --region "$chrom" \
                --taxonomy {params.taxonomy:q} \
                --rm-bin {params.rm_bin} \
                --out {params.outdir:q}/"$chrom.panel.pdf"
        done
        """

rule repeatmask_reference:
    input:
        fasta = config["references"]["ISO1"]["full"],
        library = "data/repeat_library/LarracuenteLab.Repeat.library.specieslib_mod2_Mel_042623.fasta"
    output:
        rm_out = f"results/reference/repeats/{REF_FASTA_BASENAME}.out",
        normalized = "results/reference/repeats/ISO1.rm.tsv"
    params:
        outdir = "results/reference/repeats"
    threads: 8
    resources:
        mem_mb = 32000,
        runtime = 720,
        ntasks = 1
    container:
        "workflow/containers/images/repeatmasker.sif"
    log:
        "logs/repeats/ISO1.repeatmasker.log"
    shell:
        r"""
        mkdir -p {params.outdir:q} logs/repeats
        exec > {log:q} 2>&1

        if [ {threads} -lt 4 ]; then
            echo "RepeatMasker with RMBlast needs at least 4 allocated cores." >&2
            exit 1
        fi

        parallel_jobs=$(( {threads} / 4 ))

        rm_fasta=$(realpath {input.fasta:q})
        rm_library=$(realpath {input.library:q})

        RepeatMasker -v

        (
            cd {params.outdir:q}

            RepeatMasker \
                -engine rmblast \
                -famdb_dir "" \
                -lib "$rm_library" \
                -pa "$parallel_jobs" \
                -dir . \
                "$rm_fasta"
        )

        rmtools normalize \
            --rm-out {output.rm_out:q} \
            --out {output.normalized:q} \
            --strain ISO1
        """