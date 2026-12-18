PROJECT = config["project_dir"]

rule prepare_genome_and_index:
    input:
        fasta=config["raw_genome_fasta"]

    output:
        genome_clean=config["genome_fasta"],
        index=expand(
            f"{PROJECT}/genome_index/genome.{{i}}.ebwt",
            i=[1, 2, 3, 4]
        ),
        index_rev=expand(
            f"{PROJECT}/genome_index/genome.rev.{{i}}.ebwt",
            i=[1, 2]
        )

    params:
        index_prefix=f"{PROJECT}/genome_index/genome"

    conda:
        "../envs/mapping.yaml"

    shell:
        r"""
        mkdir -p {PROJECT}/genome_index
        mkdir -p $(dirname {output.genome_clean})
        awk '
        /^>/ {{
            sub(/[ \t].*/, "", $0)
        }}
        {{print}}
        ' {input.fasta} > {output.genome_clean}
        bowtie-build {output.genome_clean} {params.index_prefix}
        """
