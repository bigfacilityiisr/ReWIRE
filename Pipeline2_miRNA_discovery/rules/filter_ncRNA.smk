PROJECT = config["project_dir"]

RFAM_INDEX = f"{PROJECT}/rfam_index"

RFAM_INDEX_FILES = expand(
    f"{RFAM_INDEX}.{{ext}}.ebwt",
    ext=["1", "2", "3", "4", "rev.1", "rev.2"]
)


rule build_rfam_index:
    input:
        fasta=config["rfam_fasta"]
    output:
        RFAM_INDEX_FILES
    shell:
        """
        mkdir -p {PROJECT}
        bowtie-build {input.fasta} {RFAM_INDEX}
        """


rule classify_rfam_reads:
    input:
        reads=f"{PROJECT}/filtered/{{sample}}.clean.fa",
        index=RFAM_INDEX_FILES
    output:
        matching=f"{PROJECT}/rfam/{{sample}}.rfam_matching.fa",
        non_matching=f"{PROJECT}/rfam/{{sample}}.non_rfam.fa"
    log:
        f"{PROJECT}/rfam/{{sample}}.bowtie.log"
    conda:
        "../envs/mirdp2.yaml"
    threads: 4
    shell:
        """
        mkdir -p {PROJECT}/rfam

        bowtie -f -v 1 -p {threads} \
            --al {output.matching} \
            --un {output.non_matching} \
            {RFAM_INDEX} \
            {input.reads} \
            > {log} 2>&1
        """

