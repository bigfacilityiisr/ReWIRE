PROJECT = config["project_dir"]
MIRNA_REF = config["mirna_reference"]
MIRDP2 = config["mirdp2"]

BOWTIE_INDEX_SUFFIXES = [
    "1.ebwt", "2.ebwt", "3.ebwt",
    "4.ebwt", "rev.1.ebwt", "rev.2.ebwt"
]

rule mirdp2_prediction:
    input:
        reads=f"{PROJECT}/trimmed/{{sample}}.trimmed.fastq",
        genome=MIRNA_REF["genome_fasta"],
        index=[
            MIRNA_REF["bowtie_index"] + "." + suffix
            for suffix in BOWTIE_INDEX_SUFFIXES
        ]
    output:
        prediction=f"{PROJECT}/mirdp2/{{sample}}.trimmed/{{sample}}.trimmed_filter_P_prediction",
        done=f"{PROJECT}/mirdp2/{{sample}}.trimmed/result_done.txt"
    threads:
        MIRDP2.get("threads", 4)
    params:
        bowtie_index=MIRNA_REF["bowtie_index"],
        executable=MIRDP2["executable"],
        R=MIRDP2.get("R", 10),
        M=MIRDP2.get("M", 0),
        L=MIRDP2.get("L", 15),
        N=MIRDP2.get("N", 300)
    conda:
        "../envs/mirdp2.yaml"
    shell:
        """
        mkdir -p {PROJECT:q}/mirdp2
        {params.executable:q} \
            -g {input.genome:q} \
            -x {params.bowtie_index:q} \
            -q \
            -i {input.reads:q} \
            -o {PROJECT:q}/mirdp2 \
            -R {params.R} \
            -M {params.M} \
            -L {params.L} \
            -N {params.N} \
            -p {threads}
        test -s {output.prediction:q}
        touch {output.done:q}
        """
