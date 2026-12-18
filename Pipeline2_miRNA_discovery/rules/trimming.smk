PROJECT = config["project_dir"]
TRIM = config["trimming"]

rule cutadapt_trim:
    input:
        f"{PROJECT}/raw_fastq/{{sample}}.fastq"
    output:
        f"{PROJECT}/trimmed/{{sample}}.trimmed.fastq"
    threads:
        TRIM.get("threads", 8)
    conda:
        "../envs/preprocessing.yaml"
    params:
        adapter=TRIM["adapter"],
        min_length=TRIM.get("min_read_length", 18),
        max_length=TRIM.get("max_read_length", 35),
        quality=TRIM.get("quality_cutoff", 20)
    shell:
        """
        mkdir -p $(dirname {output:q})
        cutadapt \
            -a {params.adapter:q} \
            -m {params.min_length} \
            -M {params.max_length} \
            -q {params.quality} \
            --cores {threads} \
            -o {output:q} \
            {input:q}
        """
