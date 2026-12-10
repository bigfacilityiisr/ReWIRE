SE = "|".join(re.escape(x) for x in config["se_samples"]) if config["se_samples"] else r"(?!)"
PE = "|".join(re.escape(x) for x in config["pe_samples"]) if config["pe_samples"] else r"(?!)"

DATA = config["data_dir"]
REF = config["reference"]

rule bwa_mem_pe:
    wildcard_constraints:
        sample=PE
    input:
        ref=REF,
        bwa_index=[REF + ".amb", REF + ".ann", REF + ".bwt", REF + ".pac", REF + ".sa"],
        r1=f"{DATA}/fastq/{{sample}}_R1.fastq.gz",
        r2=f"{DATA}/fastq/{{sample}}_R2.fastq.gz"
    output:
        f"{DATA}/aligned/{{sample}}.sorted.bam"
    threads: 12
    conda:
        "../envs/mapping.yaml"
    shell:
        """
        mkdir -p {DATA}/aligned/tmp
        bwa mem -t {threads} \
        -R "@RG\\tID:{wildcards.sample}\\tSM:{wildcards.sample}\\tPL:ILLUMINA" \
        {input.ref} {input.r1} {input.r2} | \
        samtools sort -@ {threads} -m 1G \
        -T {DATA}/aligned/tmp -o {output}
        """

rule bwa_mem_se:
    wildcard_constraints:
        sample=SE
    input:
        ref=REF,
        bwa_index=[REF + ".amb", REF + ".ann", REF + ".bwt", REF + ".pac", REF + ".sa"],
        reads=f"{DATA}/fastq/{{sample}}.fastq.gz"
    output:
        f"{DATA}/aligned/{{sample}}.sorted.bam"
    threads: 12
    conda:
        "../envs/mapping.yaml"
    shell:
        """
        mkdir -p {DATA}/aligned/tmp
        bwa mem -t {threads} {input.ref} {input.reads} | \
        samtools sort -@ {threads} -m 1G -T {DATA}/aligned/tmp -o {output}
        """
