import os

rule bwa_index:
    input:
        REF
    output:
        REF + ".amb",
        REF + ".ann",
        REF + ".bwt",
        REF + ".pac",
        REF + ".sa"
    conda:
        "../envs/mapping.yaml"
    shell:
        """
        bwa index {input}
        """

rule faidx:
    input:
        REF
    output:
        REF + ".fai"
    conda:
        "../envs/mapping.yaml"
    shell:
        """
        samtools faidx {input}
        """

rule dict:
    input:
        REF
    output:
        os.path.splitext(REF)[0] + ".dict"
    conda:
        "../envs/gatk.yaml"
    shell:
        """
        gatk CreateSequenceDictionary \
        -R {input} \
        -O {output}
        """

rule create_genome_intervals:
    input:
        dict=os.path.splitext(REF)[0] + ".dict"
    output:
        intervals="data/reference/genome.intervals"
    conda:
        "../envs/gatk.yaml"
    shell:
        """
        gatk PreprocessIntervals \
            -R {REF} \
            -O {output.intervals} \
            --bin-length 0
        """
