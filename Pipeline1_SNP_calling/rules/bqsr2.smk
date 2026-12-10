rule bqsr2:
    input:
        bam=DATA + "/aligned/{sample}.bqsr1.bam",
        bai=DATA + "/aligned/{sample}.bqsr1.bam.bai",
        ref=REF,
        known=f"{config['snp']['output_dir']}/variants/known_variants_r2.vcf",
        fai=REF + ".fai",
        dictionary=os.path.splitext(REF)[0] + ".dict",
    output:
        bam=DATA + "/aligned/{sample}.bqsr2.bam",
        bai=DATA + "/aligned/{sample}.bqsr2.bam.bai",
        table=DATA + "/aligned/{sample}.recal2.table"
    conda:
        "../envs/gatk.yaml"
    shell:
        """
        set -euo pipefail

        gatk BaseRecalibrator \
            -R {input.ref} \
            -I {input.bam} \
            --known-sites {input.known} \
            -O {output.table}

        gatk ApplyBQSR \
            -R {input.ref} \
            -I {input.bam} \
            --bqsr-recal-file {output.table} \
            -O {output.bam}

        samtools index {output.bam} {output.bai}
        """

