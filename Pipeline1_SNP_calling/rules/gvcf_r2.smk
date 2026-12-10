SNP_OUT = config["snp"]["output_dir"]

rule haplotypecaller_r2:
    input:
        bam=DATA + "/aligned/{sample}.bqsr1.bam",
        bai=DATA + "/aligned/{sample}.bqsr1.bam.bai",
        ref=REF,
        fai=REF + ".fai",
        dictionary=os.path.splitext(REF)[0] + ".dict"
    output:
        f"{SNP_OUT}/variants/{{sample}}.r2.g.vcf"
    conda:
        "../envs/gatk.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p {SNP_OUT}/variants

        gatk HaplotypeCaller \
            -R {input.ref} \
            -I {input.bam} \
            -O {output} \
            -ERC GVCF
        """


rule combine_r2:
    input:
        gvcfs=expand(
            f"{SNP_OUT}/variants/{{sample}}.r2.g.vcf",
            sample=SAMPLES
        ),
        ref=REF,
        fai=REF + ".fai",
        dictionary=os.path.splitext(REF)[0] + ".dict"
    output:
        f"{SNP_OUT}/variants/cohort.r2.g.vcf"
    params:
        gvcfs=lambda wildcards, input: " ".join(
            ["-V " + f for f in input.gvcfs]
        )
    conda:
        "../envs/gatk.yaml"
    shell:
        """
        set -euo pipefail

        gatk CombineGVCFs \
            -R {input.ref} \
            {params.gvcfs} \
            -O {output}
        """

rule genotype_r2:
    input:
        gvcf=f"{SNP_OUT}/variants/cohort.r2.g.vcf",
        ref=REF,
        fai=REF + ".fai",
        dictionary=os.path.splitext(REF)[0] + ".dict"
    output:
        f"{SNP_OUT}/variants/known_variants_r2.vcf"
    params:
        ref=REF
    conda:
        "../envs/gatk.yaml"
    shell:
        """
        set -euo pipefail

        gatk GenotypeGVCFs \
            -R {input.ref} \
            -V {input.gvcf} \
            -O {output}
        """
