import os

SNP_OUT = config["snp"]["output_dir"]

rule haplotypecaller_r1:
    input:
        bam=DATA + "/aligned/{sample}.dedup.bam",
        bai=DATA + "/aligned/{sample}.dedup.bam.bai",
        ref=REF,
        fai=REF + ".fai",
        dictionary=os.path.splitext(REF)[0] + ".dict"
    output:
        f"{SNP_OUT}/variants/{{sample}}.r1.g.vcf"
    conda:
        "../envs/gatk.yaml"
    shell:
        """
        mkdir -p {SNP_OUT}/variants

        gatk HaplotypeCaller \
        -R {input.ref} \
        -I {input.bam} \
        -O {output} \
        -ERC GVCF
        """


rule combine_r1:
    input:
        expand(f"{SNP_OUT}/variants/{{sample}}.r1.g.vcf", sample=SAMPLES)
    output:
        f"{SNP_OUT}/variants/cohort.r1.g.vcf"
    params:
        ref=config["reference"],
        gvcfs=lambda wildcards, input: " ".join(["-V " + f for f in input])
    conda:
        "../envs/gatk.yaml"
    shell:
        """
        gatk CombineGVCFs \
        -R {params.ref} \
        {params.gvcfs} \
        -O {output}
        """


rule genotype_r1:
    input:
        f"{SNP_OUT}/variants/cohort.r1.g.vcf"
    output:
        f"{SNP_OUT}/variants/known_variants.vcf"
    params:
        ref=config["reference"]
    conda:
        "../envs/gatk.yaml"
    shell:
        """
        gatk GenotypeGVCFs \
        -R {params.ref} \
        -V {input} \
        -O {output}
        """
