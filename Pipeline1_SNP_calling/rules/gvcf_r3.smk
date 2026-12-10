rule haplotypecaller_r3:
    input:
        bam=f"{DATA}/aligned/{{sample}}.bqsr2.bam",
        bai=f"{DATA}/aligned/{{sample}}.bqsr2.bam.bai",
        ref=REF,
        fai=REF + ".fai",
        dictionary=os.path.splitext(REF)[0] + ".dict"
    output:
        gvcf=f"{DATA}/variants_r3/{{sample}}.g.vcf.gz",
        tbi=f"{DATA}/variants_r3/{{sample}}.g.vcf.gz.tbi"
    threads: 8
    conda:
        "../envs/gatk.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p {DATA}/variants_r3

        gatk HaplotypeCaller \
            -R {input.ref} \
            -I {input.bam} \
            -O {output.gvcf} \
            -ERC GVCF \
            --sample-name {wildcards.sample}

        gatk IndexFeatureFile -I {output.gvcf}
        """

rule genomicsdb_r3:
    input:
        gvcfs=expand(
            f"{DATA}/variants_r3/{{sample}}.g.vcf.gz",
            sample=SAMPLES
        ),
        tbis=expand(
            f"{DATA}/variants_r3/{{sample}}.g.vcf.gz.tbi",
            sample=SAMPLES
        ),
        fai=REF + ".fai"
    output:
        db=directory(f"{DATA}/variants_r3/db")
    params:
        gvcfs=lambda wc, input: " ".join(
            ["-V " + f for f in input.gvcfs]
        ),
        intervals=lambda wc, input: " ".join(
            ["-L " + line.split("\t")[0]
             for line in open(input.fai) if line.strip()]
        )
    threads: 8
    conda:
        "../envs/gatk.yaml"
    shell:
        """
        set -euo pipefail
        gatk GenomicsDBImport \
            --genomicsdb-workspace-path {output.db} \
            --batch-size 50 \
            --reader-threads {threads} \
            {params.gvcfs} \
            {params.intervals} \
            --tmp-dir /tmp
        """
rule genotype_r3:
    input:
        db=f"{DATA}/variants_r3/db",
        ref=REF,
        fai=REF + ".fai",
        dictionary=os.path.splitext(REF)[0] + ".dict"
    output:
        vcf=f"{DATA}/variants_r3/final_variants.vcf.gz",
        tbi=f"{DATA}/variants_r3/final_variants.vcf.gz.tbi"
    log:
        f"{DATA}/logs/genotype_r3/genotype.log"
    conda:
        "../envs/gatk.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p {DATA}/variants_r3
        gatk GenotypeGVCFs \
            -R {input.ref} \
            -V gendb://{input.db} \
            -O {output.vcf}

        gatk IndexFeatureFile -I {output.vcf}
        """

        
        
        
