PROJECT = config["project_dir"]

rule mirna_to_fasta:
    input:
        rules.mirna_merge_predictions.output.non_redundant
    output:
        f"{PROJECT}/mature_miRNAs.fa"
    conda:
        "../envs/blast.yaml"
    script:
        "../scripts/csv_to_fasta.py"
