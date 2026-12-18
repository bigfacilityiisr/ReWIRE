PROJECT = config["project_dir"]

rule mirna_merge_predictions:
    input:
        expand(
            f"{PROJECT}/mirdp2/{{sample}}_filtered.csv",
            sample=config["samples"]
        )
    output:
        merged=config["mirna_merge"]["merged_csv"],
        non_redundant=config["mirna_merge"]["non_redundant_csv"],
        summary=config["mirna_merge"]["summary_csv"]
    params:
        samples=config["samples"]
    conda:
        "../envs/mirdp2.yaml"
    script:
        "../scripts/merge_mirna.py"
