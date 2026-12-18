PROJECT = config["project_dir"]

rule convert_mirdp2_predictions:
    input:
        prediction=f"{PROJECT}/mirdp2/{{sample}}.trimmed/{{sample}}.trimmed_filter_P_prediction"
    output:
        filtered=f"{PROJECT}/mirdp2/{{sample}}_filtered.csv"
    conda:
        "../envs/mirdp2.yaml"
    script:
        "../scripts/convert_mirdp2_to_rewire.py"
