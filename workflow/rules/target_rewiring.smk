INT_OUT = config["integration"]["output_dir"]
TR_OUT = f"{INT_OUT}/target_rewiring"
rule integration_interproscan:
    input:
        selected=lambda wildcards: (
            config["integration"]["proteome_fasta"]
            if config["integration"]["run_interproscan"]
            else config["integration"]["interproscan_precomputed"]
        )
    output:
        tsv=config["integration"]["interproscan_tsv"]
    params:
        executable=config["integration"]["interproscan_executable"],
        prefix=lambda wildcards: config["integration"]["interproscan_tsv"].removesuffix(".tsv"),
        run=config["integration"]["run_interproscan"]
    threads:
        config["integration"]["interproscan_cpus"]
    shell:
        r"""
        mkdir -p $(dirname {output.tsv})

        if [ "{params.run}" = "True" ] || [ "{params.run}" = "true" ]; then
            {params.executable} \
                -i {input.selected} \
                -f TSV \
                -goterms \
                -cpu {threads} \
                -b {params.prefix}
        else
            cp {input.selected} {output.tsv}
        fi
        """
        
rule integration_compare_wt_mut_targets:
    input:
        wt=config["integration"]["wt_target_results"],
        mut=config["integration"]["mut_target_results"]
    output:
        gained=f"{TR_OUT}/Gained_interactions.tsv",
        lost=f"{TR_OUT}/Lost_interactions.tsv",
        retained=f"{TR_OUT}/Retained_interactions.tsv",
        score_changes=f"{TR_OUT}/Target_score_changes.tsv",
        gained_genes=f"{TR_OUT}/Gained_gene_associations.tsv",
        lost_genes=f"{TR_OUT}/Lost_gene_associations.tsv",
        gene_summary=f"{TR_OUT}/Gene_level_rewiring_summary.tsv",
        summary=f"{TR_OUT}/Target_rewiring_summary.txt"
    params:
        script="workflow/scripts/integration/target_rewiring/compare_wt_mut_targets.py"
    conda:
        "../envs/integration/python.yaml"
    shell:
        "python {params.script} --wt {input.wt} --mut {input.mut} --outdir {TR_OUT}"

rule integration_target_functional_analysis:
    input:
        gained=rules.integration_compare_wt_mut_targets.output.gained_genes,
        lost=rules.integration_compare_wt_mut_targets.output.lost_genes,
        gff=config["snp"]["annotation_gff"],
        gene2go=config["integration"]["gene2go_tsv"],
        interproscan=rules.integration_interproscan.output.tsv
    output:
        annotation=f"{TR_OUT}/Target_gene_functional_annotation.tsv",
        enrichment=f"{TR_OUT}/GO_enrichment.tsv"
    params:
        script="workflow/scripts/integration/target_rewiring/target_functional_analysis.py"
    conda:
        "../envs/integration/python.yaml"
    shell:
        "python {params.script} --gained {input.gained} --lost {input.lost} "
        "--gff {input.gff} --gene2go {input.gene2go} "
        "--interproscan {input.interproscan} --outdir {TR_OUT}"

rule integration_prioritise_rewiring_candidates:
    input:
        gained=rules.integration_compare_wt_mut_targets.output.gained_genes,
        lost=rules.integration_compare_wt_mut_targets.output.lost_genes,
        annotation=rules.integration_target_functional_analysis.output.annotation,
        go_enrichment=rules.integration_target_functional_analysis.output.enrichment,
        candidate_summary=rules.integration_build_mutant_precursor.output.summary,
        structure=rules.integration_structural_analysis.output.unique_snps
    output:
        candidates=f"{TR_OUT}/Prioritised_target_candidates_v2.tsv",
        variant_evidence=f"{TR_OUT}/Prioritised_target_candidates_v2_variant_evidence.tsv"
    params:
        script="workflow/scripts/integration/target_rewiring/prioritize_rewiring_candidates_v2.py"
    conda:
        "../envs/integration/python.yaml"
    shell:
        "python {params.script} --gained {input.gained} --lost {input.lost} "
        "--annotation {input.annotation} --go-enrichment {input.go_enrichment} "
        "--candidate-summary {input.candidate_summary} --structure {input.structure} "
        "--out {output.candidates}"

