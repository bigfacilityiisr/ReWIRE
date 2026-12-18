# Module III — Automated SNP–miRNA precursor integration
INT_OUT = config["integration"]["output_dir"]
INTERPROSCAN = config["integration"]["interproscan_executable"]

rule integration_build_mutant_precursor:
    input:
        merged_csv=rules.mirna_merge_predictions.output.merged,
        vcf=rules.snp_extract_pass.output.vcf,
        reference=config["reference"],
    output:
        wt=f"{INT_OUT}/WT_precursor.fa",
        mut=f"{INT_OUT}/MUT_precursor.fa",
        wt_mature=f"{INT_OUT}/WT_mature.fa",
        mut_mature=f"{INT_OUT}/MUT_mature.fa",
        seed=f"{INT_OUT}/seed_region_analysis.txt",
        summary=f"{INT_OUT}/candidate_summary.tsv",
        qc=f"{INT_OUT}/precursor_mapping_qc.tsv",
        overlaps=f"{INT_OUT}/miRNA_precursor_SNPs.txt",
    conda:
        "../envs/integration/python.yaml"
    script:
        "../scripts/integration/automated_candidate_analysis.py"


rule integration_rnafold:
    input:
        wt=rules.integration_build_mutant_precursor.output.wt,
        mut=rules.integration_build_mutant_precursor.output.mut,
    output:
        wt_fold=f"{INT_OUT}/WT_precursor.fold",
        mut_fold=f"{INT_OUT}/MUT_precursor.fold",
    conda:
        "../envs/integration/viennarna.yaml"
    shell:
        """
        RNAfold -p --noPS < {input.wt}  > {output.wt_fold}
        RNAfold -p --noPS < {input.mut} > {output.mut_fold}
        """


rule integration_structural_analysis:
    input:
        wt_fold=rules.integration_rnafold.output.wt_fold,
        mut_fold=rules.integration_rnafold.output.mut_fold,
        summary=rules.integration_build_mutant_precursor.output.summary,
    output:
        candidates=f"{INT_OUT}/Structural_Comparison_All_Candidates.tsv",
        unique_snps=f"{INT_OUT}/Structural_Comparison_Unique_SNPs.tsv",
    conda:
        "../envs/integration/python.yaml"
    shell:
        """
        python workflow/scripts/integration/generalized_structure_analysis.py \
            --input-dir {INT_OUT} \
            --output-dir {INT_OUT}
        """


# --- [MANUAL CHECKPOINT] ---------------------------------------------------
# Submit WT_mature.fa and MUT_mature.fa to psRNATarget against your
# transcriptome, and save the results as:
#   results/integration/WT_targets.txt
#   results/integration/MUT_targets.txt
# before running the rules below. This cannot be automated (external web tool).
# -----------------------------------------------------------------------------

rule integration_gene_protein_map:
    input:
        gff=config["snp"]["annotation_gff"]
    output:
        transcript_map=f"{INT_OUT}/gene_transcript_map.txt",
        protein_map=config["snp"]["gene_protein_map"]
    params:
        script="workflow/scripts/integration/build_gene_transcript_protein_map.py"
    conda:
        "../envs/integration/python.yaml"
    shell:
        """
        python {params.script} \
            --gff {input.gff} \
            --transcript-out {output.transcript_map} \
            --protein-out {output.protein_map}
        """


rule integration_compare_target_repertoire:
    input:
        wt=config["integration"]["wt_target_results"],
        mut=config["integration"]["mut_target_results"],
        mapping=rules.integration_gene_protein_map.output.transcript_map
    output:
        wt_genes=f"{INT_OUT}/WT_genes.txt",
        mut_genes=f"{INT_OUT}/MUT_genes.txt",
        common=f"{INT_OUT}/common_genes.txt",
        lost=f"{INT_OUT}/lost_genes.txt",
        gained=f"{INT_OUT}/gained_genes.txt"
    params:
        script="workflow/scripts/integration/compare_target_repertoire.py"
    conda:
        "../envs/integration/python.yaml"
    shell:
        """
        python {params.script} \
            --wt {input.wt} \
            --mut {input.mut} \
            --mapping {input.mapping} \
            --outdir {INT_OUT}
        """

rule integration_target_protein_ids:
    input:
        wt=config["integration"]["wt_target_results"],
        mut=config["integration"]["mut_target_results"],
        mapping=rules.integration_gene_protein_map.output.protein_map
    output:
        wt_ids=f"{INT_OUT}/WT_protein_ids.txt",
        mut_ids=f"{INT_OUT}/MUT_protein_ids.txt"
    shell:
        r"""
        for group in WT MUT; do
            if [ "$group" = "WT" ]; then
                target_file={input.wt}
                id_file={output.wt_ids}
            else
                target_file={input.mut}
                id_file={output.mut_ids}
            fi
            awk -F'\t' 'NR>1 && $2 != "Target_Acc." && $2 != "" {{print $2}}' \
                "$target_file" |
                sort -u |
                awk -F'\t' '
                    NR==FNR {{map[$2]=$3; next}}
                    $1 in map {{print map[$1]}}
                ' {input.mapping} - |
                sort -u > "$id_file"
        done
        """

rule integration_target_proteins:
    input:
        wt_ids=rules.integration_target_protein_ids.output.wt_ids,
        mut_ids=rules.integration_target_protein_ids.output.mut_ids,
        proteome=config["snp"]["proteome_fasta"],
    output:
        wt_faa=f"{INT_OUT}/WT_proteins.faa",
        mut_faa=f"{INT_OUT}/MUT_proteins.faa",
    conda:
        "../envs/integration/seqtk.yaml"
    shell:
        """
        seqtk subseq {input.proteome} {input.wt_ids} > {output.wt_faa}
        seqtk subseq {input.proteome} {input.mut_ids} > {output.mut_faa}
        """
        
rule integration_target_interproscan:
    input:
        wt=rules.integration_target_proteins.output.wt_faa,
        mut=rules.integration_target_proteins.output.mut_faa,
    output:
        wt_tsv=f"{INT_OUT}/WT_interproscan_full.tsv",
        mut_tsv=f"{INT_OUT}/MUT_interproscan_full.tsv",
    conda:
        "../envs/integration/interproscan.yaml"
    shell:
        """
        {INTERPROSCAN:q} -i {input.wt} -f TSV -goterms -pa -o {output.wt_tsv}
        {INTERPROSCAN:q} -i {input.mut} -f TSV -goterms -pa -o {output.mut_tsv}
        """
        
rule integration_go_kegg_comparison:
    input:
        wt=rules.integration_target_interproscan.output.wt_tsv,
        mut=rules.integration_target_interproscan.output.mut_tsv,
    output:
        f"{INT_OUT}/go_kegg_comparison.tsv"
    conda:
        "../envs/integration/r_clusterprofiler.yaml"
    script:
        "../scripts/integration/go_kegg_comparison.R"
    conda:
        "../envs/integration/r_clusterprofiler.yaml"
    script:
        "../scripts/integration/go_kegg_comparison.R"
