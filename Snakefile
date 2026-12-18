# ============================================================================
# ReWIRE — top-level Snakefile
# Ties Module I (SNP calling + post-processing), Module II (miRNA discovery), and Module III (integration / WT vs MUT rewiring case study) into a single DAG, driven by the one config/config.yaml.

# Run from the repo root:
#   snakemake --use-conda --cores <N> -n     # dry run first
#   snakemake --use-conda --cores <N> -p
#
# Pipeline1_SNP_calling/ and Pipeline2_miRNA_discovery/ can each also be run
# standalone (from inside their own directory, with their own Snakefile +
# config/config.yaml) for isolated testing — this file does not touch those.
#
# Manual checkpoint: Module III stops at WT_mature.fa/MUT_mature.fa. Submit
# both to psRNATarget (https://www.zhaolab.org/psRNATarget/) against
# config["integration"]["transcriptome_fasta"], and save the results as
#   results/integration/WT_targets.txt
#   results/integration/MUT_targets.txt
# before asking Snakemake for anything past that point (see the
# [MANUAL CHECKPOINT] comment in workflow/rules/integration.smk).
# ============================================================================
import os
configfile: "config/config.yaml"

# ---- variables consumed by Pipeline1_SNP_calling/rules/*.smk --------------
REF = config["reference"]
DATA = config["data_dir"]
SE_SAMPLES = config["se_samples"]
PE_SAMPLES = config["pe_samples"]
SAMPLES = SE_SAMPLES + PE_SAMPLES

# ---- variables consumed by Pipeline2_miRNA_discovery/rules/*.smk ----------
PROJECT = config["project_dir"]

# ============================================================================
# Module I — SNP calling (Pipeline1_SNP_calling/rules)
# ============================================================================
include: "Pipeline1_SNP_calling/rules/download.smk"
include: "Pipeline1_SNP_calling/rules/fasterq.smk"
include: "Pipeline1_SNP_calling/rules/fastqc_se.smk"
include: "Pipeline1_SNP_calling/rules/fastqc_pe.smk"
include: "Pipeline1_SNP_calling/rules/multiqc.smk"
include: "Pipeline1_SNP_calling/rules/reference.smk"
include: "Pipeline1_SNP_calling/rules/alignment.smk"
include: "Pipeline1_SNP_calling/rules/dedup.smk"
include: "Pipeline1_SNP_calling/rules/gvcf_r1.smk"
include: "Pipeline1_SNP_calling/rules/bqsr.smk"
include: "Pipeline1_SNP_calling/rules/gvcf_r2.smk"
include: "Pipeline1_SNP_calling/rules/bqsr2.smk"
include: "Pipeline1_SNP_calling/rules/gvcf_r3.smk"

# ============================================================================
# Module I post-processing — filtering, annotation, HIGH-impact proteins
# (workflow/rules). Depends on rules.final_genotype from Module I above.
# ============================================================================
include: "workflow/rules/snp_postprocessing.smk"

# ============================================================================
# Module II — miRNA discovery (Pipeline2_miRNA_discovery/rules)
# ============================================================================
include: "Pipeline2_miRNA_discovery/rules/mirna_download.smk"
include: "Pipeline2_miRNA_discovery/rules/fasterq.smk"
include: "Pipeline2_miRNA_discovery/rules/qc.smk"
include: "Pipeline2_miRNA_discovery/rules/trimming.smk"
include: "Pipeline2_miRNA_discovery/rules/clean_genome.smk"
# miRDP2 prediction and downstream processing
include: "Pipeline2_miRNA_discovery/rules/mirdp2.smk"
include: "Pipeline2_miRNA_discovery/rules/filter_mirdeep_P2.smk"
include: "Pipeline2_miRNA_discovery/rules/merge_mirna.smk"
include: "Pipeline2_miRNA_discovery/rules/mirna_to_fasta.smk"
include: "Pipeline2_miRNA_discovery/rules/mirbase_db.smk"
include: "Pipeline2_miRNA_discovery/rules/blast_mirna.smk"

# ============================================================================
# Module III — SNP-precursor integration / WT vs MUT rewiring case study
# Depends on rules.snp_extract_pass (Module I post-processing) and
# rules.mirna_merge_predictions (Module II) above.
# ============================================================================
include: "workflow/rules/integration.smk"
include: "workflow/rules/target_rewiring.smk"

rule all:
    input:
        # ---- Module I: final annotated SNP set + HIGH-impact protein domains
        rules.snp_variant_stats.output,
        rules.snp_chromosome_distribution.output,
        rules.snp_tstv.output,
        rules.snp_annotation_summary.output,
        # ---- Module II: merged non-redundant miRNAs + miRBase homology search
        rules.mirna_merge_predictions.output.non_redundant,
        rules.blast_mirna.output,
        # ---- Module III: everything automatable up to the psRNATarget
        # manual checkpoint (WT/MUT precursor structure, seed-region check,
        # WT/MUT mature FASTAs ready to submit to psRNATarget)
        rules.integration_rnafold.output,
        rules.integration_rnafold.output,
        rules.integration_build_mutant_precursor.output.seed,
        rules.integration_build_mutant_precursor.output.summary,
        rules.integration_build_mutant_precursor.output.qc,
        rules.integration_build_mutant_precursor.output.wt_mature,
        rules.integration_build_mutant_precursor.output.mut_mature,
        rules.integration_structural_analysis.output.candidates,
        rules.integration_structural_analysis.output.unique_snps,

        # Module IV: target rewiring and functional analysis
        rules.integration_compare_wt_mut_targets.output,
        rules.integration_target_functional_analysis.output,
        rules.integration_prioritise_rewiring_candidates.output
