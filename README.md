# ReWIRE - REGULATORY WORKFLOW FOR IDENTIFYING REWIRING EFFECTS
A Snakemake-based computational workflow for identifying SNP-induced alterations in plant microRNA-mediated regulatory networks

### An integrated workflow for SNP discovery, miRNA identification, SNP–miRNA precursor integration and target-rewiring analysis

<p align="center">
  <img src="https://img.shields.io/badge/workflow-Snakemake-2E8B57?logo=snakemake&logoColor=white" alt="Snakemake">
  <img src="https://img.shields.io/badge/language-Python%20%7C%20R-blue" alt="Python and R">
  <img src="https://img.shields.io/badge/platform-Linux-lightgrey?logo=linux&logoColor=white" alt="Linux">
  <img src="https://img.shields.io/badge/scope-diploid%20datasets-6A5ACD" alt="Diploid datasets">
  <img src="https://img.shields.io/badge/validation-Ginger-success" alt="Validated on Ginger">
  <img src="https://img.shields.io/badge/benchmark-Arabidopsis-blue" alt="Benchmarked on Arabidopsis">
</p>

---

## Contents

- [Overview](#overview)
- [Workflow objectives](#workflow-objectives)
- [Workflow architecture](#workflow-architecture)
- [Methodology](#methodology)
  - [Module I: SNP discovery](#module-i-snp-discovery-and-post-processing)
  - [Module II: miRNA discovery](#module-ii-mirna-discovery)
  - [Module III: SNP–miRNA integration](#module-iii-snp--mirna-precursor-integration-and-structural-analysis)
  - [Manual psRNATarget checkpoint](#manual-checkpoint-psrnatarget)
  - [Module IV: target rewiring](#module-iv-target-rewiring-and-functional-analysis)
- [Repository structure](#repository-structure)
- [System requirements](#system-requirements)
- [Software versions](#software-versions)
- [Installation](#installation)
- [Configuration](#configuration-and-species-selection)
- [Required inputs](#input-data-and-reference-resources)
- [Execution guide](#execution-guide)
- [Important parameters](#important-configuration-parameters)
- [Expected outputs](#expected-outputs)
- [Quality control](#quality-control-and-interpretation)
- [Troubleshooting](#troubleshooting)
- [Validation and reproducibility](#reproducibility-and-validation)
- [Limitations](#limitations)
- [Citation](#citation)
- [License](#license)
- [Support](#contact-and-support)

---

## Overview

ReWIRE is a Snakemake-based bioinformatics workflow connecting whole-genome sequencing (WGS)-based variant discovery with small-RNA sequencing (sRNA-seq)-based miRNA discovery. It integrates genomic variants with predicted miRNA precursor loci, constructs wild-type (WT) and mutant (MUT) precursor and mature-miRNA sequences, compares predicted RNA secondary structures, and evaluates changes in predicted miRNA–target relationships.

The workflow consists of four connected modules:

1. SNP discovery and post-processing from WGS data.
2. miRNA discovery from small-RNA sequencing data.
3. SNP–miRNA precursor integration and structural analysis.
4. Target rewiring, functional annotation and candidate prioritisation.

Snakemake manages rule dependencies and execution. Conda environments are defined for rule groups. Most analyses are automated; target prediction using psRNATarget is a documented manual checkpoint.

## Workflow objectives

1. Process WGS reads and identify genome-wide variants.
2. Process small-RNA reads and identify candidate miRNAs.
3. Consolidate miRNA predictions across samples.
4. Identify SNPs overlapping predicted miRNA precursor regions.
5. Generate WT and MUT precursor and mature-miRNA sequences.
6. Evaluate predicted WT and MUT precursor secondary structures.
7. Compare WT and MUT miRNA target-prediction results.
8. Functionally characterise affected target genes and prioritise candidate regulatory changes.

## Workflow architecture

```text
                  WHOLE-GENOME SEQUENCING
                             |
                   Read QC and preprocessing
                             |
                  Reference genome alignment
                             |
                BAM processing and recalibration
                             |
                 Variant calling and genotyping
                             |
                   Variant filtration / SNP set
                             |
                  SNP annotation and summaries
                             |
                             +-------------------------------+
                                                             |
                                                             v
                                               SNP–miRNA integration
                                                             ^
                             +-------------------------------+
                             |
                    SMALL-RNA SEQUENCING
                             |
                  Read QC and adapter trimming
                             |
                    Read-length filtering
                             |
                    miRNA prediction (miRDP2)
                             |
                   Candidate processing
                             |
                   Merge across samples
                             |
                  Non-redundant miRNA set
                             |
                             v
              SNP overlap with miRNA precursor loci
                             |
                WT and MUT precursor sequences
                             |
                 WT and MUT mature sequences
                             |
                 RNA secondary-structure analysis
                             |
                WT/MUT mature sequences submitted
                         to psRNATarget
                             |
                 WT/MUT target-result comparison
                             |
                 Gene mapping and functional analysis
                             |
                    Candidate prioritisation
```

The rules executed in a run depend on the selected configuration, available inputs and requested Snakemake targets.

## Methodology

### Module I: SNP discovery and post-processing

**Purpose:** Process WGS data and generate a filtered, annotated variant dataset for downstream integration.

The workflow includes:

1. **Read acquisition:** Download configured SRA accessions using SRA Toolkit.
2. **FASTQ generation:** Convert SRA files to FASTQ. Single-end and paired-end samples are handled separately.
3. **Read quality control:** Assess read quality using FastQC and aggregate reports with MultiQC.
4. **Reference preparation:** Prepare the reference genome and indexing files.
5. **Read alignment:** Align reads to the configured reference using BWA.
6. **BAM processing:** Sort and process alignments, mark duplicates and index BAM files.
7. **Variant calling:** Run the configured GATK HaplotypeCaller/GVCF and joint-genotyping workflow.
8. **Base quality score recalibration:** Apply the configured BQSR stages.
9. **Variant filtration:** Apply the GATK VariantFiltration expressions specified in the rules.
10. **PASS extraction:** Retain PASS variants using BCFtools.
11. **SNP extraction:** Extract SNPs for SNP-specific summaries and downstream analysis.
12. **Variant annotation:** Annotate SNPs using SnpEff and generate annotation summaries.
13. **Additional summaries:** Calculate chromosome-wise SNP distribution and transition/transversion (Ts/Tv) statistics.

**Principal software:** SRA Toolkit, FastQC, MultiQC, BWA, SAMtools, Picard, GATK, BCFtools and SnpEff. Exact versions and commands are defined in the rule files and Conda environment YAML files.

**Main outputs:** Filtered VCF files, SNP-only VCF, variant statistics, chromosome distribution, Ts/Tv statistics, SnpEff-annotated variants and annotation summaries.

### Module II: miRNA discovery

**Purpose:** Process small-RNA sequencing reads and generate a consolidated miRNA catalogue.

The workflow includes:

1. Download small-RNA sequencing accessions.
2. Assess raw read quality using FastQC/MultiQC where included in the selected workflow.
3. Remove adapter sequences using Cutadapt.
4. Retain reads within configured length limits.
5. Prepare the genome reference and Bowtie index required by the prediction workflow.
6. Predict miRNAs for each sample using the configured miRDP2 (miRDeep-P2) workflow.
7. Convert and process prediction output into the ReWIRE tabular format.
8. Merge predictions across samples.
9. Generate a non-redundant miRNA catalogue and per-sample summary.
10. Compare miRNA sequences against the configured miRNA reference database using BLAST.

**Principal software/resources:** SRA Toolkit, FastQC, MultiQC, Cutadapt, Bowtie, miRDP2, miRBase and BLAST.

**Optional RFam analysis:** RFam-related rules are available in the standalone miRNA component. RFam filtering is not mandatory in the default integrated miRDP2 prediction path. If RFam analysis is performed, use an appropriate RFam reference and record the parameters used.

### Module III: SNP–miRNA precursor integration and structural analysis

**Purpose:** Identify SNPs overlapping predicted miRNA precursor regions and evaluate their potential effects on precursor/mature sequences and predicted structures.

The active candidate-analysis script uses:
- The merged miRNA prediction table.
- The filtered multi-sample VCF generated by Module I.
- The reference genome used for variant calling and precursor-coordinate interpretation.

The script reads precursor sequence, mature sequence, strand and reported genomic coordinates from the merged prediction table. It checks whether the precursor sequence can be located in the reference near the reported coordinates, then examines filtered SNPs overlapping the mapped precursor interval.

For each valid overlap, the script:
1. Checks that the VCF reference allele agrees with the reference genome.
2. Checks the allele represented at the corresponding precursor position.
3. Constructs a MUT precursor by substituting the alternate nucleotide.
4. Extracts the corresponding WT and MUT mature-miRNA sequence using the mature sequence position within the precursor.
5. Determines whether the SNP lies in the mature-miRNA region and seed region (mature positions 2–8).
6. Records candidate, SNP, sample and genotype information.

The script produces WT and MUT precursor FASTA files, WT and MUT mature-miRNA FASTA files, a candidate summary, precursor mapping QC, SNP-overlap information and seed-region information.

**Structural analysis:** RNAfold predicts WT and MUT precursor secondary structures. The structural-analysis script compares predicted structures and generates candidate-level and unique-SNP-level comparison tables.

**Interpretation note:** The current implementation analyses individual alternate-allele SNP substitutions overlapping precursor loci. It does not reconstruct complete sample-specific phased haplotypes.

### Manual checkpoint: psRNATarget

> **This step requires user action.** The current workflow does not automatically submit sequences to the psRNATarget server.

After Module III has generated the mature-miRNA FASTA files:

1. Locate the WT and MUT mature-miRNA FASTA files in the configured integration output directory.
2. Open [psRNATarget](https://www.zhaolab.org/psRNATarget/).
3. Submit the WT mature-miRNA FASTA against the species-specific transcriptome.
4. Submit the MUT mature-miRNA FASTA against the same transcriptome using comparable prediction settings.
5. Download both result files.
6. Place the files at the paths specified by `integration.wt_target_results` and `integration.mut_target_results` in the selected YAML configuration.

Use the same transcriptome and comparable prediction settings for both submissions. Record the server settings and submission date.

The result files must have the expected psRNATarget tabular structure, including the target transcript identifier field (`Target_Acc.`).

**Run up to the checkpoint**

For Ginger, the configured output paths are expected under `results/integration/`. The following example requests the two mature-sequence outputs:

```bash
snakemake --use-conda --cores 2 \
  results/integration/WT_mature.fa \
  results/integration/MUT_mature.fa
```

Check the selected configuration and active rule definitions for the exact output paths before using this command for another species.

After placing both psRNATarget result files at the configured locations, run the complete workflow:

```bash
snakemake --use-conda --cores 2 --rerun-incomplete
```

### Module IV: target rewiring and functional analysis

**Purpose:** Compare WT and MUT target-prediction results, characterise affected target genes and prioritise candidate regulatory changes.

The module performs:

1. **WT/MUT target comparison:** Read the WT and MUT psRNATarget result files and compare predicted miRNA–target interactions.
2. **Interaction categories:** Generate gained, lost and retained interaction tables and target-score comparison output.
3. **Gene associations:** Summarise gained and lost target-gene associations.
4. **Functional annotation:** Use the configured GFF/GFF3 annotation, gene-to-GO mapping and InterProScan results to characterise target genes.
5. **GO enrichment:** Generate GO enrichment output, subject to the coverage and identifier compatibility of the supplied annotation resources.
6. **Candidate prioritisation:** Integrate gained/lost target information, functional annotation, GO enrichment, candidate summary and structural evidence to generate prioritised candidate tables.

**Principal inputs:** WT and MUT psRNATarget result files, genome annotation, gene-to-GO mapping, InterProScan TSV, candidate summary and structural comparison output.

**Important:** Target prediction is computational evidence, not experimental validation of miRNA–target regulation. Gained or lost predictions should be interpreted as predicted changes in target interactions.

---

## Repository structure

```text
ReWIRE/
├── .dockerignore
├── .gitignore
├── Dockerfile
├── README.md
├── run_rewire_docker.sh
├── Snakefile
├── config/
│   ├── config.yaml
│   ├── config_ginger.yaml
│   └── config_arabidopsis.yaml
├── data/
│   └── README.md
├── docs/
│   ├── ReWIRE_workflow_diagram.jpg
│   └── rulegraph.png
├── Pipeline1_SNP_calling/
│   ├── config/config.yaml
│   ├── envs/
│   │   ├── gatk.yaml
│   │   ├── mapping.yaml
│   │   ├── qc.yaml
│   │   └── sra.yaml
│   ├── rules/
│   │   ├── alignment.smk
│   │   ├── bqsr.smk
│   │   ├── bqsr2.smk
│   │   ├── dedup.smk
│   │   ├── download.smk
│   │   ├── fasterq.smk
│   │   ├── fastqc_pe.smk
│   │   ├── fastqc_se.smk
│   │   ├── gvcf_r1.smk
│   │   ├── gvcf_r2.smk
│   │   ├── gvcf_r3.smk
│   │   ├── multiqc.smk
│   │   └── reference.smk
│   └── Snakefile
├── Pipeline2_miRNA_discovery/
│   ├── config/config.yaml
│   ├── envs/
│   │   ├── blast.yaml
│   │   ├── download.yaml
│   │   ├── mapping.yaml
│   │   ├── mirdp2_test_packages.txt
│   │   ├── mirdp2.yaml
│   │   └── preprocessing.yaml
│   ├── rules/
│   │   ├── blast_mirna.smk
│   │   ├── clean_genome.smk
│   │   ├── fasta.smk
│   │   ├── fasterq.smk
│   │   ├── filter_mirdeep_P2.smk
│   │   ├── filter_ncRNA.smk
│   │   ├── merge_mirna.smk
│   │   ├── mirbase_db.smk
│   │   ├── mirdp2.smk
│   │   ├── mirna_download.smk
│   │   ├── mirna_to_fasta.smk
│   │   ├── qc.smk
│   │   └── trimming.smk
│   ├── scripts/
│   │   ├── convert_mirdp2_to_rewire.py
│   │   ├── csv_to_fasta.py
│   │   └── merge_mirna.py
│   └── Snakefile
├── tests/
│   └── test_dryrun.sh
└── workflow/
    ├── envs/integration/
    │   ├── bcftools.yaml
    │   ├── bedtools.yaml
    │   ├── gatk.yaml
    │   ├── interproscan.yaml
    │   ├── python.yaml
    │   ├── r_clusterprofiler.yaml
    │   ├── seqtk.yaml
    │   ├── snpeff.yaml
    │   └── viennarna.yaml
    ├── rules/
    │   ├── integration.smk
    │   ├── snp_postprocessing.smk
    │   └── target_rewiring.smk
    └── scripts/
        ├── integration/
        │   ├── automated_candidate_analysis.py
        │   ├── build_gene_transcript_protein_map.py
        │   ├── compare_target_repertoire.py
        │   ├── generalized_structure_analysis.py
        │   ├── go_kegg_comparison.R
        │   └── target_rewiring/
        └── mirna/
            ├── filter_mirdeep2.py
            └── merge_mirna.py
```

Retain all rule files, scripts and environment definitions referenced by the root `Snakefile` and active rules. The repository may contain additional metadata and documentation files.

## Workflow Architecture

![ReWIRE workflow diagram](docs/ReWIRE_workflow_diagram.jpg)

### Snakemake Rule Graph

![Snakemake rule graph](docs/rulegraph.png)

## System requirements

### Operating system
- Linux is the recommended execution environment.
- A 64-bit system is recommended.
- Adequate storage is required for FASTQ, BAM, VCF, reference indexes, temporary files and outputs.

### Hardware
Requirements depend on genome size, sequencing depth, sample count and concurrent jobs.
- Start with 2 CPU cores for a test run.
- RAM requirements vary substantially across alignment, GATK and miRNA prediction.
- Whole-genome workflows can require substantial storage.
- Increase concurrency only after checking available RAM and storage.

### Software
- Conda or Mamba.
- Snakemake.
- Git.
- Internet access for SRA downloads, Conda environment creation and the manual psRNATarget step.
- External tools/resources required by the selected configuration, including InterProScan when the corresponding analysis is requested.

The Conda environment YAML files in the repository define software environments for individual rule groups.

## Software Requirements and Computational Environment

### 1. Core computational environment

ReWIRE is implemented using Snakemake and uses Conda-based environment management to maintain software dependencies. A Docker image is provided to simplify deployment and ensure a consistent workflow runtime.

The Docker image (`rewire:1.0`) was tested with the following software versions:

| Component | Version |
|---|---|
| Docker Engine (host system) | 29.1.3 |
| Conda | 26.11.1 |
| Mamba | 2.5.0 |
| Snakemake | 9.16.3 |
| Python | 3.12.16 |

The host Ubuntu environment used for development had Conda 26.7.0, Snakemake 9.16.3, Python 3.13.12 and R 4.6.2.

### 2. Bioinformatics software dependencies

ReWIRE uses several bioinformatics tools for sequence quality control, read preprocessing, genome alignment, variant analysis, miRNA discovery and functional annotation. These dependencies are specified in dedicated Conda environment YAML files within the repository.

| Analysis / Function | Software | Version specified |
|---|---|---|
| Sequence quality control | FastQC | 0.12.1 |
| Quality report aggregation | MultiQC | 1.19  |
| Read preprocessing | Cutadapt | 4.6 |
| Read processing | SRA Toolkit | 3.0.0 |
| Genome alignment | BWA | 0.7.17 |
| Short-read alignment | Bowtie | 1.3.1 |
| Short-read alignment | Bowtie2 | 2.5.5 |
| Alignment processing | SAMtools | 1.17 |
| Variant analysis | GATK | 4.4.0.0 |
| Variant processing | BCFtools | 1.17 |
| Genomic interval analysis | BEDTools | 2.31 |
| Sequence analysis | BLAST+ | 2.12.0
| Sequence manipulation | Seqtk | 1.4 |
| Variant annotation | SnpEff | 5.2 |
| miRNA secondary structure analysis | ViennaRNA | 2.7.2 (miRDP2 environment); 2.6 (integration environment) |
| Protein functional annotation | InterProScan | 5.65_97.0 |
| miRNA discovery | miRDeep-P2 | 1.1.4  |
| Python-based analysis | Python | 3.9 or 3.13, depending on the environment |
| Functional enrichment analysis | R | 4.3 |
| Functional enrichment analysis | clusterProfiler | 4.10 |

**Note:** The versions listed above represent the specifications in the repository's Conda environment files. Packages without explicit version pins may be resolved to different versions during environment creation. Different workflow modules may also use different versions of the same software.

### 3. Conda environment management

Software dependencies are organised into dedicated Conda environment files:

- `Pipeline1_SNP_calling/envs/` – dependencies for sequence quality control, read processing, alignment, and SNP calling.
- `Pipeline2_miRNA_discovery/envs/` – dependencies for miRNA discovery, preprocessing, sequence alignment and related analyses.
- `workflow/envs/integration/` – dependencies for SNP post-processing, functional annotation, enrichment analysis and target-rewiring integration.

Snakemake automatically creates and manages the required environments when the workflow is executed with Conda support.

### 4. Docker deployment

The Docker image provides the core execution environment, including Conda, Mamba, Snakemake and Python. Individual bioinformatics tools are managed through the workflow-specific Conda environments rather than being preinstalled in the base Docker image.

This approach reduces the size of the base image and allows individual workflow components to use their specified software dependencies.

### 5. Reproducibility

For reproducible execution, users should retain the Conda environment YAML files supplied with the repository and use the provided Docker image. Software versions and environment specifications should be checked when reproducing analyses, particularly for packages that are not explicitly version-pinned.

## Installation

### 1. Clone the repository

```bash
git clone https://github.com/bigfacilityiisr/ReWIRE.git
cd ReWIRE
```

### 2. Create a Conda environment

Example:

```bash
conda create -n rewire -c conda-forge -c bioconda snakemake
conda activate rewire
```

Use the Snakemake version specified by the release, if one is pinned in the project documentation or environment files.

### 3. Configure strict channel priority

```bash
conda config --set channel_priority strict
```

### 4. Check Snakemake

```bash
snakemake --version
```

## Configuration and species selection

The root `Snakefile` reads the configuration file at:

```python
configfile: "config/config.yaml"
```

Therefore, the selected configuration must be copied or renamed to `config/config.yaml` before running the root workflow.

The repository contains the following configuration files:

| File | Purpose |
|---|---|
| `config/config.yaml` | Default configuration for Ginger (Zingiber officinale), the primary study species |
| `config/config_ginger.yaml` | Validated primary study configuration for *Zingiber officinale* |
| `config/config_arabidopsis.yaml` | Benchmark configuration for *Arabidopsis thaliana* |
| `config/config_template.yaml` | Template for adapting ReWIRE to other species |

### Select Ginger

```bash
snakemake --cores 8
```

### Select Arabidopsis

```bash
snakemake --configfile config/config_arabidopsis.yaml --cores 8
```
### Configure another diploid species

To apply ReWIRE to another diploid species, use the supplied template configuration as a starting point.

1. Copy the template configuration:
   ```bash
   cp config/config_template.yaml config/config.yaml
   ```
2. Open `config/config.yaml` and edit the parameters according to your study.
3. Replace the placeholder species names, file paths, sample identifiers and software locations.
4. Provide the appropriate single-end and paired-end WGS sample lists.
5. Specify the small-RNA sequencing accessions.
6. Provide the required reference genome, genome annotation (GFF/GFF3), proteome and transcriptome files.
7. Configure the miRNA reference resources and miRDP2 executable.
8. Specify the WT and MUT psRNATarget result file paths.
9. Configure the gene-to-GO mapping file and InterProScan resources.
10. Verify that all file paths, sample identifiers and sequence identifiers are consistent.
11. Perform a workflow dry run to check the configuration before starting the analysis:
    ```bash
    snakemake --configfile config/config.yaml --cores 8 --dry-run
    ```

**Important:** Do not use the template configuration unchanged, as it contains placeholder values. Adaptation to another species requires appropriate input data and parameter settings, followed by independent testing and validation. Successful configuration or execution does not, by itself, establish biological validation.

The original Ginger and Arabidopsis configurations (`config_ginger.yaml` and `config_arabidopsis.yaml`) can be retained as reference examples. The selected configuration should be copied to `config.yaml` when preparing a new analysis.

## Input data and reference resources

The required inputs depend on the modules being run.

### Module I: WGS and reference inputs
- Reference genome FASTA.
- WGS SRA accessions or supported input reads.
- Single-end and paired-end sample lists.
- Sample metadata file, where required.
- Genome annotation GFF/GFF3.
- Proteome FASTA.
- SnpEff database/configuration corresponding to the reference genome.

### Module II: small-RNA inputs
- Small-RNA SRA accessions or supported input reads.
- Reference genome FASTA.
- Adapter sequence.
- miRBase FASTA.
- RFam FASTA if optional RFam analysis is performed.
- miRDP2 executable and associated resources.

### Modules III and IV: integration inputs
- Merged miRNA prediction table.
- Filtered multi-sample VCF.
- Reference genome matching the VCF and precursor coordinates.
- Transcriptome FASTA for psRNATarget.
- WT and MUT psRNATarget result files.
- GFF/GFF3 annotation.
- Gene-to-GO mapping.
- Proteome FASTA.
- InterProScan result TSV or executable and required input proteome, depending on the selected rule.

### Identifier compatibility

Check that:
- VCF chromosome names match reference FASTA sequence names.
- Precursor coordinates refer to the same genome assembly as the VCF and reference FASTA.
- GFF/GFF3 gene, transcript and protein IDs can be mapped to transcriptome and proteome IDs.
- psRNATarget `Target_Acc.` identifiers can be mapped to transcript identifiers in the annotation.
- Gene IDs in the gene-to-GO mapping are compatible with annotation IDs.

The gene-to-GO input is a tabular mapping. Check the active parser in the release for the exact expected column names and delimiter.

## Execution guide

Run commands from the repository root.

### Step 1. Select a configuration

For Ginger:

```bash
cp config/config_ginger.yaml config/config.yaml
```

For Arabidopsis:

```bash
cp config/config_arabidopsis.yaml config/config.yaml
```

### Step 2. Review configured paths

```bash
grep -nE 'reference:|annotation_gff:|proteome_fasta:|transcriptome_fasta:|gene2go_tsv:|wt_target_results:|mut_target_results:' config/config.yaml
```

This displays selected paths; check that every required file exists.

### Step 3. Run repository-level checks

```bash
bash tests/test_dryrun.sh
```

This checks selected required files, parses the workflow with the Ginger and Arabidopsis configurations using `snakemake --list-rules`, and compiles Python scripts to check syntax. It is not a full biological workflow test and does not validate R scripts or output quality.

### Step 4. Perform an input-aware dry run

```bash
snakemake --use-conda --cores 2 -n
```

Review the DAG, planned rules, missing inputs and warnings. A successful dry run confirms that Snakemake can parse the workflow and resolve the requested dependency graph. It does not prove that all rules will execute successfully or that outputs are biologically valid.

### Step 5. Inspect the workflow graph (optional)

```bash
snakemake --dag | dot -Tpdf > ReWIRE_DAG.pdf
```

This requires Graphviz (`dot`).

### Step 6. Generate WT/MUT mature-miRNA sequences

For the Ginger example:

```bash
snakemake --use-conda --cores 2 \
  results/integration/WT_mature.fa \
  results/integration/MUT_mature.fa
```

Check the actual paths in the selected configuration and active rules for other species.

### Step 7. Complete the psRNATarget checkpoint

Submit both FASTA files to psRNATarget, using the same transcriptome and comparable settings. Save the downloaded result files at the configured WT and MUT paths.

### Step 8. Execute the requested workflow

```bash
snakemake --use-conda --cores 2 --rerun-incomplete
```

### Step 9. Inspect outputs and logs

Review the results directories and Snakemake logs. Confirm that expected outputs exist, are non-empty where appropriate and have the expected formats.

### Useful Snakemake commands

| Command | Purpose |
|---|---|
| `snakemake --use-conda --cores 2 -n` | Dry run |
| `snakemake --use-conda --cores 2` | Execute requested workflow |
| `snakemake --use-conda --cores 2 --rerun-incomplete` | Rerun incomplete jobs |
| `snakemake --use-conda --cores 2 -p` | Print shell commands during execution |
| `snakemake --list` | List available rules |
| `snakemake --dag \| dot -Tpdf > ReWIRE_DAG.pdf` | Draw workflow DAG |

Check `snakemake --help` for options supported by the installed version.

## Important configuration parameters

The YAML configuration contains parameters for all modules. The active rule files and configuration template are authoritative for the exact keys supported by a particular release.

### General and Module I: SNP analysis

| Parameter | Description |
|---|---|
| `reference` | Reference genome FASTA used by SNP calling |
| `data_dir` | Main data directory |
| `se_samples` | Single-end WGS sample accessions/IDs |
| `pe_samples` | Paired-end WGS sample accessions/IDs |
| `samples_file` | Sample metadata file, where used |
| `snp.output_dir` | SNP post-processing output directory |
| `snp.reference` | Reference genome used by post-processing |
| `snp.annotation_gff` | Genome annotation GFF/GFF3 |
| `snp.proteome_fasta` | Protein FASTA |
| `snp.gene_protein_map` | Output path for gene–transcript–protein mapping |
| `snpeff.genome_name` | Genome/database identifier registered in SnpEff |
| `snpeff.config_path` | SnpEff configuration path |

The flat sample lists and nested `snp` sample lists are consumed by different rule groups in the current workflow. Keep corresponding lists consistent unless different sample sets are intentional.

### Module II: miRNA discovery

| Parameter | Description |
|---|---|
| `project_dir` | Main miRNA output directory |
| `samples` | Small-RNA sample accessions |
| `adapter` | Adapter sequence |
| `min_read_length` | Minimum read length |
| `raw_genome_fasta` | Genome FASTA before cleaning/subsetting |
| `target_chr_id` | Sequence/chromosome identifier selected by the current genome-cleaning rule |
| `genome_fasta` | Cleaned genome FASTA used downstream |
| `rfam_fasta` | RFam reference for optional analysis |
| `mirbase` | miRBase reference FASTA |
| `trimming.adapter` | Adapter sequence for Cutadapt |
| `trimming.min_read_length` | Minimum retained read length |
| `trimming.max_read_length` | Maximum retained read length |
| `trimming.quality_cutoff` | Quality threshold used in trimming |
| `trimming.threads` | Threads requested by trimming rules |
| `mirna_reference.genome_fasta` | Genome used by miRNA reference/index rules |
| `mirna_reference.bowtie_index` | Bowtie index prefix |
| `mirdp2.executable` | miRDP2 pipeline executable |
| `mirdp2.R`, `M`, `L`, `N` | Parameters passed to the miRDP2 pipeline |
| `mirdp2.threads` | Threads requested by miRDP2 |

Do not change miRDP2 parameters without checking the miRDP2 documentation and wrapper command in the corresponding rule.

### Modules III and IV: integration and target rewiring

| Parameter | Description |
|---|---|
| `integration.output_dir` | Main integration output directory |
| `integration.transcriptome_fasta` | Transcriptome submitted to psRNATarget |
| `integration.wt_target_results` | WT psRNATarget result path |
| `integration.mut_target_results` | MUT psRNATarget result path |
| `integration.gene2go_tsv` | Gene-to-GO mapping input |
| `integration.proteome_fasta` | Protein FASTA used by integration/functional rules |
| `integration.interproscan_tsv` | Expected InterProScan TSV output |
| `integration.interproscan_precomputed` | Precomputed InterProScan TSV |
| `integration.interproscan_executable` | InterProScan executable path |
| `integration.interproscan_cpus` | CPUs requested by the InterProScan rule |
| `integration.run_interproscan` | Selects a new InterProScan run or use of a precomputed TSV in the corresponding functional-annotation rule |

When `run_interproscan` is `false`, the configured precomputed TSV must exist and be compatible with the selected proteome and parser. When it is `true`, the executable and input proteome must be available.

A separate WT/MUT target-protein InterProScan rule may also be present in the integration rules. Check the active rule definitions before assuming this flag controls every InterProScan invocation.

## Expected outputs

Output directories are set in the selected configuration. The paths below use the Ginger-style defaults.

### Module I: SNP discovery and post-processing

Directory: `results/snp/`

| Output | Description |
|---|---|
| `merged_filtered.vcf.gz` | Variant-filtration output |
| `merged_PASS.vcf.gz` | PASS-filtered variants |
| `variant_stats.txt` | BCFtools variant statistics |
| `SNP_only.vcf.gz` | SNP-only VCF |
| `chromosome_snp_final.txt` | Chromosome-wise SNP counts passing the configured count threshold |
| `tstv_stats.txt` | Transition/transversion statistics |
| `SNP_annotated.vcf` | SnpEff-annotated SNP VCF |
| `SNP_annotation_statistics.txt` | Summary of selected effects and impact categories |
| `HIGH_impact_variants.vcf` | HIGH-impact variants |
| `HIGH_only_transcripts.txt` | Transcript identifiers from HIGH-impact annotations |
| `HIGH_impact_proteins.ids` | Selected protein identifiers |
| `HIGH_impact_proteins.faa` | Extracted high-impact protein sequences |
| `HIGH_impact_proteins_interpro.tsv` | InterProScan annotation of high-impact proteins |

Intermediate files include SRA files, FASTQ files, aligned and duplicate-marked BAM files, BAM indexes, GVCFs, recalibration files and joint-genotyped VCFs.

### Module II: miRNA discovery

Directory: configured by `project_dir` (Ginger example: `results/mirna/`).

| Output | Description |
|---|---|
| Per-sample raw FASTQ | Small-RNA reads converted from SRA |
| Per-sample trimmed FASTQ | Adapter-trimmed and length-filtered reads |
| Per-sample miRDP2 output | miRDP2 prediction output |
| Per-sample filtered CSV | Converted/filtered prediction table |
| `all_samples_merged.csv` | Merged miRNA prediction table |
| `non_redundant_miRNAs.csv` | Non-redundant miRNA catalogue |
| `miRNA_summary_per_sample.csv` | Per-sample miRNA summary |
| BLAST output | Sequence similarity results against the configured miRNA reference |

The merged prediction table is a key input to Module III. Exact subdirectories and output names are set by the `mirna_merge` configuration and active rules.

### Module III: SNP–miRNA precursor integration

Directory: configured by `integration.output_dir` (Ginger example: `results/integration/`).

| Output | Description |
|---|---|
| `WT_precursor.fa` | WT precursor sequences |
| `MUT_precursor.fa` | Mutant precursor sequences |
| `WT_mature.fa` | WT mature-miRNA sequences |
| `MUT_mature.fa` | Mutant mature-miRNA sequences |
| `seed_region_analysis.txt` | Candidate-wise seed and mature-region summary |
| `candidate_summary.tsv` | Candidate, SNP, sample/genotype and region-effect information |
| `precursor_mapping_qc.tsv` | Precursor mapping and coordinate QC |
| `miRNA_precursor_SNPs.txt` | SNP/precursor overlap records and status |
| `WT_precursor.fold` | RNAfold output for WT precursors |
| `MUT_precursor.fold` | RNAfold output for MUT precursors |
| `Structural_Comparison_All_Candidates.tsv` | Structural comparison across candidates |
| `Structural_Comparison_Unique_SNPs.tsv` | Structural comparison summarised by unique SNPs |

The candidate summary includes candidate ID, precursor ID, chromosome, position, genomic REF/ALT, strand, precursor position, VCF sample, genotype, zygosity label, miRNA detection samples, sample-match flag and mature/seed-region effect flags.

### Gene/transcript/protein mapping and target repertoire

| Output | Description |
|---|---|
| `gene_transcript_map.txt` | Gene-to-transcript mapping |
| `gene_protein_map.txt` | Gene–transcript–protein mapping |
| `WT_genes.txt` | WT target genes mapped from target transcripts |
| `MUT_genes.txt` | MUT target genes mapped from target transcripts |
| `common_genes.txt` | Target genes shared by WT and MUT |
| `lost_genes.txt` | WT target genes absent from the MUT target set |
| `gained_genes.txt` | MUT target genes absent from the WT target set |
| `WT_protein_ids.txt` | Protein IDs mapped from WT target transcripts |
| `MUT_protein_ids.txt` | Protein IDs mapped from MUT target transcripts |
| `WT_proteins.faa` | Extracted WT target proteins |
| `MUT_proteins.faa` | Extracted MUT target proteins |
| `WT_interproscan_full.tsv` | InterProScan output for WT target proteins |
| `MUT_interproscan_full.tsv` | InterProScan output for MUT target proteins |
| `go_kegg_comparison.tsv` | GO/KEGG comparison output from the corresponding rule |

These files are produced when their respective rules are requested and inputs are available. They are not all necessarily part of the root `rule all` target.

### Module IV: target rewiring

Directory: `<integration.output_dir>/target_rewiring/` (Ginger example: `results/integration/target_rewiring/`).

| Output | Description |
|---|---|
| `Gained_interactions.tsv` | Predicted interactions in MUT but not WT |
| `Lost_interactions.tsv` | Predicted interactions in WT but not MUT |
| `Retained_interactions.tsv` | Predicted interactions shared by WT and MUT |
| `Target_score_changes.tsv` | Comparison of target prediction scores |
| `Gained_gene_associations.tsv` | Gene associations for gained interactions |
| `Lost_gene_associations.tsv` | Gene associations for lost interactions |
| `Gene_level_rewiring_summary.tsv` | Gene-level rewiring summary |
| `Target_rewiring_summary.txt` | WT/MUT target comparison summary |
| `Target_gene_functional_annotation.tsv` | Functional annotation of affected target genes |
| `GO_enrichment.tsv` | GO enrichment results |
| `Prioritised_target_candidates_v2.tsv` | Prioritised candidate target/rewiring table |
| `Prioritised_target_candidates_v2_variant_evidence.tsv` | Variant evidence associated with prioritised candidates, where generated |

Some integration outputs are produced by optional or separately requested rules and are not necessarily part of the default `rule all`. Consult the root Snakefile and rule definitions for the targets included in the selected release.

## Quality control and interpretation

### Variant and reference checks
- Confirm that the VCF was generated against the same reference assembly used by the integration script.
- Confirm chromosome/contig names match between VCF and FASTA.
- Review the precursor mapping QC table.
- Review reference-allele and precursor-allele mismatch records.
- Confirm the expected sample set and genotype representation.

### miRNA checks
- Review read QC and trimming reports.
- Confirm miRDP2 produced outputs for expected samples.
- Review merged and non-redundant miRNA tables.
- Check precursor sequences and coordinates against the reference genome.

### Target-analysis checks
- Use the same transcriptome and comparable psRNATarget settings for WT and MUT.
- Confirm target files contain the expected columns and transcript identifiers.
- Check transcript-to-gene and gene-to-protein mapping coverage.
- Check gene-to-GO background coverage and identifier compatibility.
- Interpret enrichment in light of annotation coverage and the selected background.

### Biological interpretation
Predicted RNA structures and target interactions are computational predictions. They support candidate prioritisation but do not demonstrate altered miRNA processing, target cleavage, target repression or a causal phenotype. Experimental validation is needed for those conclusions.

## Troubleshooting

### Missing `config/config.yaml`

The root Snakefile reads `config/config.yaml`. Copy one of the supplied configurations:

```bash
cp config/config_ginger.yaml config/config.yaml
```

or:

```bash
cp config/config_arabidopsis.yaml config/config.yaml
```

### Missing input files
- Check the selected YAML configuration.
- Confirm reference FASTA, GFF/GFF3, proteome and transcriptome files exist.
- Check SRA accessions and sample lists.
- Confirm WT/MUT psRNATarget results exist at the configured paths.
- Check that relative paths are resolved from the repository root.

### Conda channel-priority warning

```bash
conda config --set channel_priority strict
```

### Conda environment creation failure
- Check internet access and Conda channels.
- Inspect the environment YAML associated with the failed rule.
- Record the complete error before changing dependencies.

### InterProScan errors
- Confirm the executable exists and is executable.
- If using precomputed annotation, confirm the TSV exists.
- Confirm that the TSV corresponds to the correct species/proteome and is in the expected format.
- Check whether a separate target-protein InterProScan rule is being requested.

### No target-rewiring outputs
- Confirm WT and MUT mature-miRNA FASTA files were generated.
- Complete the psRNATarget checkpoint.
- Confirm result files exist at configured paths.
- Confirm the `Target_Acc.` column is present.
- Check transcript-to-gene mapping compatibility.

### Slow execution or memory errors
- Reduce concurrency, for example `--cores 2`.
- Avoid running multiple memory-intensive jobs simultaneously.
- Check RAM and disk space.
- Respect thread settings in rule definitions and configuration.

### Incomplete jobs

```bash
snakemake --use-conda --cores 2 --rerun-incomplete
```

Review the Snakemake error output and rule-specific logs where configured.

## Reproducibility and validation

ReWIRE was **validated using *Zingiber officinale* (ginger)** as the primary study species and **benchmarked using *Arabidopsis thaliana*** to assess cross-species portability.

The repository includes:
- Ginger and Arabidopsis configuration files.
- Species-specific configuration files for Ginger and Arabidopsis.
- Snakemake rules and Conda environment definitions.
- Python and R scripts used by the workflow.

The repository test script checks selected required files, parses the workflow with the Ginger and Arabidopsis configurations using `snakemake --list-rules`, and checks Python script syntax using `py_compile`. These repository-level checks passed in the development environment. They do not execute the complete biological workflow, validate R scripts, create all Conda environments, or verify biological output quality. A successful Snakemake dry run confirms that the requested dependency graph can be planned for the inputs available to that run; it does not establish successful execution of every rule or biological validity of every output.

For reproducibility, record:
- ReWIRE release or Git commit.
- Selected configuration file.
- Reference genome assembly and annotation release.
- WGS and sRNA-seq accession identifiers.
- Software and database versions.
- psRNATarget submission settings and date.
- Whether InterProScan was run or a precomputed result was used.
- Any configuration or workflow modifications.

## Docker-based Installation and Execution

ReWIRE supports containerized execution using Docker. This approach provides a reproducible software environment and simplifies the installation of workflow dependencies.

### Docker Image

The Docker image is built using a Miniforge-based environment and includes the required workflow execution components, including Snakemake and Mamba.

### Building the Docker Image

Clone the repository:

```bash
git clone https://github.com/bigfacilityiisr/ReWIRE.git
cd ReWIRE
```

Build the Docker image:

```bash
docker build -t rewire:1.0 .
```

### Running ReWIRE Using Docker

Docker dry-run checks were performed using two workflow configurations: Ginger and Arabidopsis.

**1. Ginger workflow**

```bash
docker run --rm \
  --user "$(id -u):$(id -g)" \
  -v "$(pwd):/workspace" \
  -v "$HOME/.cache/rewire-conda:/opt/snakemake-conda" \
  -w /workspace \
  rewire:1.0 \
  snakemake --configfile config/config_ginger.yaml --cores 4 -n
```

**2. Arabidopsis workflow**

```bash
docker run --rm \
  --user "$(id -u):$(id -g)" \
  -v "$(pwd):/workspace" \
  -v "$HOME/.cache/rewire-conda:/opt/snakemake-conda" \
  -w /workspace \
  rewire:1.0 \
  snakemake --configfile config/config_arabidopsis.yaml --cores 4 -n
```

The `-n` option performs a Snakemake dry-run. It displays the planned workflow execution without executing the bioinformatics rules.

To execute the workflow, replace `-n` with the appropriate execution option and ensure that the input datasets, reference files and configuration parameters are correctly specified.

### Docker-based Validation

Docker dry-run checks were completed for both Ginger and Arabidopsis configurations. These checks assess workflow parsing and planning inside the container; they do not constitute a complete end-to-end execution of the bioinformatics workflow.
## Limitations

1. **Ploidy:** The currently validated scope is diploid genotype data. Polyploid and mixed-ploidy datasets have not been validated.
2. **Target prediction:** psRNATarget is a manual checkpoint.
3. **Variant effects:** The current candidate-analysis script evaluates individual alternate-allele SNP substitutions overlapping precursor loci; it does not reconstruct complete phased sample-specific haplotypes.
4. **Indels:** The candidate-generation logic is designed around single-nucleotide substitutions. Indel effects should not be assumed to be fully represented.
5. **RNA structure:** RNAfold produces predicted secondary structures, not experimental structural measurements.
6. **Target interactions:** Gained/lost interactions are based on target-prediction outputs and require experimental validation.
7. **Annotation coverage:** Functional annotation and enrichment depend on completeness and identifier compatibility of GFF/GFF3, gene-to-GO and InterProScan resources.
8. **Species portability:** The template facilitates adaptation to additional diploid species, but each new species requires suitable reference resources, compatible identifiers and validation.

## Citation

If you use ReWIRE in a publication, cite the associated ReWIRE manuscript. Add the final bibliographic details when the manuscript is published or a DOI/preprint is available.

```text
Author(s). Title. Journal. Year. DOI.
```

## License

The repository should include the institutionally approved license as a `LICENSE` file. Update this section with the exact license name and required copyright/attribution notice after confirming the approved license text and rights holder. Do not identify the project as MIT, GPL, Apache, or another license unless that exact license has been approved and included in the repository.

## Contact and support

For questions, bug reports or suggestions, open an issue in the GitHub repository:

`https://github.com/bigfacilityiisr/ReWIRE/issues`

When reporting a problem, include the ReWIRE version/Git commit, operating system, Snakemake version, selected configuration (with private paths removed), exact command, complete error message and relevant log excerpt.
