# Reference Data

ReWIRE requires reference genome sequences, genome annotations, protein sequences and non-coding RNA reference databases for its bioinformatics analyses.

These reference resources are not included in the GitHub source-code repository because of their large file sizes.

## Required reference resources

| Resource | File | Purpose |
|---|---|---|
| Reference genome | genome.fna | Genome alignment and downstream analyses |
| Genome annotation | genome.gff | Gene and genomic feature annotation |
| Protein sequences | proteome.faa | Protein-level functional analysis |
| Gene-to-GO mapping | gene2go.tsv | Functional enrichment analysis |
| miRNA database | mirbase.fa | miRNA identification |
| Rfam database | rfam.fa | Non-coding RNA identification |
| InterProScan annotation | InterProScan.tsv | Protein functional annotation |

## Reference preparation

Users should obtain the appropriate reference resources for their selected organism and configure the corresponding file paths in the ReWIRE configuration YAML file.

Required indexes and auxiliary files should be generated using the software specified in the workflow.

## Important

Reference resources must be compatible with the genome assembly and annotation used in the analysis. Users should retain the original database versions and record their sources and download dates to ensure reproducibility.
