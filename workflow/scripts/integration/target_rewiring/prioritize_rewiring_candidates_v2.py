#!/usr/bin/env python3

"""
ReWIRE: Revised miRNA Target-Rewiring Candidate Prioritisation

Features:
1. Removes transcript-isoform duplication from miRNA-gene association counts.
2. Identifies unique genomic SNP events from miRNA candidate identifiers.
3. Separates gene-level and variant-level evidence.
4. Incorporates functional annotation.
5. Reports membership in significantly enriched GO terms.
6. Retains psRNATarget expectation values.
7. Does not assign arbitrary composite scores.
"""

import argparse
import os
import re
import pandas as pd


def read_tsv(path):
    return pd.read_csv(path, sep="\t", dtype=str).fillna("")


def build_variant_map(candidates):
    """
    Build candidate ID -> genomic variant mapping using
    explicit columns from candidate_summary.tsv.
    """

    required = {
        "Candidate_ID", "Chromosome", "Position",
        "Genomic_REF", "Genomic_ALT"
    }

    missing = required - set(candidates.columns)

    if missing:
        raise ValueError(
            f"Candidate summary missing columns: {missing}"
        )

    variant_map = {}

    for _, row in candidates.iterrows():

        candidate_id = str(row["Candidate_ID"]).strip()
        chrom = str(row["Chromosome"]).strip()
        position = str(row["Position"]).strip()
        ref = str(row["Genomic_REF"]).strip()
        alt = str(row["Genomic_ALT"]).strip()

        if not all([candidate_id, chrom, position, ref, alt]):
            continue

        if not position.isdigit():
            raise ValueError(
                f"Invalid SNP position for candidate {candidate_id}: {position}"
            )

        if chrom.startswith("Chr"):
            chrom = chrom[3:]

        variant_id = f"Chr{chrom}:{position}:{ref}>{alt}"

        if candidate_id in variant_map:
            if variant_map[candidate_id] != variant_id:
                raise ValueError(
                    f"Conflicting variants for candidate ID: {candidate_id}"
                )
        else:
            variant_map[candidate_id] = variant_id

    return variant_map

def expectation_summary(df, expectation_column):

    if df.empty:
        return "", ""

    # One value per unique miRNA-gene association.
    pairs = (
        df.groupby(["miRNA_Acc.", "Gene_ID"], as_index=False)
        [expectation_column]
        .first()
    )

    values = pd.to_numeric(
        pairs[expectation_column], errors="coerce"
    ).dropna()

    if values.empty:
        return "", ""

    return round(values.mean(), 3), round(values.min(), 3)


def main():

    parser = argparse.ArgumentParser(
        description="ReWIRE revised candidate prioritisation"
    )

    parser.add_argument("--gained", required=True)
    parser.add_argument("--lost", required=True)
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--go-enrichment", required=True)
    parser.add_argument("--candidate-summary", required=True)
    parser.add_argument("--structure", required=True)
    parser.add_argument("--out", required=True)

    args = parser.parse_args()

    # --------------------------------------------------
    # 1. Read input files
    # --------------------------------------------------

    gained = read_tsv(args.gained)
    lost = read_tsv(args.lost)
    annotation = read_tsv(args.annotation)
    go = read_tsv(args.go_enrichment)
    candidates = read_tsv(args.candidate_summary)
    structures = read_tsv(args.structure)

    candidate_variant_map = build_variant_map(candidates)

    # --------------------------------------------------
    # 2. Validate required columns
    # --------------------------------------------------

    required_assoc = {
        "miRNA_Acc.", "Gene_ID", "Target_Acc."
    }

    for name, df in [("Gained", gained), ("Lost", lost)]:

        missing = required_assoc - set(df.columns)

        if missing:
            raise ValueError(
                f"{name} association file missing columns: {missing}"
            )

    required_ann = {
        "Gene_ID", "Description", "GO_IDs"
    }

    missing = required_ann - set(annotation.columns)

    if missing:
        raise ValueError(
            f"Annotation file missing columns: {missing}"
        )

    required_go = {
        "Group", "GO_ID", "FDR"
    }

    missing = required_go - set(go.columns)

    if missing:
        raise ValueError(
            f"GO enrichment file missing columns: {missing}"
        )

    # --------------------------------------------------
    # 3. Identify significant GO terms
    # --------------------------------------------------

    go["FDR_numeric"] = pd.to_numeric(
        go["FDR"], errors="coerce"
    )

    significant_go = go[
        (go["FDR_numeric"] < 0.05) &
        (go["Group"] != "Combined")
    ].copy()

    significant_terms = {}

    for group in ["Gained_in_MUT", "Lost_in_MUT"]:

        significant_terms[group] = set(
            significant_go.loc[
                significant_go["Group"] == group,
                "GO_ID"
            ]
        )

    # --------------------------------------------------
    # 4. Combine association data
    # --------------------------------------------------

    gained["Rewiring_Status"] = "Gained_in_MUT"
    gained["Expectation"] = gained["MUT_Expectation"]

    lost["Rewiring_Status"] = "Lost_in_MUT"
    lost["Expectation"] = lost["WT_Expectation"]

    combined = pd.concat(
        [gained, lost],
        ignore_index=True
    )

    combined["Variant_ID"] = (
        combined["miRNA_Acc."].astype(str)
        .map(candidate_variant_map)
        .fillna("Unresolved")
    )

    # --------------------------------------------------
    # 5. Gene-level analysis
    # --------------------------------------------------

    output = []

    for gene in sorted(combined["Gene_ID"].unique()):

        gene_data = combined[
            combined["Gene_ID"] == gene
        ].copy()

        gained_data = gene_data[
            gene_data["Rewiring_Status"] == "Gained_in_MUT"
        ]

        lost_data = gene_data[
            gene_data["Rewiring_Status"] == "Lost_in_MUT"
        ]

        statuses = sorted(
            gene_data["Rewiring_Status"].unique()
        )

        # Unique miRNA-gene associations.
        unique_pairs = gene_data[
            ["miRNA_Acc.", "Gene_ID", "Rewiring_Status"]
        ].drop_duplicates()

        # Unique affected transcript isoforms.
        unique_transcripts = gene_data[
            ["Target_Acc.", "Rewiring_Status"]
        ].drop_duplicates()

        # Unique genomic SNP events.
        variants = sorted(
            set(gene_data["Variant_ID"]) - {"Unresolved"}
        )

        # Functional annotation.
        ann_rows = annotation[
            annotation["Gene_ID"] == gene
        ]

        description = ""
        go_ids = set()

        if not ann_rows.empty:

            description = ann_rows.iloc[0]["Description"]

            for value in ann_rows["GO_IDs"]:
                go_ids.update(
                    x for x in value.split(";") if x
                )

        # Group-specific significant GO membership.
        significant_membership = set()

        if "Gained_in_MUT" in statuses:
            significant_membership.update(
                go_ids & significant_terms["Gained_in_MUT"]
            )

        if "Lost_in_MUT" in statuses:
            significant_membership.update(
                go_ids & significant_terms["Lost_in_MUT"]
            )

        # Prediction expectation summary.
        mean_exp, min_exp = expectation_summary(
            gene_data, "Expectation"
        )

        # Group-specific expectation summaries.
        gained_mean, gained_min = expectation_summary(
            gained_data, "Expectation"
        )

        lost_mean, lost_min = expectation_summary(
            lost_data, "Expectation"
        )

        output.append({

            "Gene_ID": gene,

            "Rewiring_Status": ";".join(statuses),

            "Functional_Description": description,

            "Unique_miRNA_candidate_records":
                gene_data["miRNA_Acc."].nunique(),

            "Unique_genomic_variants":
                len(variants),

            "Genomic_Variant_IDs":
                ";".join(variants),

            "Unique_Gained_miRNA_gene_associations":
                unique_pairs[
                    unique_pairs["Rewiring_Status"] ==
                    "Gained_in_MUT"
                ].shape[0],

            "Unique_Lost_miRNA_gene_associations":
                unique_pairs[
                    unique_pairs["Rewiring_Status"] ==
                    "Lost_in_MUT"
                ].shape[0],

            "Unique_Affected_Transcripts":
                len(unique_transcripts),

            "Mean_Expectation_All":
                mean_exp,

            "Minimum_Expectation_All":
                min_exp,

            "Mean_Gained_Expectation":
                gained_mean,

            "Minimum_Gained_Expectation":
                gained_min,

            "Mean_Lost_Expectation":
                lost_mean,

            "Minimum_Lost_Expectation":
                lost_min,

            "GO_IDs":
                ";".join(sorted(go_ids)),

            "Significant_Group_GO_IDs":
                ";".join(sorted(significant_membership)),

            "N_Significant_Group_GO_Terms":
                len(significant_membership),

            "GO_Evidence_Interpretation":
                "Group-level enrichment membership; not gene-level significance"

        })

    result = pd.DataFrame(output)

    # --------------------------------------------------
    # 6. Save gene-level output
    # --------------------------------------------------

    os.makedirs(
        os.path.dirname(os.path.abspath(args.out)),
        exist_ok=True
    )

    result.to_csv(
        args.out,
        sep="\t",
        index=False
    )

    # --------------------------------------------------
    # 7. Save independent variant-level evidence
    # --------------------------------------------------

    variant_output = []

    for variant in sorted(
        set(combined["Variant_ID"]) - {"Unresolved"}
    ):

        subset = combined[
            combined["Variant_ID"] == variant
        ]

        candidate_ids = sorted(
            subset["miRNA_Acc."].unique()
        )

        # Match structural evidence using the exact genomic variant
        parts = variant.split(":")

        chrom = parts[0].replace("Chr", "")
        position = int(parts[1])

        ref_alt = parts[2].split(">")

        ref = ref_alt[0]
        alt = ref_alt[1]

        structural_match = structures[
            (structures["Chromosome"].astype(str) == chrom) &
            (pd.to_numeric(structures["Position"]) == position) &
            (structures["Genomic_REF"].astype(str) == ref) &
            (structures["Genomic_ALT"].astype(str) == alt)
        ]

        if not structural_match.empty:
            structural_row = structural_match.iloc[0]

            structural_evidence = {
                "Structural_Match": "Yes",
                "Structural_Precursor_Records": int(
                    structural_row["Precursor_Records"]
                ),
                "Mean_Delta_MFE": structural_row["Mean_Delta_MFE"],
                "Max_Absolute_Delta_MFE": structural_row["Max_Absolute_Delta_MFE"],
                "Total_Lost_Pairs": int(structural_row["Total_Lost_Pairs"]),
                "Total_Gained_Pairs": int(structural_row["Total_Gained_Pairs"]),
                "Mature_Region_Records": int(structural_row["Mature_Region_Records"]),
                "Seed_Region_Records": int(structural_row["Seed_Region_Records"])
            }
        else:
            structural_evidence = {
                "Structural_Match": "No",
                "Structural_Precursor_Records": 0,
                "Mean_Delta_MFE": None,
                "Max_Absolute_Delta_MFE": None,
                "Total_Lost_Pairs": 0,
                "Total_Gained_Pairs": 0,
                "Mature_Region_Records": 0,
                "Seed_Region_Records": 0
            }

        variant_output.append({
            "Genomic_Variant_ID": variant,
            "N_Precursor_Records": len(candidate_ids),
            "Precursor_IDs": ";".join(candidate_ids),
            "N_Unique_Target_Genes": subset["Gene_ID"].nunique(),
            "N_Gained_Genes": subset.loc[
                subset["Rewiring_Status"] == "Gained_in_MUT",
                "Gene_ID"
            ].nunique(),
            "N_Lost_Genes": subset.loc[
                subset["Rewiring_Status"] == "Lost_in_MUT",
                "Gene_ID"
            ].nunique(),
            **structural_evidence,
            "Structural_Gene_Assignment": "Not inferred"
        })

    variant_df = pd.DataFrame(variant_output)

    variant_out = args.out.replace(
        ".tsv", "_variant_evidence.tsv"
    )

    variant_df.to_csv(
        variant_out,
        sep="\t",
        index=False
    )

    # --------------------------------------------------
    # 8. Summary
    # --------------------------------------------------

    print("\nREWIRE REVISED PRIORITISATION COMPLETED")

    print("--------------------------------------")

    print("Genes analysed:", len(result))

    print(
        "Gained genes:",
        (result["Rewiring_Status"] == "Gained_in_MUT").sum()
    )

    print(
        "Lost genes:",
        (result["Rewiring_Status"] == "Lost_in_MUT").sum()
    )

    print(
        "Genes with significant group-level GO membership:",
        (result["N_Significant_Group_GO_Terms"] > 0).sum()
    )

    print("Unique genomic variants:", len(variant_df))

    print("\nGene-level output:")
    print(args.out)

    print("\nVariant-level output:")
    print(variant_out)


if __name__ == "__main__":
    main()
