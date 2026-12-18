#!/usr/bin/env python3
"""Compare WT and MUT psRNATarget result tables at transcript and gene levels.

Input files are standard psRNATarget tab-separated result files with one
metadata line before the column header. Duplicate miRNA-target transcript
pairs are collapsed using the minimum (best) Expectation score.
"""
import argparse
import re
from pathlib import Path
import pandas as pd

REQUIRED = ["miRNA_Acc.", "Target_Acc.", "Expectation", "Inhibition", "Target_Desc."]
KEY = ["miRNA_Acc.", "Target_Acc."]


def read_result(path, label):
    df = pd.read_csv(path, sep="\t", skiprows=1, dtype=str, comment="#")
    df.columns = [str(c).strip() for c in df.columns]
    missing = [c for c in REQUIRED if c not in df.columns]
    if missing:
        raise ValueError(f"{label} file is missing columns: {missing}. Found: {list(df.columns)}")
    df["Expectation"] = pd.to_numeric(df["Expectation"], errors="coerce")
    df = df.dropna(subset=KEY + ["Expectation"]).copy()
    # Keep the best score for each unique miRNA–transcript pair.
    df = df.sort_values("Expectation").drop_duplicates(KEY, keep="first")
    return df


def gene_id(description):
    if pd.isna(description):
        return ""
    text = str(description)
    patterns = [r"\bgene:([^\s;|]+)", r"\bgene_id[=:]([^\s;|]+)", r"\bParent=([^\s;|]+)"]
    for pattern in patterns:
        m = re.search(pattern, text)
        if m:
            return m.group(1).rstrip(",")
    return "UNPARSED_GENE_ID"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--wt", required=True, help="WT psRNATarget TSV")
    p.add_argument("--mut", required=True, help="MUT psRNATarget TSV")
    p.add_argument("--outdir", required=True, help="Output directory")
    args = p.parse_args()
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    wt = read_result(args.wt, "WT")
    mut = read_result(args.mut, "MUT")
    wt = wt.rename(columns={c: f"WT_{c}" for c in wt.columns if c not in KEY})
    mut = mut.rename(columns={c: f"MUT_{c}" for c in mut.columns if c not in KEY})
    merged = wt.merge(mut, on=KEY, how="outer", indicator=True)

    retained = merged[merged["_merge"] == "both"].copy()
    lost = merged[merged["_merge"] == "left_only"].copy()
    gained = merged[merged["_merge"] == "right_only"].copy()
    retained["Expectation_Change_MUT_minus_WT"] = retained["MUT_Expectation"] - retained["WT_Expectation"]
    retained["Score_Status"] = "Unchanged"
    retained.loc[retained["Expectation_Change_MUT_minus_WT"] < 0, "Score_Status"] = "Lower_expectation_in_MUT"
    retained.loc[retained["Expectation_Change_MUT_minus_WT"] > 0, "Score_Status"] = "Higher_expectation_in_MUT"

    # Transcript-level outputs
    retained.drop(columns="_merge").to_csv(out / "Retained_interactions.tsv", sep="\t", index=False)
    lost.drop(columns="_merge").to_csv(out / "Lost_interactions.tsv", sep="\t", index=False)
    gained.drop(columns="_merge").to_csv(out / "Gained_interactions.tsv", sep="\t", index=False)
    retained[[*KEY, "WT_Expectation", "MUT_Expectation", "Expectation_Change_MUT_minus_WT", "Score_Status", "WT_Inhibition", "MUT_Inhibition"]].to_csv(out / "Target_score_changes.tsv", sep="\t", index=False)

    # Gene-level sets are deduplicated by miRNA–gene pair, keeping the best score.
    for frame, desc_col in [(lost, "WT_Target_Desc."), (gained, "MUT_Target_Desc.")]:
        frame["Gene_ID"] = frame[desc_col].map(gene_id)
    lost_gene = lost[["miRNA_Acc.", "Gene_ID", "Target_Acc.", "WT_Expectation"]].drop_duplicates()
    gained_gene = gained[["miRNA_Acc.", "Gene_ID", "Target_Acc.", "MUT_Expectation"]].drop_duplicates()
    lost_gene.to_csv(out / "Lost_gene_associations.tsv", sep="\t", index=False)
    gained_gene.to_csv(out / "Gained_gene_associations.tsv", sep="\t", index=False)
    pd.DataFrame({"Category": ["WT_only_unique_genes", "MUT_only_unique_genes", "Lost_miRNA_gene_pairs", "Gained_miRNA_gene_pairs"],
                  "Count": [lost_gene.loc[lost_gene.Gene_ID != "UNPARSED_GENE_ID", "Gene_ID"].nunique(),
                            gained_gene.loc[gained_gene.Gene_ID != "UNPARSED_GENE_ID", "Gene_ID"].nunique(),
                            lost_gene.drop_duplicates(["miRNA_Acc.", "Gene_ID"]).shape[0],
                            gained_gene.drop_duplicates(["miRNA_Acc.", "Gene_ID"]).shape[0]]}).to_csv(out / "Gene_level_rewiring_summary.tsv", sep="\t", index=False)

    summary = [
        "WT–MUT psRNATarget comparison", "",
        f"WT unique miRNA–transcript pairs: {len(wt)}",
        f"MUT unique miRNA–transcript pairs: {len(mut)}",
        f"Retained pairs: {len(retained)}",
        f"Lost in MUT: {len(lost)}",
        f"Gained in MUT: {len(gained)}",
        f"Retained pairs with lower expectation in MUT: {(retained['Score_Status'] == 'Lower_expectation_in_MUT').sum()}",
        f"Retained pairs with higher expectation in MUT: {(retained['Score_Status'] == 'Higher_expectation_in_MUT').sum()}",
        f"Retained pairs with unchanged expectation: {(retained['Score_Status'] == 'Unchanged').sum()}",
        "",
        "Note: lower psRNATarget expectation indicates stronger predicted complementarity; predictions are not experimental validation.",
        "Gene IDs are extracted from Target_Desc. using common gene:/gene_id= patterns; inspect UNPARSED_GENE_ID entries before enrichment analysis."
    ]
    (out / "Target_rewiring_summary.txt").write_text("\n".join(summary) + "\n")
    print("WT unique pairs:", len(wt))
    print("MUT unique pairs:", len(mut))
    print("Retained:", len(retained), "Lost:", len(lost), "Gained:", len(gained))
    print("Outputs:", out.resolve())

if __name__ == "__main__":
    main()
