#!/usr/bin/env python3

import re
import pandas as pd
from pathlib import Path

import argparse

parser = argparse.ArgumentParser()
parser.add_argument("--input-dir", required=True)
parser.add_argument("--output-dir", required=True)
args = parser.parse_args()

BASE = Path(args.input_dir)
OUT = Path(args.output_dir)
OUT.mkdir(parents=True, exist_ok=True)

def parse_rnafold(path):
    records = {}
    lines = path.read_text().splitlines()

    for i, line in enumerate(lines):
        if not line.startswith(">") or i + 2 >= len(lines):
            continue

        cid = line[1:].strip()
        sequence = lines[i + 1].strip()
        structure_line = lines[i + 2].strip()

        match = re.search(r'\(\s*(-?\d+(?:\.\d+)?)\s*\)\s*$', structure_line)
        if not match:
            continue

        structure = structure_line.split()[0]
        if len(sequence) != len(structure):
            raise ValueError(f"Sequence/structure length mismatch: {cid}")

        records[cid] = {
            "sequence": sequence,
            "structure": structure,
            "mfe": float(match.group(1))
        }

    return records


def get_pairs(structure):
    stack = []
    pairs = set()

    for position, char in enumerate(structure, start=1):
        if char == "(":
            stack.append(position)
        elif char == ")":
            if stack:
                partner = stack.pop()
                pairs.add((partner, position))

    return pairs


def partner_map(pairs):
    result = {}
    for a, b in pairs:
        result[a] = b
        result[b] = a
    return result


wt = parse_rnafold(BASE / "WT_precursor.fold")
mut = parse_rnafold(BASE / "MUT_precursor.fold")

summary = pd.read_csv(BASE / "candidate_summary.tsv", sep="\t")

rows = []

for cid in sorted(set(wt) & set(mut)):
    w = wt[cid]
    m = mut[cid]

    wp = get_pairs(w["structure"])
    mp = get_pairs(m["structure"])

    wmap = partner_map(wp)
    mmap = partner_map(mp)

    row_info = summary.loc[summary["Candidate_ID"] == cid].iloc[0]
    pos = int(row_info["Precursor_Position"])

    wt_partner = wmap.get(pos)
    mut_partner = mmap.get(pos)

    if wt_partner is not None and mut_partner is None:
        variant_effect = "Paired_to_unpaired"
    elif wt_partner is None and mut_partner is not None:
        variant_effect = "Unpaired_to_paired"
    elif wt_partner != mut_partner:
        variant_effect = "Pairing_partner_changed"
    else:
        variant_effect = "No_pairing_change"

    lost_pairs = wp - mp
    gained_pairs = mp - wp

    rows.append({
        "Candidate_ID": cid,
        "Precursor_ID": row_info["Precursor_ID"],
        "Chromosome": row_info["Chromosome"],
        "Position": row_info["Position"],
        "Genomic_REF": row_info["Genomic_REF"],
        "Genomic_ALT": row_info["Genomic_ALT"],
        "Strand": row_info["Strand"],
        "Precursor_Position": pos,
        "WT_MFE": w["mfe"],
        "MUT_MFE": m["mfe"],
        "Delta_MFE": round(m["mfe"] - w["mfe"], 4),
        "WT_Variant_Base": w["sequence"][pos - 1],
        "MUT_Variant_Base": m["sequence"][pos - 1],
        "WT_Pairing_Partner": wt_partner,
        "MUT_Pairing_Partner": mut_partner,
        "Variant_Structural_Effect": variant_effect,
        "WT_Total_Base_Pairs": len(wp),
        "MUT_Total_Base_Pairs": len(mp),
        "Lost_Base_Pairs": len(lost_pairs),
        "Gained_Base_Pairs": len(gained_pairs),
        "Base_Pair_Distance": len(lost_pairs) + len(gained_pairs),
        "Mature_Region_Affected": row_info["Mature_Region_Affected"],
        "Seed_Region_Affected": row_info["Seed_Region_Affected"]
    })

details = pd.DataFrame(rows)

details.to_csv(OUT / "Structural_Comparison_All_Candidates.tsv",
               sep="\t", index=False)

# Summarise unique genomic SNPs rather than counting overlapping
# precursor records as independent variants.
snp_summary = details.groupby(
    ["Chromosome", "Position", "Genomic_REF", "Genomic_ALT"],
    dropna=False
).agg(
    Precursor_Records=("Candidate_ID", "count"),
    Mean_Delta_MFE=("Delta_MFE", "mean"),
    Max_Absolute_Delta_MFE=("Delta_MFE", lambda x: x.abs().max()),
    Total_Lost_Pairs=("Lost_Base_Pairs", "sum"),
    Total_Gained_Pairs=("Gained_Base_Pairs", "sum"),
    Mature_Region_Records=("Mature_Region_Affected",
        lambda x: (x == "yes").sum()),
    Seed_Region_Records=("Seed_Region_Affected",
        lambda x: (x == "yes").sum())
).reset_index()

snp_summary.to_csv(OUT / "Structural_Comparison_Unique_SNPs.tsv",
                   sep="\t", index=False)

print("Structural analysis completed.")
print("WT records:", len(wt))
print("MUT records:", len(mut))
print("Matched candidates:", len(details))
print("\nVariant-position structural effects:")
print(details["Variant_Structural_Effect"].value_counts())
print("\nMature-region candidates:")
print(details.loc[
    details["Mature_Region_Affected"] == "yes",
    ["Candidate_ID", "Delta_MFE", "WT_Pairing_Partner",
     "MUT_Pairing_Partner", "Variant_Structural_Effect",
     "Base_Pair_Distance"]
].to_string(index=False))
print("\nUnique genomic SNPs:", len(snp_summary))
print("\nOutput files:")
print("Structural_Comparison_All_Candidates.tsv")
print("Structural_Comparison_Unique_SNPs.tsv")
