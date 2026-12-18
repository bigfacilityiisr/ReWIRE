"""Merge per-sample miRDP2 predictions into ReWIRE-compatible tables."""

import pandas as pd
from pathlib import Path

dfs = []

for sample, path in zip(snakemake.params.samples, snakemake.input):
    df = pd.read_csv(path)

    if "sample" in df.columns:
        df = df.drop(columns=["sample"])

    df["sample"] = sample
    dfs.append(df)

if not dfs:
    raise ValueError("No sample prediction files were provided.")

merged = pd.concat(dfs, ignore_index=True)

required = {
    "provisional id",
    "consensus mature sequence",
    "precursor sequence",
    "precursor genomic coordinates",
    "sample",
}

missing = required.difference(merged.columns)
if missing:
    raise ValueError(f"Missing required columns: {sorted(missing)}")

non_redundant = merged.drop_duplicates(
    subset=["consensus mature sequence"],
    keep="first"
)

Path(snakemake.output.merged).parent.mkdir(parents=True, exist_ok=True)

merged.to_csv(snakemake.output.merged, index=False)
non_redundant.to_csv(snakemake.output.non_redundant, index=False)

summary = (
    merged.groupby("sample")
    .size()
    .reindex(snakemake.params.samples, fill_value=0)
    .rename("miRNA_count")
    .reset_index()
)

summary.to_csv(snakemake.output.summary, index=False)

print(f"Total predictions: {len(merged)}")
print(f"Non-redundant mature sequences: {len(non_redundant)}")
print(summary.to_string(index=False))
