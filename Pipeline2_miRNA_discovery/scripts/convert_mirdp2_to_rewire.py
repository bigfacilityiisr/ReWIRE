import pandas as pd
from pathlib import Path

input_file = Path(str(snakemake.input.prediction))
output_file = Path(str(snakemake.output.filtered))
sample = snakemake.wildcards.sample

input_columns = [
    "chromosome", "strand", "read_id", "provisional id",
    "consensus mature coordinates", "precursor coordinates",
    "consensus mature sequence", "precursor sequence",
]

output_columns = [
    "provisional id", "strand", "read_id",
    "consensus mature sequence",
    *[f"field_{i}" for i in range(5, 16)],
    "precursor sequence", "precursor genomic coordinates", "sample",
]

output_file.parent.mkdir(parents=True, exist_ok=True)

if input_file.stat().st_size == 0:
    output = pd.DataFrame(columns=output_columns)
else:
    df = pd.read_csv(
        input_file, sep="\t", header=None,
        names=input_columns, dtype=str
    )

    if df.shape[1] != 8:
        raise ValueError(
            f"{sample}: expected 8 miRDP2 columns, found {df.shape[1]}"
        )

    df = df.dropna(subset=[
        "chromosome", "strand", "provisional id",
        "precursor coordinates",
        "consensus mature sequence", "precursor sequence",
    ])

    valid = (
        df["consensus mature sequence"].str.fullmatch(
            r"[ACGTUacgtu]+", na=False
        )
        & df["precursor sequence"].str.fullmatch(
            r"[ACGTUacgtu]+", na=False
        )
    )
    df = df.loc[valid].copy()

    output = pd.DataFrame("", index=df.index, columns=output_columns)
    output["provisional id"] = df["provisional id"]
    output["strand"] = df["strand"]
    output["read_id"] = df["read_id"]
    output["consensus mature sequence"] = df["consensus mature sequence"]
    output["precursor sequence"] = df["precursor sequence"]
    output["precursor genomic coordinates"] = (
        df["chromosome"] + ":" + df["precursor coordinates"]
    )
    output["sample"] = sample

output.to_csv(output_file, index=False)
print(f"{sample}: converted {len(output)} miRDP2 predictions")
