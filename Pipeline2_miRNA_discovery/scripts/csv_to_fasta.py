"""Convert the non-redundant miRNA prediction table to a mature-miRNA FASTA.

Invoked by rules/mirna_to_fasta.smk via Snakemake's `script:` directive, so
input/output paths come from the `snakemake` object rather than sys.argv.
"""
import pandas as pd

df = pd.read_csv(snakemake.input[0])

with open(snakemake.output[0], "w") as f:
    for _, row in df.iterrows():
        seq = row["consensus mature sequence"]
        name = row["provisional id"]
        f.write(f">{name}\n{seq}\n")
