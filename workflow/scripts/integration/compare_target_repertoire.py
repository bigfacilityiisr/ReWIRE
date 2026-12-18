#!/usr/bin/env python3

import argparse
import csv
import os
import sys


def read_mapping(mapping_file):
    transcript_to_gene = {}

    with open(mapping_file) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")

            if len(fields) < 2:
                continue

            gene_id, transcript_id = fields[:2]

            if transcript_id in transcript_to_gene:
                if transcript_to_gene[transcript_id] != gene_id:
                    raise ValueError(
                        f"Transcript maps to multiple genes: {transcript_id}"
                    )

            transcript_to_gene[transcript_id] = gene_id

    return transcript_to_gene


def read_target_genes(target_file, transcript_to_gene):
    genes = set()
    unmapped = set()

    with open(target_file, newline="") as handle:
        lines = (line for line in handle if not line.startswith("#"))
        reader = csv.reader(lines, delimiter="\t")

        header = None

        for row in reader:
            if "Target_Acc." in row:
                header = row
                break

        if header is None:
            raise ValueError(
                f"Could not find Target_Acc. header in {target_file}"
            )

        target_index = header.index("Target_Acc.")

        for row in reader:
            if len(row) <= target_index:
                continue

            transcript_id = row[target_index].strip()

            if not transcript_id or transcript_id == "Target_Acc.":
                continue

            gene_id = transcript_to_gene.get(transcript_id)

            if gene_id:
                genes.add(gene_id)
            else:
                unmapped.add(transcript_id)

    return genes, unmapped


def write_set(path, values):
    with open(path, "w") as handle:
        for value in sorted(values):
            handle.write(value + "\n")


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("--wt", required=True)
    parser.add_argument("--mut", required=True)
    parser.add_argument("--mapping", required=True)
    parser.add_argument("--outdir", required=True)

    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    transcript_to_gene = read_mapping(args.mapping)

    wt_genes, wt_unmapped = read_target_genes(
        args.wt, transcript_to_gene
    )

    mut_genes, mut_unmapped = read_target_genes(
        args.mut, transcript_to_gene
    )

    common = wt_genes & mut_genes
    lost = wt_genes - mut_genes
    gained = mut_genes - wt_genes

    write_set(os.path.join(args.outdir, "WT_genes.txt"), wt_genes)
    write_set(os.path.join(args.outdir, "MUT_genes.txt"), mut_genes)
    write_set(os.path.join(args.outdir, "common_genes.txt"), common)
    write_set(os.path.join(args.outdir, "lost_genes.txt"), lost)
    write_set(os.path.join(args.outdir, "gained_genes.txt"), gained)

    print("Target repertoire comparison")
    print("----------------------------")
    print(f"WT target genes: {len(wt_genes)}")
    print(f"MUT target genes: {len(mut_genes)}")
    print(f"Common genes: {len(common)}")
    print(f"Lost genes: {len(lost)}")
    print(f"Gained genes: {len(gained)}")
    print(f"Unmapped WT transcripts: {len(wt_unmapped)}")
    print(f"Unmapped MUT transcripts: {len(mut_unmapped)}")

    if wt_unmapped:
        print("Examples of unmapped WT:", sorted(wt_unmapped)[:5])

    if mut_unmapped:
        print("Examples of unmapped MUT:", sorted(mut_unmapped)[:5])


if __name__ == "__main__":
    main()
