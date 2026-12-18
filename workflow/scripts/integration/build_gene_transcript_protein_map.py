#!/usr/bin/env python3

import argparse
import sys
from urllib.parse import unquote


def parse_attributes(text):
    result = {}
    for item in text.strip().split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            result[unquote(key)] = unquote(value)
    return result


def clean_id(value):
    if not value:
        return ""

    value = value.strip()

    for prefix in (
        "gene:", "gene-",
        "transcript:", "transcript-",
        "rna-", "protein:", "protein-",
        "cds:", "cds-"
    ):
        if value.startswith(prefix):
            return value[len(prefix):]

    return value


def get_value(attributes, keys):
    for key in keys:
        value = attributes.get(key)
        if value:
            return clean_id(value.split(",")[0])
    return ""


def build_mapping(gff_file):

    transcript_to_gene = {}
    transcript_to_proteins = {}
    gene_ids = set()

    with open(gff_file) as handle:

        for line in handle:

            if line.startswith("#") or not line.strip():
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) != 9:
                continue

            feature = fields[2].lower()
            attributes = parse_attributes(fields[8])

            if feature in ("gene", "pseudogene"):

                gene = get_value(
                    attributes,
                    ("gene_id", "gene", "ID", "Name")
                )

                if gene:
                    gene_ids.add(gene)

            elif feature in (
                "mrna", "transcript", "ncrna",
                "lnc_rna", "trna", "rrna",
                "snrna", "snorna"
            ):

                transcript = get_value(
                    attributes,
                    ("transcript_id", "ID")
                )

                gene = get_value(
                    attributes,
                    ("gene_id", "gene", "Parent")
                )

                if transcript and gene:
                    transcript_to_gene[transcript] = gene

            elif feature == "cds":

                protein = get_value(
                    attributes,
                    ("protein_id",)
                )

                parents = attributes.get(
                    "Parent",
                    attributes.get("transcript_id", "")
                )

                for parent in parents.split(","):

                    transcript = clean_id(parent)

                    if transcript and protein:
                        transcript_to_proteins.setdefault(
                            transcript, set()
                        ).add(protein)

    transcript_mapping = sorted(
        (gene, transcript)
        for transcript, gene in transcript_to_gene.items()
        if not gene_ids or gene in gene_ids
    )

    protein_mapping = set()

    for transcript, proteins in transcript_to_proteins.items():

        gene = transcript_to_gene.get(transcript)

        if not gene:
            continue

        if gene_ids and gene not in gene_ids:
            continue

        for protein in proteins:
            protein_mapping.add((gene, transcript, protein))

    return transcript_mapping, sorted(protein_mapping)


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument("--gff", required=True)
    parser.add_argument("--transcript-out", required=True)
    parser.add_argument("--protein-out", required=True)

    args = parser.parse_args()

    transcript_mapping, protein_mapping = build_mapping(args.gff)

    with open(args.transcript_out, "w") as output:
        for gene, transcript in transcript_mapping:
            output.write(f"{gene}\t{transcript}\n")

    with open(args.protein_out, "w") as output:
        for gene, transcript, protein in protein_mapping:
            output.write(f"{gene}\t{transcript}\t{protein}\n")

    print("GFF3 mapping completed")
    print("----------------------")
    print("Gene-transcript mappings:", len(transcript_mapping))
    print("Gene-transcript-protein mappings:", len(protein_mapping))

    if not transcript_mapping or not protein_mapping:
        sys.exit("ERROR: One or both mapping outputs are empty.")


if __name__ == "__main__":
    main()
