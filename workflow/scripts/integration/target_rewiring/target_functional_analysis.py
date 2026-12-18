#!/usr/bin/env python3

import argparse
import csv
import os
import math
from collections import defaultdict


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def attrs(text):
    result = {}
    for item in text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            result[key] = value
    return result


def clean_id(value, prefixes=()):
    """Remove common annotation prefixes from an identifier."""
    if not value:
        return ""

    value = value.strip()

    for prefix in prefixes:
        if value.startswith(prefix):
            value = value[len(prefix):]
            break

    return value


def genes_from_gff(path):
    """
    Extract gene, transcript and protein mappings from GFF3.

    Supports common NCBI and Ensembl-style identifiers.
    """
    genes = {}
    transcript_to_gene = {}
    protein_to_gene = {}

    gene_prefixes = ("gene-", "gene:")
    transcript_prefixes = ("rna-", "transcript-", "transcript:")

    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue

            feature = fields[2].lower()
            a = attrs(fields[8])

            if feature in ("gene", "pseudogene"):
                gid = (
                    a.get("gene")
                    or a.get("gene_id")
                    or clean_id(a.get("ID"), gene_prefixes)
                    or a.get("Name")
                    or ""
                ).strip()

                if gid:
                    genes[gid] = {
                        "Description": a.get(
                            "description",
                            a.get("Note", a.get("product", ""))
                        ),
                        "Seqid": fields[0],
                        "Start": fields[3],
                        "End": fields[4],
                        "Strand": fields[6]
                    }

            elif feature in ("mrna", "transcript"):
                tid = (
                    a.get("transcript_id")
                    or clean_id(a.get("ID"), transcript_prefixes)
                    or ""
                ).strip()

                parent = clean_id(
                    a.get("Parent", ""),
                    gene_prefixes
                )

                if tid and parent:
                    transcript_to_gene[tid] = parent

            elif feature == "cds":
                protein = clean_id(
                    a.get("protein_id", ""),
                    ("protein:", "protein-")
                )

                transcript = clean_id(
                    a.get("Parent", ""),
                    transcript_prefixes
                )

                if protein and transcript:
                    protein_to_gene[protein] = transcript_to_gene.get(
                        transcript, ""
                    )

    return genes, transcript_to_gene, protein_to_gene
def logc(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return (
        math.lgamma(n + 1)
        - math.lgamma(k + 1)
        - math.lgamma(n - k + 1)
    )


def hypergeom_tail(N, K, n, k):
    values = [
        logc(K, i) + logc(N - K, n - i) - logc(N, n)
        for i in range(k, min(K, n) + 1)
        if 0 <= n - i <= N - K
    ]

    if not values:
        return 1.0

    maximum = max(values)
    return min(
        1.0,
        math.exp(maximum) *
        sum(math.exp(v - maximum) for v in values)
    )


def benjamini_hochberg(p_values):
    order = sorted(
        range(len(p_values)),
        key=lambda i: p_values[i]
    )

    q_values = [1.0] * len(p_values)
    running = 1.0

    for j in range(len(p_values) - 1, -1, -1):
        i = order[j]
        running = min(
            running,
            p_values[i] * len(p_values) / (j + 1)
        )
        q_values[i] = min(1.0, running)

    return q_values


def read_gene2go(path, gene_go, go_description, go_sources):
    for row in read_tsv(path):
        gene = row.get("Gene_ID", "").strip()
        go = row.get("GO_ID", "").strip()
        description = row.get("Description", "").strip()

        if gene and go:
            gene_go[gene].add(go)
            go_sources[gene][go].add("gene2go")

            if description and not go_description.get(go):
                go_description[go] = description


def read_interproscan(
    path,
    protein_to_gene,
    gene_go,
    go_description,
    go_sources,
    gene_domains
):
    mapped_proteins = set()
    unmapped_proteins = set()

    with open(path) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")

            if len(fields) != 15:
                continue

            protein = fields[0]
            analysis = fields[3]
            signature = fields[4]
            signature_description = fields[5]
            interpro_id = fields[11]
            interpro_description = fields[12]
            go_field = fields[13]

            gene = protein_to_gene.get(protein, "")

            if not gene:
                unmapped_proteins.add(protein)
                continue

            mapped_proteins.add(protein)

            if analysis and signature:
                gene_domains[gene].add(
                    f"{analysis}:{signature}:{signature_description}"
                )

            if interpro_id and interpro_id != "-":
                gene_domains[gene].add(
                    f"InterPro:{interpro_id}:{interpro_description}"
                )

            if go_field and go_field != "-":
                for item in go_field.split("|"):
                    item = item.strip()

                    if not item.startswith("GO:"):
                        continue

                    go = item.split("(")[0].strip()

                    if go:
                        gene_go[gene].add(go)
                        go_sources[gene][go].add("InterProScan")

    return mapped_proteins, unmapped_proteins


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("--gained", required=True)
    parser.add_argument("--lost", required=True)
    parser.add_argument("--gff", required=True)
    parser.add_argument("--gene2go", required=True)
    parser.add_argument("--interproscan", default=None)
    parser.add_argument("--outdir", required=True)

    args = parser.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    genes, transcript_to_gene, protein_to_gene = genes_from_gff(
        args.gff
    )

    gene_go = defaultdict(set)
    go_description = {}
    go_sources = defaultdict(lambda: defaultdict(set))
    gene_domains = defaultdict(set)

    read_gene2go(
        args.gene2go,
        gene_go,
        go_description,
        go_sources
    )

    mapped_proteins = set()
    unmapped_proteins = set()

    if args.interproscan:
        mapped_proteins, unmapped_proteins = read_interproscan(
            args.interproscan,
            protein_to_gene,
            gene_go,
            go_description,
            go_sources,
            gene_domains
        )

    gained = {
        row["Gene_ID"].strip()
        for row in read_tsv(args.gained)
        if row.get("Gene_ID", "").strip()
    }

    lost = {
        row["Gene_ID"].strip()
        for row in read_tsv(args.lost)
        if row.get("Gene_ID", "").strip()
    }

    all_genes = gained | lost

    annotation_path = os.path.join(
        args.outdir,
        "Target_gene_functional_annotation.tsv"
    )

    annotation_fields = [
        "Gene_ID",
        "Rewiring_Status",
        "Description",
        "GO_IDs",
        "GO_Annotation_Sources",
        "InterPro_Domains_and_Signatures",
        "Seqid",
        "Start",
        "End",
        "Strand"
    ]

    with open(annotation_path, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=annotation_fields,
            delimiter="\t"
        )
        writer.writeheader()

        for gene in sorted(all_genes):
            info = genes.get(gene, {})

            if gene in gained and gene in lost:
                status = "Both"
            elif gene in gained:
                status = "Gained_in_MUT"
            else:
                status = "Lost_in_MUT"

            source_text = []
            for go in sorted(gene_go[gene]):
                sources = ",".join(sorted(go_sources[gene][go]))
                source_text.append(f"{go}:{sources}")

            writer.writerow({
                "Gene_ID": gene,
                "Rewiring_Status": status,
                "Description": info.get("Description", ""),
                "GO_IDs": ";".join(sorted(gene_go[gene])),
                "GO_Annotation_Sources": ";".join(source_text),
                "InterPro_Domains_and_Signatures": ";".join(
                    sorted(gene_domains[gene])
                ),
                "Seqid": info.get("Seqid", ""),
                "Start": info.get("Start", ""),
                "End": info.get("End", ""),
                "Strand": info.get("Strand", "")
            })

    universe = {
        gene for gene in genes
        if gene_go[gene]
    }

    term_members = defaultdict(set)

    for gene in universe:
        for go in gene_go[gene]:
            term_members[go].add(gene)

    enrichment = []

    for group, gene_set in (
        ("Gained_in_MUT", gained),
        ("Lost_in_MUT", lost),
        ("Combined", all_genes)
    ):
        sample = gene_set & universe

        if not sample:
            continue

        temporary = []

        for go, members in term_members.items():
            overlap = len(sample & members)

            if overlap:
                p_value = hypergeom_tail(
                    len(universe),
                    len(members),
                    len(sample),
                    overlap
                )

                temporary.append((go, overlap, p_value))

        q_values = benjamini_hochberg(
            [item[2] for item in temporary]
        )

        for (go, overlap, p_value), q_value in zip(
            temporary, q_values
        ):
            enrichment.append({
                "Group": group,
                "GO_ID": go,
                "GO_Description": go_description.get(go, ""),
                "Input_Genes": len(sample),
                "Universe_Genes": len(universe),
                "Overlap_Genes": overlap,
                "P_value": p_value,
                "FDR": q_value
            })

    enrichment_path = os.path.join(
        args.outdir,
        "GO_enrichment.tsv"
    )

    enrichment_fields = [
        "Group",
        "GO_ID",
        "GO_Description",
        "Input_Genes",
        "Universe_Genes",
        "Overlap_Genes",
        "P_value",
        "FDR"
    ]

    with open(enrichment_path, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=enrichment_fields,
            delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(enrichment)

    print("Target genes:", len(all_genes))
    print("Genes in GO background:", len(universe))
    print("Genes mapped to proteins:", len(set(protein_to_gene.values())))
    print("InterProScan proteins mapped:", len(mapped_proteins))
    print("InterProScan proteins unmapped:", len(unmapped_proteins))
    print("Unique GO terms:", len({
        go for values in gene_go.values() for go in values
    }))
    print("InterProScan enabled:", bool(args.interproscan))


if __name__ == "__main__":
    main()















