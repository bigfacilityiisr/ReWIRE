import csv
import gzip
import re
from collections import defaultdict

DNA = set("ACGT")
COMP = str.maketrans("ACGT", "TGCA")


def reverse_complement(seq):
    return seq.translate(COMP)[::-1]


def read_fasta(path):
    sequences = {}
    name = None
    parts = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    sequences[name] = "".join(parts).upper()
                name = line[1:].split()[0]
                parts = []
            else:
                parts.append(line)
    if name is not None:
        sequences[name] = "".join(parts).upper()
    return sequences


def read_vcf(path):
    variants = defaultdict(list)
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as handle:
        samples = []
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip().split("\t")[9:]
                continue
            if line.startswith("#") or not samples:
                continue

            fields = line.rstrip().split("\t")
            chrom, pos, _, ref, alt, _, filt, _, fmt = fields[:9]

            if filt not in ("PASS", "."):
                continue
            if len(ref) != 1 or len(alt) != 1:
                continue
            if ref not in DNA or alt not in DNA:
                continue

            format_keys = fmt.split(":")
            if "GT" not in format_keys:
                continue
            gt_index = format_keys.index("GT")

            for sample, sample_field in zip(samples, fields[9:]):
                values = sample_field.split(":")
                if len(values) <= gt_index:
                    continue
                gt = values[gt_index]
                alleles = re.split(r"[/|]", gt)
                if "1" not in alleles:
                    continue
                if any(a not in ("0", "1") for a in alleles):
                    continue

                if all(a == "1" for a in alleles):
                    zygosity = "hom_alt"
                else:
                    zygosity = "het"

                variants[chrom].append({
                    "pos": int(pos),
                    "ref": ref,
                    "alt": alt,
                    "sample": sample,
                    "gt": gt,
                    "zygosity": zygosity
                })

    return variants


def main():
    merged_csv = str(snakemake.input.merged_csv)
    vcf_path = str(snakemake.input.vcf)
    reference_path = str(snakemake.input.reference)

    out = snakemake.output
    genome = read_fasta(reference_path)
    variants = read_vcf(vcf_path)

    with open(merged_csv, newline="") as handle:
        rows = list(csv.DictReader(handle))

    # Keep unique precursor/mature combinations.
    unique = {}
    for row in rows:
        precursor = row.get("precursor sequence", "").upper().replace("U", "T")
        mature = row.get("consensus mature sequence", "").upper().replace("U", "T")
        coords = row.get("precursor genomic coordinates", "")
        strand = row.get("strand", "")
        pid = row.get("provisional id", "precursor")

        if not precursor or not mature or strand not in ("+", "-"):
            continue

        key = (pid, strand, precursor, mature, coords)
        if key not in unique:
            unique[key] = {
                "id": pid,
                "strand": strand,
                "precursor": precursor,
                "mature": mature,
                "coords": coords,
                "samples": set()
            }
        sample = row.get("sample", "")
        if sample:
            unique[key]["samples"].add(sample)

    wt_records = []
    mut_records = []
    wt_mature_records = []
    mut_mature_records = []
    candidate_rows = []
    qc_rows = []
    overlap_rows = []

    for item in unique.values():
        pid = item["id"]
        strand = item["strand"]
        precursor = item["precursor"]
        mature = item["mature"]
        coords = item["coords"]

        match = re.match(r"^([^:]+):(\d+)\.\.(\d+)$", coords)
        if not match:
            qc_rows.append([pid, coords, "invalid_coordinate_format"])
            continue

        chrom, reported_start, reported_end = match.groups()
        reported_start = int(reported_start)
        reported_end = int(reported_end)

        if chrom not in genome:
            qc_rows.append([pid, coords, "chromosome_not_found_in_reference"])
            continue

        reference = genome[chrom]
        genomic_precursor = precursor if strand == "+" else reverse_complement(precursor)

        # Validate the precursor by exact matching within +/- 10 bp
        # of the reported coordinates.
        window_start = max(0, reported_start - 1 - 10)
        window_end = min(len(reference), reported_end + 10)
        window = reference[window_start:window_end]

        positions = []
        offset = window.find(genomic_precursor)
        while offset >= 0:
            positions.append(offset)
            offset = window.find(genomic_precursor, offset + 1)

        if len(positions) != 1:
            status = "sequence_not_found_near_coordinates" if not positions else "ambiguous_reference_match"
            qc_rows.append([pid, coords, status])
            continue

        genomic_start = window_start + positions[0]  # zero-based
        genomic_end = genomic_start + len(precursor)  # exclusive

        mature_start = precursor.find(mature)
        if mature_start < 0:
            qc_rows.append([pid, coords, "mature_sequence_not_found_in_precursor"])
            continue

        sample_names = ",".join(sorted(item["samples"]))

        for variant in variants.get(chrom, []):
            pos = variant["pos"]
            if not (genomic_start < pos <= genomic_end):
                continue

            ref = variant["ref"]
            alt = variant["alt"]
            ref_genome = reference[pos - 1]

            if ref_genome != ref:
                overlap_rows.append([
                    pid, chrom, pos, ref, alt, variant["sample"],
                    variant["gt"], "reference_allele_mismatch"
                ])
                continue

            rel_pos = genomic_end - pos + 1 if strand == "-" else pos - genomic_start
            transcript_ref = ref if strand == "+" else ref.translate(COMP)
            transcript_alt = alt if strand == "+" else alt.translate(COMP)

            if precursor[rel_pos - 1] != transcript_ref:
                overlap_rows.append([
                    pid, chrom, pos, ref, alt, variant["sample"],
                    variant["gt"], "precursor_allele_mismatch"
                ])
                continue

            mutant = (
                precursor[:rel_pos - 1]
                + transcript_alt
                + precursor[rel_pos:]
            )

            mature_end = mature_start + len(mature)
            wt_mature = precursor[mature_start:mature_end]
            mut_mature = mutant[mature_start:mature_end]

            seed_start = mature_start + 2  # 1-based mature position 2
            seed_end = mature_start + 8    # 1-based mature position 8
            seed_affected = seed_start <= rel_pos <= seed_end
            mature_affected = mature_start < rel_pos <= mature_end

            candidate_id = (
                f"{pid}_{chrom}_{pos}_{ref}_{alt}_{variant['sample']}"
            )
            candidate_id = re.sub(r"[^A-Za-z0-9_.-]", "_", candidate_id)

            wt_records.append((candidate_id, precursor.replace("T", "U")))
            mut_records.append((candidate_id, mutant.replace("T", "U")))
            wt_mature_records.append((candidate_id, wt_mature.replace("T", "U")))
            mut_mature_records.append((candidate_id, mut_mature.replace("T", "U")))

            candidate_rows.append([
                candidate_id, pid, chrom, pos, ref, alt, strand,
                rel_pos, variant["sample"], variant["gt"],
                variant["zygosity"], sample_names,
                "yes" if variant["sample"] in item["samples"] else "no",
                "yes" if mature_affected else "no",
                "yes" if seed_affected else "no"
            ])

            overlap_rows.append([
                pid, chrom, pos, ref, alt, variant["sample"],
                variant["gt"], "valid_candidate"
            ])

    def write_fasta(path, records):
        with open(path, "w") as handle:
            for name, sequence in records:
                handle.write(f">{name}\n")
                for i in range(0, len(sequence), 70):
                    handle.write(sequence[i:i + 70] + "\n")

    write_fasta(out.wt, wt_records)
    write_fasta(out.mut, mut_records)
    write_fasta(out.wt_mature, wt_mature_records)
    write_fasta(out.mut_mature, mut_mature_records)

    with open(out.summary, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "Candidate_ID", "Precursor_ID", "Chromosome", "Position",
            "Genomic_REF", "Genomic_ALT", "Strand", "Precursor_Position",
            "VCF_Sample", "Genotype", "Zygosity", "miRNA_Detection_Samples",
            "Sample_Match", "Mature_Region_Affected", "Seed_Region_Affected"
        ])
        writer.writerows(candidate_rows)

    with open(out.qc, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["Precursor_ID", "Reported_Coordinates", "QC_Status"])
        writer.writerows(qc_rows)

    with open(out.overlaps, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "Precursor_ID", "Chromosome", "Position", "REF", "ALT",
            "VCF_Sample", "Genotype", "Status"
        ])
        writer.writerows(overlap_rows)

    with open(out.seed, "w") as handle:
        handle.write("Seed region: mature miRNA positions 2-8 (1-based).\n")
        handle.write("See candidate_summary.tsv for candidate-wise seed effects.\n")
        for row in candidate_rows:
            handle.write(
                f"{row[0]}\tSeed affected: {row[14]}\t"
                f"Mature region affected: {row[13]}\n"
            )

    print(f"Unique precursor records: {len(unique)}")
    print(f"Valid SNP candidates: {len(candidate_rows)}")
    print(f"Precursor mapping/QC exclusions: {len(qc_rows)}")


main()
