#!/usr/bin/env bash
set -euo pipefail

PROJECT="/Users/quinnmoon/Downloads/PRB_SSBS/genomes"

MANIFEST="${PROJECT}/integrated_functional_figures/functional_annotation_input_manifest.tsv"

REFERENCE_FASTA="${PROJECT}/denit/nirK_BLAST.fasta"

OUTPUT="${PROJECT}/denit/NirK_BLASTp_results"

DATABASE="${OUTPUT}/database/nirK_references"

THREADS=4
EVALUE="1e-3"

mkdir -p "${OUTPUT}/database"

# ============================================================
# CHECK PROGRAMS AND INPUTS
# ============================================================

for PROGRAM in blastp makeblastdb python3; do
    if ! command -v "${PROGRAM}" >/dev/null 2>&1; then
        echo "Missing program: ${PROGRAM}" >&2
        echo "If using Homebrew, BLAST+ can be installed with: brew install blast" >&2
        exit 1
    fi
done

if [[ ! -s "${REFERENCE_FASTA}" ]]; then
    echo "Reference FASTA missing or empty: ${REFERENCE_FASTA}" >&2
    exit 1
fi

if [[ ! -f "${MANIFEST}" ]]; then
    echo "Manifest not found: ${MANIFEST}" >&2
    exit 1
fi

# ============================================================
# READ AND VALIDATE THE FIVE ORIGINAL PROTEOME PATHS
# ============================================================

python3 - "${MANIFEST}" "${OUTPUT}/proteome_inputs.tsv" <<'PY'
import csv
import os
import sys

manifest_path, output_path = sys.argv[1:3]
genome_order = ["Para", "Pen", "Sced", "Acr", "Exo"]
paths = {}

with open(manifest_path, encoding="utf-8-sig", newline="") as handle:
    reader = csv.DictReader(handle, delimiter="\t")

    if not {"genome", "protein_file"}.issubset(reader.fieldnames or []):
        raise SystemExit(
            "Manifest must contain genome and protein_file columns."
        )

    for row in reader:
        genome = row["genome"].strip()

        if genome.lower() in {"sced", "scedo", "scedosporium"}:
            genome = "Sced"

        if genome not in genome_order:
            continue

        path = row["protein_file"].strip()

        if genome in paths and paths[genome] != path:
            raise SystemExit(f"Conflicting proteome paths for {genome}.")

        paths[genome] = path

with open(output_path, "w", encoding="utf-8", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")

    for genome in genome_order:
        if genome not in paths:
            raise SystemExit(f"No proteome listed for {genome}.")

        path = paths[genome]

        if not os.path.isfile(path) or os.path.getsize(path) == 0:
            raise SystemExit(
                f"Proteome missing or empty for {genome}: {path}"
            )

        writer.writerow([genome, path])
        print(f"{genome}: {path}")
PY

# ============================================================
# CLEAN NirK REFERENCE FASTA HEADERS
#
# Creates a separate copy.
# Replaces spaces/tabs in headers with underscores.
# Sequence lines remain unchanged.
# ============================================================

CLEAN_REFERENCE="${OUTPUT}/database/nirK_references_clean.fasta"

python3 - "${REFERENCE_FASTA}" "${CLEAN_REFERENCE}" <<'PY'
import re
import sys

input_file, output_file = sys.argv[1:3]
seen_headers = set()
header_count = 0

with open(input_file, encoding="utf-8-sig") as source, \
     open(output_file, "w", encoding="utf-8") as destination:

    for line in source:
        if line.startswith(">"):
            header = line[1:].strip()
            cleaned_header = re.sub(r"\s+", "_", header)

            if not cleaned_header:
                raise SystemExit("An empty FASTA header was found.")

            if cleaned_header in seen_headers:
                raise SystemExit(
                    f"Duplicate header after cleaning: {cleaned_header}"
                )

            seen_headers.add(cleaned_header)
            destination.write(">" + cleaned_header + "\n")
            header_count += 1
        else:
            destination.write(line)

if header_count == 0:
    raise SystemExit("No FASTA headers were found.")

print(f"Cleaned {header_count} reference headers.")
print(f"Cleaned FASTA: {output_file}")
PY

# Use the cleaned copy for database construction.
REFERENCE_FASTA="${CLEAN_REFERENCE}"

# ============================================================
# BUILD PROTEIN DATABASE FROM nirK_BLAST.fasta
# ============================================================

makeblastdb \
    -in "${REFERENCE_FASTA}" \
    -dbtype prot \
    -out "${DATABASE}" \
    -title "User-provided NirK reference proteins"

# ============================================================
# SEARCH FIVE PROTEOMES
#
# Query IDs are your fungal protein identifiers.
# ============================================================

while IFS=$'\t' read -r GENOME PROTEOME; do

    echo
    echo "Starting ${GENOME}: $(date)"

    blastp \
        -query "${PROTEOME}" \
        -db "${DATABASE}" \
        -evalue "${EVALUE}" \
        -num_threads "${THREADS}" \
        -seg yes \
        -outfmt "6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore qcovhsp" \
        -out "${OUTPUT}/${GENOME}_vs_NirK.tsv"

    echo "Finished ${GENOME}: $(date)"

done < "${OUTPUT}/proteome_inputs.tsv"

# ============================================================
# COMBINE RESULTS AND WRITE CANDIDATE PROTEIN IDs
# ============================================================

python3 - "${OUTPUT}" <<'PY'
import csv
import os
import sys

output = sys.argv[1]
genomes = ["Para", "Pen", "Sced", "Acr", "Exo"]

fields = [
    "qseqid", "sseqid", "pident", "length",
    "qlen", "slen", "qstart", "qend",
    "sstart", "send", "evalue", "bitscore", "qcovhsp"
]

combined_file = os.path.join(output, "all_genomes_vs_NirK.tsv")
candidate_file = os.path.join(output, "NirK_candidate_protein_IDs.tsv")

candidates = set()
row_counts = {}

with open(combined_file, "w", encoding="utf-8", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["genome"] + fields + ["subject_span_percent"])

    for genome in genomes:
        path = os.path.join(output, f"{genome}_vs_NirK.tsv")
        row_count = 0

        with open(path, encoding="utf-8", newline="") as source:
            for row in csv.reader(source, delimiter="\t"):
                if not row:
                    continue

                if len(row) != len(fields):
                    raise SystemExit(
                        f"Unexpected BLAST column count in {path}."
                    )

                subject_length = int(row[5])
                subject_start = int(row[8])
                subject_end = int(row[9])

                subject_span = (
                    100.0 *
                    (abs(subject_end - subject_start) + 1) /
                    subject_length
                )

                writer.writerow(
                    [genome] + row + [f"{subject_span:.2f}"]
                )

                candidates.add((genome, row[0]))
                row_count += 1

        row_counts[genome] = row_count

with open(candidate_file, "w", encoding="utf-8", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["genome", "protein_id"])

    order = {genome: i for i, genome in enumerate(genomes)}

    for genome, protein_id in sorted(
        candidates,
        key=lambda item: (order[item[0]], item[1])
    ):
        writer.writerow([genome, protein_id])

print("\nRESULT SUMMARY")
for genome in genomes:
    protein_count = sum(g == genome for g, _ in candidates)
    print(
        f"{genome}: {row_counts[genome]} alignment rows; "
        f"{protein_count} candidate proteins"
    )

print(f"\nCombined alignments: {combined_file}")
print(f"Candidate IDs: {candidate_file}")
PY

echo
echo "All searches finished."
echo "Results: ${OUTPUT}"
