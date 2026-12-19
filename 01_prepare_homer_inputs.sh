#!/usr/bin/env bash
# Construct strand-aware 2,500-bp upstream promoters and module BED files.
# Run after: conda activate homer_env
# Usage: bash 01_prepare_homer_inputs.sh [working_directory]
# Required input files in the working directory:
#   TAIR10_chr_all.fa, TAIR10.bed, RPKM_ef_0.3cv_avg_wgcna_1.csv
# Gene_ID and modules are columns in the WGCNA CSV.
set -euo pipefail

cd "${1:-.}"
GENOME="${GENOME:-TAIR10_chr_all.fa}"
ANNOTATION="${ANNOTATION:-TAIR10.bed}"
WGCNA_CSV="${WGCNA_CSV:-RPKM_ef_0.3cv_avg_wgcna_1.csv}"
PROMOTER_BP=2500
MODULES="${MODULES:-M8 M9 M11 M13}"

for file in "$GENOME" "$ANNOTATION" "$WGCNA_CSV"; do
    [[ -s "$file" ]] || { echo "Missing or empty input: $file" >&2; exit 1; }
done
for tool in samtools bedtools python3; do
    command -v "$tool" >/dev/null || { echo "Missing tool: $tool" >&2; exit 1; }
done
[[ "$PROMOTER_BP" =~ ^[1-9][0-9]*$ ]] || { echo "Invalid PROMOTER_BP" >&2; exit 1; }

# Use assembled chromosome lengths, not estimates of total biological length.
samtools faidx "$GENOME"
cut -f1,2 "$GENOME.fai" > ara_chr_len_TAIR10.txt

# Retain BED6 columns; gene ID is column 4 and strand is column 6.
# Coordinates are 0-based, half-open BED coordinates.
# -s is essential: upstream on the negative strand is at higher coordinates.
cut -f1-6 "$ANNOTATION" | bedtools flank -i stdin \
    -g ara_chr_len_TAIR10.txt -l "$PROMOTER_BP" -r 0 -s \
    > promoters_2500bp.bed

# Use one promoter per gene (first annotated entry in input order, as in
# the original R distinct(V4, .keep_all = TRUE) workflow).
# Use every WGCNA gene with an available promoter as the supplied background.
python3 - "$WGCNA_CSV" "$MODULES" <<'PY'
import csv
import sys
from pathlib import Path

wgcna_csv, modules = sys.argv[1], sys.argv[2].split()
with open(wgcna_csv, newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle)
    if not {"Gene_ID", "modules"}.issubset(reader.fieldnames or []):
        raise SystemExit("WGCNA CSV must contain Gene_ID and modules columns.")
    records = [(r["Gene_ID"].strip(), r["modules"].strip()) for r in reader
               if r.get("Gene_ID", "").strip()]
all_genes = {g for g, _ in records}
selected = {m: {g for g, module in records if module == m} for m in modules}
if any(not genes for genes in selected.values()):
    raise SystemExit("At least one requested module has no genes in the WGCNA CSV.")
sizes = {}
with open("ara_chr_len_TAIR10.txt") as handle:
    for line in handle:
        chrom, length = line.split()
        sizes[chrom] = int(length)
promoters = {}
with open("promoters_2500bp.bed") as handle:
    for n, line in enumerate(handle, 1):
        row = line.rstrip("\r\n").split("\t")
        if len(row) != 6:
            raise SystemExit(f"Invalid BED6 row: {n}")
        chrom, start, end, gene, score, strand = row
        if chrom not in sizes or not (0 <= int(start) < int(end) <= sizes[chrom]) or strand not in ("+", "-"):
            raise SystemExit(f"Invalid promoter coordinates at BED row {n}: {row}")
        promoters.setdefault(gene, row)

def write_bed(filename, genes):
    matched = [row for gene, row in promoters.items() if gene in genes]
    if not matched:
        raise SystemExit(f"No matched promoters for {filename}")
    with open(filename, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerows(matched)
    missing = genes - promoters.keys()
    print(f"{filename}: {len(matched)} matched / {len(genes)} requested genes")
    if missing:
        missing_file = Path(filename).with_suffix(".missing_genes.txt")
        missing_file.write_text("\n".join(sorted(missing)) + "\n")
        print(f"  {len(missing)} missing promoters listed in {missing_file}", file=sys.stderr)

write_bed("Background_genes.bed", all_genes)
for module, genes in selected.items():
    write_bed(f"{module}_gene.bed", genes)
PY
