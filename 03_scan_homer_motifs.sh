#!/usr/bin/env bash
# Scan full promoters for occurrences of known and de novo motif matrices.
# Usage: bash 03_scan_homer_motifs.sh [working_directory]
# Outputs separate TSV files and a combined CSV of unique motif-gene pairs.
set -euo pipefail

cd "${1:-.}"
GENOME="${GENOME:-TAIR10_chr_all.fa}"
THREADS="${THREADS:-6}"
MODULES="${MODULES:-M8 M9 M11 M13}"
read -r -a modules <<< "$MODULES"
command -v findMotifsGenome.pl >/dev/null || { echo "Activate homer_env first." >&2; exit 1; }
command -v python3 >/dev/null || { echo "Missing python3." >&2; exit 1; }
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || { echo "Invalid THREADS" >&2; exit 1; }
[[ -s "$GENOME" ]] || { echo "Missing genome: $GENOME" >&2; exit 1; }

# A header-only TSV is intentional when no motifs were reported.
empty_targets() {
    printf 'PositionID\tOffset\tSequence\tMotif Name\tStrand\tMotifScore\n' > "$1"
}

for module in "${modules[@]}"; do
    target="${module}_gene.bed"
    output="${module}_HOMER_output"
    known="${module}_known_all.motifs"
    denovo="$output/homerMotifs.all.motifs"
    [[ -s "$target" ]] || { echo "Missing target: $target" >&2; exit 1; }
    [[ -f "$output/knownResults.html" && -f "$denovo" ]] || {
        echo "Enrichment output missing for $module" >&2; exit 1;
    }

    # Use the actual known motif matrices, not the independent de novo ranks.
    # Individual known motif files are named knownN.motif.
    known_files=()
    known_count=0
    shopt -s nullglob
    for f in "$output"/knownResults/known*.motif; do
        base="${f##*/}"
        if [[ "$base" =~ ^known[0-9]+\.motif$ && -s "$f" ]]; then
            known_files+=("$f")
            known_count=$((known_count + 1))
        fi
    done
    shopt -u nullglob

    if [[ "$known_count" -gt 0 ]]; then
        cat "${known_files[@]}" > "$known"
        findMotifsGenome.pl "$target" "$GENOME" "${module}_known_scan/" \
            -size given -p "$THREADS" -find "$known" \
            > "${module}_known_targets.txt" 2> "${module}_known_scan.log"
        [[ -s "${module}_known_targets.txt" ]] || { echo "Empty known scan output: $module" >&2; exit 1; }
    else
        # Distinguish no reported known motifs from missing matrix files.
        if grep -Eq 'knownResults/+known[0-9]+\.motif' "$output/knownResults.html"; then
            echo "Known report references matrices but files are missing: $module" >&2
            exit 1
        fi
        : > "$known"
        empty_targets "${module}_known_targets.txt"
        echo "No known motif matrices reported: $module"
    fi

    if [[ -s "$denovo" ]]; then
        findMotifsGenome.pl "$target" "$GENOME" "${module}_denovo_scan/" \
            -size given -p "$THREADS" -find "$denovo" \
            > "${module}_denovo_targets.txt" 2> "${module}_denovo_scan.log"
        [[ -s "${module}_denovo_targets.txt" ]] || { echo "Empty de novo scan output: $module" >&2; exit 1; }
    else
        empty_targets "${module}_denovo_targets.txt"
        echo "No de novo motifs reported: $module"
    fi
done

# Keep motif type and full matrix name; collapse repeated motif occurrences
# in the same gene, but do not merge different motifs or unrelated rank IDs.
python3 - "$MODULES" <<'PY'
import csv
import sys
from collections import Counter
modules = sys.argv[1].split()
with open("HOMER_motif_gene_associations.csv", "w", newline="") as output:
    writer = csv.writer(output)
    writer.writerow(["Module", "Motif_type", "Motif_Name", "Target_gene_ID", "Motif_occurrences"])
    for module in modules:
        for motif_type, prefix in (("Known", "known"), ("De_novo", "denovo")):
            filename = f"{module}_{prefix}_targets.txt"
            with open(filename, newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                if not {"PositionID", "Motif Name"}.issubset(reader.fieldnames or []):
                    raise SystemExit(f"Unexpected HOMER scan header in {filename}: {reader.fieldnames}")
                counts = Counter((r["Motif Name"], r["PositionID"]) for r in reader
                                 if r.get("Motif Name") and r.get("PositionID"))
            for (motif, gene), count in sorted(counts.items()):
                writer.writerow([module, motif_type, motif, gene, count])
            print(f"{module} {motif_type}: {len(counts)} unique motif-gene pairs")
PY

echo "Finished. Output: HOMER_motif_gene_associations.csv"
