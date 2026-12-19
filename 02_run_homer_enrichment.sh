#!/usr/bin/env bash
# HOMER de novo motif discovery and known-motif enrichment.
# Usage: bash 02_run_homer_enrichment.sh [working_directory]
# Activate homer_env before running. Input BEDs are created by script 01.
set -euo pipefail

cd "${1:-.}"
GENOME="${GENOME:-TAIR10_chr_all.fa}"
BACKGROUND="${BACKGROUND:-Background_genes.bed}"
THREADS="${THREADS:-6}"
MODULES="${MODULES:-M8 M9 M11 M13}"
read -r -a modules <<< "$MODULES"
command -v findMotifsGenome.pl >/dev/null || { echo "Activate homer_env first." >&2; exit 1; }
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || { echo "Invalid THREADS" >&2; exit 1; }
for file in "$GENOME" "$BACKGROUND"; do
    [[ -s "$file" ]] || { echo "Missing or empty input: $file" >&2; exit 1; }
done

for module in "${modules[@]}"; do
    target="${module}_gene.bed"
    output="${module}_HOMER_output"
    [[ -s "$target" ]] || { echo "Missing or empty input: $target" >&2; exit 1; }
    [[ ! -e "$output" ]] || { echo "Output already exists: $output. Use a fresh directory or move the old output." >&2; exit 1; }
    echo "Running HOMER enrichment: $module"

    # Original analysis settings: entire supplied promoter; all WGCNA genes
    # as candidate background; default HOMER motif lengths (8, 10, 12 bp).
    # HOMER removes background intervals overlapping the targets.
    findMotifsGenome.pl "$target" "$GENOME" "$output/" \
        -size given -bg "$BACKGROUND" -p "$THREADS" \
        2>&1 | tee "${module}_HOMER_enrichment.log"

    # Detect report-generation failures even if HOMER exits successfully.
    for report in knownResults.html knownResults.txt homerResults.html homerMotifs.all.motifs; do
        [[ -f "$output/$report" ]] || {
            echo "Missing HOMER output: $output/$report. Inspect the log." >&2
            exit 1
        }
    done
    echo "Finished: $module"
done
