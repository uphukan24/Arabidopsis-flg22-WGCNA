#!/usr/bin/env bash
# Optional downstream analysis: select the top 10 known motifs per TF family
# and module using the same q-value/percentage ordering as the dot plot.
# Uses full known motif matrix names, NEVER de novo numeric ranks.
# Usage: bash 04_extract_selected_TF_targets.sh [working_directory]
# Input: motif_dotplot.csv and HOMER_motif_gene_associations.csv (script 03).
set -euo pipefail

cd "${1:-.}"
DOTPLOT="${DOTPLOT:-motif_dotplot.csv}"
ASSOCIATIONS="${ASSOCIATIONS:-HOMER_motif_gene_associations.csv}"
MODULES="${MODULES:-M8 M9 M11 M13}"
python3 - "$DOTPLOT" "$ASSOCIATIONS" "$MODULES" <<'PY'
import csv
import re
import sys
from collections import defaultdict
from decimal import Decimal

dotplot, associations, modules = sys.argv[1:]
modules = set(modules.split())
groups = defaultdict(list)
with open(dotplot, newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle)
    required = {"Modules", "family", "Motif", "q_value_Benjamini", "percentage_of_targets"}
    if not required.issubset(reader.fieldnames or []):
        raise SystemExit(f"Missing dot plot columns: {required - set(reader.fieldnames or [])}")
    for row in reader:
        if row["Modules"] in modules:
            groups[(row["Modules"], row["family"])].append(row)

selected = {}
for rows in groups.values():
    rows.sort(key=lambda r: (Decimal(r["q_value_Benjamini"]),
                             -Decimal(r["percentage_of_targets"].strip().rstrip("%"))))
    for rank, r in enumerate(rows[:10], 1):
        key = (r["Modules"], r["Motif"].strip())
        if key in selected:
            raise SystemExit(f"Ambiguous duplicate module/motif label: {key}")
        selected[key] = {**r, "Rank_within_family": rank}

hits = defaultdict(list)
with open(associations, newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle)
    required = {"Module", "Motif_type", "Motif_Name", "Target_gene_ID", "Motif_occurrences"}
    if not required.issubset(reader.fieldnames or []):
        raise SystemExit(f"Missing association columns: {required - set(reader.fieldnames or [])}")
    for row in reader:
        if row["Motif_type"] != "Known":
            continue
        # E.g. WRKY6(WRKY)/colamp-WRKY6-DAP-Seq(GSE60143)/Homer -> WRKY6
        tf = re.split(r"[(/]", row["Motif_Name"], maxsplit=1)[0].strip()
        hits[(row["Module"], tf)].append(row)

matched = 0
with open("selected_known_TF_targets.csv", "w", newline="") as out, \
     open("selected_known_TF_match_summary.csv", "w", newline="") as summary:
    w = csv.writer(out)
    w.writerow(["Module", "TF_family", "TF", "Rank_within_family", "q_value_Benjamini",
                "percentage_of_targets", "Known_motif_full_name", "Target_gene_ID", "Motif_occurrences"])
    sw = csv.writer(summary)
    sw.writerow(["Module", "TF", "Rank_within_family", "Unique_target_genes",
                 "Number_of_distinct_matrices", "Status"])
    for key, r in sorted(selected.items()):
        module, tf = key
        rows = hits[key]
        for hit in rows:
            w.writerow([module, r["family"], tf, r["Rank_within_family"],
                        r["q_value_Benjamini"], r["percentage_of_targets"], hit["Motif_Name"],
                        hit["Target_gene_ID"], hit["Motif_occurrences"]])
            matched += 1
        n_genes = len({hit["Target_gene_ID"] for hit in rows})
        n_matrices = len({hit["Motif_Name"] for hit in rows})
        status = ("No matching scanned motif hits; check exact matrix" if not rows else
                  "Multiple matrices; review identity before TF-level interpretation" if n_matrices > 1 else
                  "Matched")
        sw.writerow([module, tf, r["Rank_within_family"], n_genes, n_matrices, status])
        if not rows:
            print(f"WARNING: no matching known-motif hits for {module}: {tf}", file=sys.stderr)

print(f"Selected {len(selected)} module/TF combinations; wrote {matched} motif-gene associations.")
PY
