#!/usr/bin/env bash
# Collect exact code and diagnostics from a completed handover without modifying it.
# Usage: bash capture_source.sh ABS_RUN_DIR ABS_NEW_EXPORT_DIR
set -euo pipefail
umask 077
[[ $# == 2 ]] || exit 2
R=$(realpath "$1"); O=$2
[[ -d "$R/provenance/original_code" && -d "$R/code" ]]
mkdir "$O"
cp -r "$R/provenance/original_code" "$O/selector"
cp -r "$R/code" "$O/handover"
cp "$R/README.md" "$O/MOMTAZ_GUIDE.md"
mkdir "$O/diagnostics"
for f in "$R/provenance/summary.json" "$R/selection/expanded/summary.json"; do
  [[ -s "$f" ]] || { echo "Missing $f" >&2; exit 1; }
done
cp "$R/provenance/summary.json" "$O/diagnostics/original_summary.json"
cp "$R/selection/expanded/summary.json" "$O/diagnostics/expanded_summary.json"
cp "$R/logs/selection_command.sh" "$O/diagnostics/"
for f in "$R/provenance/species_inventory.tsv" "$R/selection/expanded/species_inventory.tsv" "$R/selection/expanded/candidate_manifest.tsv" "$R/selection/expanded/anchor_mapping_audit.tsv"; do
  if [[ -s "$f" ]]; then
    label=$(basename "$(dirname "$f")")_$(basename "$f")
    head -n 1 "$f" > "$O/diagnostics/$label.header"
    wc -l < "$f" > "$O/diagnostics/$label.rows"
  fi
done
if [[ -f "$O/selector/select.py.bak" ]]; then
  diff -u "$O/selector/select.py.bak" "$O/selector/select.py" > "$O/diagnostics/selector.diff" || test "$?" -eq 1
fi
(cd "$O" && find . -type f ! -name SHA256SUMS.txt -print0 | LC_ALL=C sort -z | xargs -0 -r sha256sum) > "$O/SHA256SUMS.txt"
echo "Review for private information and credentials before sharing or committing: $O"
