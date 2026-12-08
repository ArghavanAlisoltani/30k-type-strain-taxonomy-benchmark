#!/usr/bin/env bash
# Usage: bash run.sh ABS_GROUP_STAGE ABS_NEW_OUTPUT bac|arc ABS_RNAMMER ABS_REPO manuscript|allpairs
set -euo pipefail
[[ $# == 6 ]] || exit 2
G=$(realpath "$1"); O=$2; MODEL=$3; RNAMMER=$4; R=$(realpath "$5"); MODE=$6
[[ "$MODEL" == bac || "$MODEL" == arc ]] || exit 2
[[ "$MODE" == manuscript || "$MODE" == allpairs ]] || exit 2
[[ -s "$G/genomes.list" && -f "$RNAMMER" ]] || exit 2
mkdir "$O"
O=$(realpath "$O")
exec > >(tee "$O/run.log") 2>&1
set -x
vsearch --version
# Original RNAmmer loop glob includes staged symlinks.
bash "$R/scripts/16s_rRNA/run_rnammer.sh" "$MODEL" "$G/genomes" "$O/rnammer" "$RNAMMER"
python3 "$R/scripts/16s_rRNA/process_rnammer.py" --genomes "$G/genomes" --gff-dir "$O/rnammer" --out "$O/extracted" --min-length 1450 --max-length 1700
N=$(grep -c '^>' "$O/extracted/representative_16s.fna" || true)
if (( N >= 2 )); then
 bash "$R/scripts/16s_rRNA/run_vsearch.sh" "$MODE" "$O/extracted/representative_16s.fna" "$O/vsearch.tsv"
else
 : > "$O/vsearch.tsv"
fi
# Zero/one representative is a biological recovery result only after RNAmmer succeeds.
touch "$O/COMPLETED"
