#!/usr/bin/env bash
# Usage: bash run.sh ABS_GROUP_STAGE ABS_NEW_OUTPUT THREADS ABS_ORIGINAL_REPO
set -euo pipefail
[[ $# == 4 ]] || exit 2
G=$(realpath "$1"); O=$2; T=$3; R=$(realpath "$4")
[[ -s "$G/genomes.list" && "$T" =~ ^[1-9][0-9]*$ ]] || exit 2
mkdir "$O"
O=$(realpath "$O")
exec > >(tee "$O/run.log") 2>&1
set -x
command -v fastANI
fastANI --version
# The original runner enumerates genome files; GNU find -type f does not follow symlinks.
# Use the verified staged list directly to preserve exact membership and both directions.
fastANI --ql "$G/genomes.list" --rl "$G/genomes.list" -t "$T" --fragLen 3000 --minFraction 0.2 -o "$O/fastani_raw.tsv"
[[ -f "$O/fastani_raw.tsv" ]] || { echo "No output file; inspect log"; exit 1; }
# Preserve original five columns, self hits and both directions for reconciliation.
# Compare the chosen directional aggregation against the historical runner at $R/scripts/fastani/fastani_run.
touch "$O/COMPLETED"
