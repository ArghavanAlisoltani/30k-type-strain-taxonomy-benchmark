#!/usr/bin/env bash
# Usage: bash run.sh ABS_GROUP_STAGE ABS_NEW_OUTPUT THREADS
set -euo pipefail
[[ $# == 3 ]] || exit 2
G=$(realpath "$1"); O=$2; T=$3
[[ -s "$G/genomes.list" && "$T" =~ ^[1-9][0-9]*$ ]] || exit 2
mkdir "$O"
O=$(realpath "$O")
exec > >(tee "$O/run.log") 2>&1
set -x
mash --version
mash sketch -p "$T" -k 21 -s 1000 -o "$O/genomes" -l "$G/genomes.list"
mash triangle -p "$T" -E "$O/genomes.msh" > "$O/mash_pairs.tsv"
# -E already emits edge rows. No triangle conversion. Keep distance=1 as numeric.
touch "$O/COMPLETED"
