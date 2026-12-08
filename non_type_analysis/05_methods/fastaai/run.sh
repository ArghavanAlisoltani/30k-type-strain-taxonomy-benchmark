#!/usr/bin/env bash
# Usage: bash run.sh ABS_GROUP_STAGE ABS_NEW_OUTPUT THREADS
# Optional legacy fourth argument "nucleotide" is accepted; protein mode is not.
set -euo pipefail
[[ $# == 3 || ( $# == 4 && "$4" == nucleotide ) ]] || exit 2
G=$(realpath "$1"); O=$2; T=$3
[[ -s "$G/genomes.list" && "$T" =~ ^[1-9][0-9]*$ ]] || exit 2
mkdir "$O"
O=$(realpath "$O")
exec > >(tee "$O/run.log") 2>&1
set -x
python -m pip show FastAAI
fastaai build_db -h > "$O/build_help.txt" 2>&1
fastaai db_query -h > "$O/query_help.txt" 2>&1
# Historical --genomes option confirmed by study team on 2026-12-08.
# Use the documented nucleotide genome path-list input for exact panel membership.
fastaai build_db --genomes "$G/genomes.list" -d genomes.db -o "$O" --threads "$T" --verbose
[[ -s "$O/database/genomes.db" ]]
fastaai db_query --query "$O/database/genomes.db" --target "$O/database/genomes.db" --output "$O" --output_style tsv --threads "$T" --verbose
# Preserve native output including raw mean tetramer Jaccard, shared SCPs and transformed AAI.
touch "$O/COMPLETED"
