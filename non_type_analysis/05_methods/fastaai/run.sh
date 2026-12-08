#!/usr/bin/env bash
# Usage: bash run.sh ABS_GROUP_STAGE ABS_NEW_OUTPUT THREADS nucleotide|protein
set -euo pipefail
[[ $# == 4 ]] || exit 2
G=$(realpath "$1"); O=$2; T=$3; MODE=$4
[[ "$T" =~ ^[1-9][0-9]*$ ]] || exit 2
case "$MODE" in
 nucleotide) INPUT=(-g "$G/genomes"); [[ -s "$G/genomes.list" ]] ;;
 protein) INPUT=(--proteins "$G/proteins"); [[ -s "$G/proteins.list" ]] ;;
 *) exit 2 ;;
esac
# -g/--genomes is nucleotide input; --proteins is amino-acid input.
# Confirm the installed v0.1.17 help and the historical annotation workflow before production.
mkdir "$O"
O=$(realpath "$O")
exec > >(tee "$O/run.log") 2>&1
set -x
python -m pip show FastAAI
fastaai build_db -h > "$O/build_help.txt" 2>&1
fastaai db_query -h > "$O/query_help.txt" 2>&1
if [[ "$MODE" == protein ]]; then grep -q -- --proteins "$O/build_help.txt"; fi
# Nucleotide mode uses the documented path-list option, avoiding directory scanning ambiguity.
if [[ "$MODE" == nucleotide ]]; then INPUT=(--genomes "$G/genomes.list"); fi
fastaai build_db "${INPUT[@]}" -d genomes.db -o "$O" --threads "$T" --verbose
[[ -s "$O/database/genomes.db" ]]
fastaai db_query --query "$O/database/genomes.db" --target "$O/database/genomes.db" --output "$O" --output_style tsv --threads "$T" --verbose
# Preserve native output including raw mean tetramer Jaccard, shared SCPs and transformed AAI.
touch "$O/COMPLETED"
