#!/usr/bin/env bash
#SBATCH --job-name=non_type_select
#SBATCH --partition=batch
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=24:00:00
set -euo pipefail
umask 077
# Arguments: frozen selector, type ID file, frozen taxonomy, metadata snapshot, new output directory, species count
[[ $# == 6 ]] || { echo 'Usage: sbatch --account=ACCOUNT run_selection.sbatch SELECTOR TYPES TAXONOMY META OUT SPECIES' >&2; exit 2; }
SELECTOR=$(realpath "$1"); TYPES=$(realpath "$2"); TAX=$(realpath "$3"); META=$(realpath "$4"); OUT=$5; N=$6
[[ -s "$SELECTOR" && -s "$TYPES" && -s "$TAX" && -d "$META" && ! -e "$OUT" && "$N" =~ ^[1-9][0-9]*$ ]]
PROV="$OUT.provenance"
mkdir "$PROV"
cp "$SELECTOR" "$PROV/select.py"
sha256sum "$PROV/select.py" "$TYPES" "$TAX" > "$PROV/input_sha256.txt"
python3 --version > "$PROV/python_version.txt"
cmd=(python3 -u "$PROV/select.py" --type-ids "$TYPES" --taxonomy "$TAX" --metadata "$META" --out "$OUT" --species "$N" --isolates 5 --reserve 1 --seed 30495 --completeness 90 --contamination 5)
printf '%q ' "${cmd[@]}" > "$PROV/command.sh"; printf '\n' >> "$PROV/command.sh"
"${cmd[@]}" > "$PROV/selection.log" 2>&1
[[ -s "$OUT/summary.json" ]]
touch "$PROV/COMPLETED"
# A successful selector is not a biological validation or structural PASS.
