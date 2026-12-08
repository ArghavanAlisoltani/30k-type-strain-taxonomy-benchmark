#!/usr/bin/env bash
#SBATCH --job-name=ijsem_all_species
#SBATCH --partition=batch
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=ijsem_all_%j.out
#SBATCH --error=ijsem_all_%j.err
set -euo pipefail
umask 077
# Usage: sbatch --account=ACCOUNT retry_all_species.sbatch FAILED_WORKSPACE REPO MOMTAZ_LOGIN
[[ $# == 3 ]] || exit 2
RUN=$(realpath "$1"); REPO=$(realpath "$2"); USERNAME=$3; OWNER=$(id -un)
J=${SLURM_JOB_ID:?}
[[ "$USERNAME" != "$OWNER" ]]
id "$USERNAME" >/dev/null
for cmd in python3 git setfacl getfacl sha256sum flock; do command -v "$cmd" >/dev/null; done
exec 9>"$RUN/.all_species_retry.lock"
flock -n 9 || { echo 'Another retry is active'; exit 1; }
[[ $(head -n1 "$RUN/STATUS.txt") == FAILED_OR_INCOMPLETE* ]] || { echo 'Expected failed workspace'; exit 1; }
[[ -d "$RUN/selection/expanded" && ! -L "$RUN/selection/expanded" && ! -e "$RUN/selection/structural_audit" && ! -e "$RUN/provenance/benchmark_repo" ]]
L="$RUN/logs/retry_$J"; OUT="$RUN/selection/all_species_$J"; A="$RUN/selection/audit_$J"
mkdir "$L"
cp "$RUN/STATUS.txt" "$L/previous_status.txt"
trap 'rc=$?; if ((rc)); then printf "FAILED_OR_INCOMPLETE retry=%s exit=%s\n" "$J" "$rc" > "$RUN/STATUS.txt"; fi' EXIT
printf 'RETRY_RUNNING job=%s\n' "$J" > "$RUN/STATUS.txt"
P="$RUN/code/select_all_species_$J.py"
git -C "$REPO" rev-parse HEAD > "$L/repository_commit.txt"
cp "$REPO/non_type_analysis/01_selection/"{patch_all_species.py,audit_all_species.py,retry_all_species.sbatch} "$L/"
python3 "$L/patch_all_species.py" "$RUN/provenance/original_code/select.py" "$P" > "$L/patch.log"
diff -u "$RUN/provenance/original_code/select.py" "$P" > "$L/selector.diff" || test "$?" -eq 1
cmd=(python3 -u "$P" --type-ids "$RUN/inputs/gca_accessions_30495.txt" --taxonomy "$RUN/inputs/final_clean_taxonomy_30495_UPDATED.tsv" --metadata "$RUN/inputs/metadata" --out "$OUT" --species 2241 --isolates 5 --reserve 1 --seed 30495 --completeness 90 --contamination 5)
printf '%q ' "${cmd[@]}" > "$L/selection_command.sh"; printf '\n' >> "$L/selection_command.sh"
"${cmd[@]}" > "$L/selection.log" 2>&1
python3 "$L/audit_all_species.py" --workspace "$RUN" --selection "$OUT" --out "$A" | tee "$L/audit.log"
git clone --no-hardlinks -- "$REPO" "$RUN/provenance/benchmark_repo"
git -C "$RUN/provenance/benchmark_repo" rev-parse HEAD > "$RUN/provenance/benchmark_commit.txt"
# Promote only a structurally passing panel. Retain the previous failed output.
mv "$RUN/selection/expanded" "$RUN/selection/failed_60061"
ln -s "$(basename "$OUT")" "$RUN/selection/expanded"
ln -s "$(basename "$A")" "$RUN/selection/structural_audit"
cp "$RUN/README.md" "$RUN/provenance/README_before_retry.md"
cat >> "$RUN/README.md" <<'MD'

## All-species correction
The earlier selection was limited by genus quotas. The failed 60061 output is preserved under selection/failed_60061. Use selection/expanded (the audited exhaustive panel), and selection/structural_audit. FastAAI uses --genomes, not --proteins. See provenance/benchmark_repo/non_type_analysis for updated code. Keep singleton eligible genera for recovery; do not include one-class genera in ROC/PR unless a separately prespecified same-genus negative-reference panel is added.
MD
mkdir -p "$RUN/analysis"/{metadata_verification,genomes,manifests,logs,mash,fastani,fastaai,16s,statistics,audit}
(cd "$RUN" && find inputs selection code provenance -type f ! -path '*/.git/*' -print0 | LC_ALL=C sort -z | xargs -0 -r sha256sum) > "$RUN/SHA256SUMS.txt"
setfacl -m "u:$USERNAME:--x" /scratch/arghavan /scratch/arghavan/shared
setfacl -R -m "u:$USERNAME:rX" "$RUN"
setfacl -R -m "u:$USERNAME:rwX" "$RUN/analysis"
while IFS= read -r -d '' d; do setfacl -m "d:u:$USERNAME:rwx,d:u:$OWNER:rwx" "$d"; done < <(find "$RUN/analysis" -type d -print0)
getfacl -p /scratch/arghavan /scratch/arghavan/shared "$RUN" "$RUN/analysis" > "$L/access_acl.txt"
printf 'PROVISIONAL_HANDOVER_READY\nIndependent biological and taxonomic verification still required.\n' > "$RUN/STATUS.txt"
echo "Candidate manifest: $RUN/selection/expanded/candidate_manifest.tsv"
