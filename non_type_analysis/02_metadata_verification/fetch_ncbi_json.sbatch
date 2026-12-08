#!/usr/bin/env bash
#SBATCH --job-name=non_type_ncbi
#SBATCH --partition=batch
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=08:00:00
set -euo pipefail
umask 077
[[ $# == 2 ]] || { echo 'Usage: sbatch --account=ACCOUNT fetch_ncbi_json.sbatch IDS NEW_OUTPUT' >&2; exit 2; }
IDS=$(realpath "$1"); O=$2
command -v datasets
mkdir "$O"
mkdir "$O/batches"
python3 - "$IDS" "$O/requested_ids.txt" <<'PY'
import pathlib,re,sys
a=pathlib.Path(sys.argv[1]).read_text().split()
if not a or len(a)!=len(set(a)) or any(not re.fullmatch(r'GCA_\d+\.\d+',x) for x in a):
    raise SystemExit("Invalid or duplicate accession versions")
pathlib.Path(sys.argv[2]).write_text("\n".join(sorted(a))+"\n")
PY
datasets version > "$O/version.txt" 2>&1
split -l 200 -d -a 5 "$O/requested_ids.txt" "$O/batches/ids_"
for list in "$O"/batches/ids_*; do
  name=$(basename "$list")
  for attempt in 1 2 3; do
    if datasets summary genome accession --inputfile "$list" --as-json-lines > "$O/batches/$name.jsonl.tmp" 2>> "$O/batches/$name.err" && [[ -s "$O/batches/$name.jsonl.tmp" ]]; then
      mv "$O/batches/$name.jsonl.tmp" "$O/batches/$name.jsonl"
      break
    fi
    sleep $((attempt * 5))
  done
  [[ -s "$O/batches/$name.jsonl" ]] || { echo "Failed batch $name" >&2; exit 1; }
done
cat "$O"/batches/*.jsonl > "$O/ncbi_assembly_reports.jsonl"
python3 - "$O" <<'PY'
import collections,json,pathlib,sys
p=pathlib.Path(sys.argv[1]); requested=set((p/'requested_ids.txt').read_text().splitlines()); seen=collections.Counter(); errors=[]
with (p/'ncbi_assembly_reports.jsonl').open() as f:
    for i,line in enumerate(f,1):
        try:
            r=json.loads(line)
            for row in r.get('reports',[r]):
                a=row.get('accession')
                if not a: errors.append(f'line {i}: no accession')
                else: seen[a]+=1
        except (ValueError,AttributeError,TypeError) as e: errors.append(f'line {i}: {e}')
missing=sorted(requested-set(seen)); unexpected=sorted(set(seen)-requested); duplicates=sorted(k for k,v in seen.items() if v>1)
report=dict(requested=len(requested),observed_unique=len(seen),missing=missing,unexpected=unexpected,duplicates=duplicates,parse_errors=errors,status='COVERAGE_PASS_ONLY' if not(missing or unexpected or duplicates or errors) else 'COVERAGE_FAIL')
(p/'coverage.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
if report['status']!='COVERAGE_PASS_ONLY': sys.exit(1)
PY
(cd "$O" && sha256sum requested_ids.txt ncbi_assembly_reports.jsonl coverage.json > SHA256SUMS.txt)
