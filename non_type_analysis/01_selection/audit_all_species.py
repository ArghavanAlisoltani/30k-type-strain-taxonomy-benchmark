#!/usr/bin/env python3
"""Audit exhaustive 2,241 x 5 candidate selection, not biological independence."""
import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        fields = r.fieldnames
        rows = list(r)
    if not fields or len(set(fields)) != len(fields) or any(None in x or any(v is None for v in x.values()) for x in rows):
        raise ValueError(f"Malformed TSV: {path}")
    return fields, rows

def check(ok, msg):
    if not ok:
        raise ValueError(msg)

def norm(v):
    return " ".join(v.split()).casefold()

def readids(path):
    ids = path.read_text().split()
    check(len(ids) == len(set(ids)) and all(re.fullmatch(r"GCA_\d+\.\d+", x) for x in ids), f"Invalid/duplicate IDs: {path}")
    return set(ids)

def write(path, fields, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workspace", required=True, type=Path)
    p.add_argument("--selection", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args()
    w, s = a.workspace, a.selection
    old = json.loads((w/"provenance/summary.json").read_text())
    new = json.loads((s/"summary.json").read_text())
    check(old["filter_counts"] == new["filter_counts"], "Metadata filter totals changed")
    check(new["original_ids"] == 30495 and new["exact_current_original_ids"] == old["exact_current_original_ids"] == 30456, "Original mapping counts changed")
    check(new["eligible_species_with_enough_isolates"] == new["species_selected"] == 2241 and new["primary_candidates"] == 11205, "Unexpected selection counts")
    check(all(new["parameters"][k] == old["parameters"][k] for k in ("isolates","reserve","seed","completeness","contamination")), "Selection parameters changed")
    def inventory(path):
        _, rows = read(path)
        d = {r["species_taxid"]: r for r in rows}
        check(len(rows)==len(d)==21816 and len({norm(r["species"]) for r in rows})==21816, "Duplicate or missing inventory species")
        check(all(r["species_taxid"].isdigit() and r["eligible"] in {"0","1"} and (r["eligible"]=="1")== (int(r["independent_candidates_up_to_target"])>=5) and 0<=int(r["independent_candidates_up_to_target"])<=6 for r in rows), "Invalid eligibility")
        return d
    orig = inventory(w/"provenance/species_inventory.tsv")
    expanded = inventory(s/"species_inventory.tsv")
    check(orig == expanded, "Species inventory changed between original and expanded runs")
    eligible = {t:r for t,r in expanded.items() if r["eligible"]=="1"}
    check(len(eligible)==2241, "Wrong eligible universe")
    check(Counter(r["domain"] for r in eligible.values())=={"Bacteria":2226,"Archaea":15}, "Domain counts changed")
    check(len({(r["domain"],r["phylum"]) for r in eligible.values()})==22, "Phylum counts changed")
    original = readids(w/"inputs/gca_accessions_30495.txt")
    primary = readids(s/"candidate_gca_ids.txt")
    reserve = readids(s/"reserve_gca_ids.txt")
    check(len(original)==30495 and len(primary)==11205 and len(reserve)<=2019 and len(reserve)==new["reserve_candidates"], "Wrong ID counts")
    roots = [x.split(".")[0] for group in (original,primary,reserve) for x in group]
    check(len(set(roots))==len(roots), "Repeated accession root across type/primary/reserve")
    tf, taxonomy = read(w/"inputs/final_clean_taxonomy_30495_UPDATED.tsv")
    check(len(taxonomy)==30495 and {r["accession"] for r in taxonomy}==original, "Frozen taxonomy mismatch")
    _, manifest = read(s/"candidate_manifest.tsv")
    check(len(manifest)==len(primary)+len(reserve) and len({r["gca"] for r in manifest})==len(manifest), "Manifest duplicates/count mismatch")
    check({r["gca"] for r in manifest if r["role"]=="primary_candidate"}==primary and {r["gca"] for r in manifest if r["role"]=="reserve_candidate"}==reserve, "Manifest/ID role mismatch")
    check(all(r["role"] in {"primary_candidate","reserve_candidate"} and r["review_status"]=="pending" for r in manifest), "Unexpected role/review status")
    bs = set()
    tokens = defaultdict(set)
    counts = Counter()
    reserves = Counter()
    candidate_tax = []
    for r in manifest:
        t=r["species_taxid"]
        check(t in eligible, "Candidate outside eligible universe")
        e=eligible[t]
        check(all(r[k]==e[k] for k in ("domain","phylum","genus")) and r["frozen_species"]==e["species"], "Frozen taxonomic mapping mismatch")
        b=norm(r["biosample"])
        check(bool(re.fullmatch(r"sam[a-z]+[0-9]+", b)) and b not in bs, "Invalid or repeated BioSample")
        bs.add(b)
        tok={norm(x) for x in r["strain_tokens"].split(";") if x.strip()}
        check(bool(tok) and not tokens[t]&tok, "Repeated or missing strain tokens within species")
        tokens[t].update(tok)
        check(90<=float(r["checkm2_completeness"])<=100 and 0<=float(r["checkm2_contamination"])<=5, "Quality threshold failure")
        if r["role"]=="primary_candidate":
            counts[t]+=1
            candidate_tax.append(dict(accession=r["gca"],domain=e["domain"],phylum=e["phylum"],genus=e["genus"],species=e["species"]))
        else:
            reserves[t]+=1
    check(counts==Counter({t:5 for t in eligible}), "Five primary isolates per exact eligible TaxID not met")
    check(all(n==1 and int(eligible[t]["independent_candidates_up_to_target"])==6 for t,n in reserves.items()), "Invalid reserve distribution")
    species = {r["species"] for r in eligible.values()}
    genera = {(r["domain"],r["genus"]) for r in eligible.values()}
    _, anchors = read(s/"type_anchor_manifest.tsv")
    check(len({r["gca"] for r in anchors})==len(anchors) and {r["gca"] for r in anchors}<=original, "Invalid type anchor accessions")
    check({r["species"] for r in anchors if r["current_species_taxid"]}==species, "Missing current exact type anchor for a selected species")
    single_genera = Counter((r["domain"],r["genus"]) for r in eligible.values())
    report = dict(status="STRUCTURAL_PASS_ONLY", species=len(counts), primary=len(primary), reserve=len(reserve), missing_expected_reserves=2019-len(reserve), species_by_domain=dict(Counter(r["domain"] for r in eligible.values())), phyla=22, eligible_genera=len(genera), genera_with_one_eligible_species=sum(n==1 for n in single_genera.values()), name_mapping=dict(Counter(r["ncbi_name_mapping"] for r in manifest)), gtdb_relation=dict(Counter(r["gtdb_relation_to_type"] for r in manifest)), non_plain_ftp_paths=sum(not r["ftp_path"].startswith("https://ftp.ncbi.nlm.nih.gov/") and not r["ftp_path"].startswith("ftp://ftp.ncbi.nlm.nih.gov/") for r in manifest), note="Biological independence, type status, anchor selection and taxonomy require independent review. Greedy candidate counts are not a census of all possible isolates.")
    a.out.mkdir(parents=True,exist_ok=False)
    write(a.out/"provisional_candidate_taxonomy.tsv",["accession","domain","phylum","genus","species"],candidate_tax)
    write(a.out/"same_species_type_candidates.tsv",tf,[r for r in taxonomy if r["species"] in species])
    write(a.out/"same_genus_type_candidates.tsv",tf,[r for r in taxonomy if (r["domain"],r["genus"]) in genera])
    write(a.out/"species_counts.tsv",["species","species_taxid","primary_count","reserve_count"],[dict(species=eligible[t]["species"],species_taxid=t,primary_count=n,reserve_count=reserves[t]) for t,n in sorted(counts.items())])
    write(a.out/"phylum_species_counts.tsv",["domain","phylum","species_count"],[dict(domain=d,phylum=p,species_count=n) for (d,p),n in sorted(Counter((r["domain"],r["phylum"]) for r in eligible.values()).items())])
    (a.out/"report.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))

if __name__=="__main__":
    main()
