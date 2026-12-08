#!/usr/bin/env python3
"""Freeze a manually approved external panel; fail on structural contradictions."""
import argparse
import csv
import json
import math
import re
from collections import Counter
from pathlib import Path

ACC = re.compile(r"GCA_[0-9]+\.[0-9]+$")
def norm(s):
    return " ".join(s.split()).casefold()

def read(path, required):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames or not set(required)<=set(reader.fieldnames):
            raise ValueError(f"{path}: missing columns {required}")
        records = list(reader)
    if any(None in r or any(v is None for v in r.values()) for r in records):
        raise ValueError(f"{path}: malformed row")
    return records

def ids(path):
    a = Path(path).read_text().split()
    if any(not ACC.fullmatch(x) for x in a) or len(set(a))!=len(a):
        raise ValueError(f"{path}: invalid or duplicate GCA IDs")
    return set(a)

def unique(rows, key):
    d = {}
    for r in rows:
        x = r[key].strip()
        if not x or x in d:
            raise ValueError(f"blank or duplicate {key}: {x}")
        d[x] = r
    return d

def tsv(path, fields, rows):
    with path.open("x", newline="", encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for a in ("types","taxonomy","primary","reserve","manifest","manifest-accession-column",
              "manifest-species-column","inventory-report","reviewed-non-type","reviewed-anchors","out"):
        p.add_argument("--"+a,required=True)
    p.add_argument("--species",type=int,default=2241)
    p.add_argument("--isolates",type=int,default=5)
    a=p.parse_args()
    t,pr,rv=ids(a.types),ids(a.primary),ids(a.reserve)
    root=lambda x:x.split(".")[0]
    if len(t)!=30495 or len(pr)!=a.species*a.isolates or a.species<1 or a.isolates<1:
        raise ValueError("Unexpected frozen input counts")
    if len({root(x) for x in t|pr|rv})!=len(t)+len(pr)+len(rv):
        raise ValueError("Type/primary/reserve overlap or repeated accession root")
    audit=json.loads(Path(a.inventory_report).read_text())
    if audit.get("status")!="INVENTORY_MATCH_ONLY" or audit.get("selected_species")!=a.species or audit.get("selected_records")!=len(pr):
        raise ValueError("Inventory audit did not pass")
    tax=unique(read(a.taxonomy,["accession","domain","phylum","genus","species"]),"accession")
    if set(tax)!=t:
        raise ValueError("Frozen taxonomy and type IDs disagree")
    manifest={}
    for r in read(a.manifest,[a.manifest_accession_column,a.manifest_species_column]):
        acc=r[a.manifest_accession_column].strip()
        if acc not in pr|rv:
            continue
        if acc in manifest:
            raise ValueError(f"duplicate manifest ID {acc}")
        manifest[acc]=norm(r[a.manifest_species_column])
    if set(manifest)!=pr|rv or not all(manifest.values()):
        raise ValueError("Missing primary or reserve species mappings")
    expected=Counter(manifest[x] for x in pr)
    if len(expected)!=a.species or set(expected.values())!={a.isolates} or set(expected)!=set(audit.get("eligible_species",[])):
        raise ValueError("Primary species distribution mismatch")
    required=["accession","biosample","lineage_id","reviewer","evidence","decision","type_status"]
    nt=unique(read(a.reviewed_non_type,required+["completeness","contamination","quality_source"]),"accession")
    anchors=unique(read(a.reviewed_anchors,required),"accession")
    if not set(nt)<=pr|rv or not set(anchors)<=t:
        raise ValueError("Unapproved source accession")
    if Counter(manifest[x] for x in nt)!=expected:
        raise ValueError("Final species set/count changed; reserve replacements must be within species")
    if Counter(norm(tax[x]["species"]) for x in anchors)!=Counter({x:1 for x in expected}):
        raise ValueError("Require one verified historical type anchor per species")
    anchor_tax={norm(tax[x]["species"]):tax[x] for x in anchors}
    seen_bs=set()
    seen_lineage=set()
    output=[]
    for role,records in (("type",anchors),("non_type",nt)):
        for acc,r in sorted(records.items()):
            if any(not r[k].strip() or norm(r[k]) in {"na","n/a","none","unknown","unresolved","-"} for k in required):
                raise ValueError(f"Missing or unresolved evidence: {acc}")
            if norm(r["decision"])!="approved" or norm(r["type_status"])!=role:
                raise ValueError(f"Not approved for role {role}: {acc}")
            bs,lin=norm(r["biosample"]),norm(r["lineage_id"])
            if not re.fullmatch(r"sam[a-z]+[0-9]+",bs) or bs in seen_bs or lin in seen_lineage:
                raise ValueError(f"Invalid/shared BioSample or lineage: {acc}")
            seen_bs.add(bs); seen_lineage.add(lin)
            if role=="non_type":
                c,d=float(r["completeness"]),float(r["contamination"])
                if not (math.isfinite(c) and math.isfinite(d) and 90<=c<=100 and 0<=d<=5 and r["quality_source"].strip() and norm(r["quality_source"]) not in {"na","unknown","none","-","n/a"}):
                    raise ValueError(f"Missing or failing quality evidence: {acc}")
                z=anchor_tax[manifest[acc]]
            else:
                z=tax[acc]
            if not all(z[k].strip() for k in ("domain","phylum","genus","species")):
                raise ValueError(f"Missing taxonomy: {acc}")
            output.append(dict(accession=acc,role=role,biosample=r["biosample"],lineage_id=r["lineage_id"],
                         **{k:z[k] for k in ("domain","phylum","genus","species")}))
    out=Path(a.out)
    out.mkdir(parents=True,exist_ok=False)
    tsv(out/"panel.tsv",["accession","role","biosample","lineage_id","domain","phylum","genus","species"],sorted(output,key=lambda x:x["accession"]))
    (out/"ids.txt").write_text("".join(x["accession"]+"\n" for x in sorted(output,key=lambda x:x["accession"])))
    changes=[dict(accession=x,species=manifest[x],action=act) for act,group in (("removed_primary",pr-set(nt)),("added_reserve",set(nt)-pr)) for x in sorted(group)]
    tsv(out/"replacements.tsv",["accession","species","action"],changes)
    (out/"summary.json").write_text(json.dumps(dict(status="REVIEWED_PANEL_STRUCTURAL_PASS",species=len(expected),non_type=len(nt),type_anchors=len(anchors),note="Reviewer evidence is not automatically verified."),indent=2)+"\n")

if __name__=="__main__":
    main()
