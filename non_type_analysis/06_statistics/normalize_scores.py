#!/usr/bin/env python3
"""Convert native score tables into unique, auditable GCA pairs; retain original files."""
import argparse
import csv
import math
import re
from pathlib import Path

def accession(value):
    hits=set(re.findall(r"GCA_\d+\.\d+",Path(value.strip()).name))
    if len(hits)!=1:
        raise ValueError(f"Cannot map identifier: {value}")
    return hits.pop()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--method",choices=["mash","fastani","fastaai","16s"],required=True)
    p.add_argument("--inputs",nargs="+",required=True)
    p.add_argument("--out",required=True)
    p.add_argument("--direction",choices=["canonical","first"],help="Explicit FastANI directional rule")
    p.add_argument("--columns",nargs=3,metavar=("QUERY","TARGET","JACCARD"),help="Actual FastAAI TSV header names")
    a=p.parse_args()
    if a.method=="fastani" and not a.direction:
        p.error("Specify a documented FastANI direction")
    if a.method=="fastaai" and not a.columns:
        p.error("Specify actual raw Jaccard header columns")
    values={}
    missing=self_hits=duplicates=0
    for path in sorted(a.inputs):
        with open(path,newline="",encoding="utf-8-sig") as f:
            if a.method=="fastaai":
                reader=csv.DictReader(f,delimiter="\t")
                if not set(a.columns)<=set(reader.fieldnames or []):
                    raise ValueError(f"{path}: unexpected FastAAI header")
                source=([r[c] for c in a.columns] for r in reader)
            else:
                source=csv.reader(f,delimiter="\t")
            for r in source:
                if not r:
                    continue
                if len(r)<3:
                    raise ValueError(f"{path}: malformed row {r}")
                x,y=accession(r[0]),accession(r[1])
                if x==y:
                    self_hits+=1
                    continue
                if r[2].strip().casefold() in {"","na","n/a","nan"}:
                    missing+=1
                    continue
                score=float(r[2])
                hi=1 if a.method in {"mash","fastaai"} else 100
                if not math.isfinite(score) or not 0<=score<=hi:
                    raise ValueError(f"Invalid {a.method} score: {r}")
                key=tuple(sorted((x,y)))
                extra=[]
                if a.method=="fastani":
                    if len(r)!=5:
                        raise ValueError("FastANI must contain five fields")
                    matched,total=int(r[3]),int(r[4])
                    if not 0<total or not 0<=matched<=total:
                        raise ValueError(f"Invalid fragments: {r}")
                    extra=[matched,total,matched/total]
                row=[x,y,score,*extra]
                if key in values:
                    duplicates+=1
                    old=values[key]
                    if a.method=="fastani":
                        if old[:2]==row[:2] and old!=row:
                            raise ValueError(f"Conflicting same-direction records: {key}")
                        if a.direction=="canonical" and x==key[0]:
                            values[key]=row
                    elif not math.isclose(old[2],score,rel_tol=0,abs_tol=1e-8):
                        raise ValueError(f"Conflicting mirror scores: {key}; review original outputs")
                else:
                    values[key]=row
    header=["genome1","genome2","score"]
    if a.method=="fastani":
        header+=["matched_fragments","total_fragments","alignment_fraction"]
    with Path(a.out).open("x",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(header)
        w.writerows(values[k] for k in sorted(values))
    print(f"{a.method}: numeric_pairs={len(values)} missing_rows={missing} self_hits={self_hits} duplicate_rows={duplicates}")
if __name__=="__main__":
    main()
