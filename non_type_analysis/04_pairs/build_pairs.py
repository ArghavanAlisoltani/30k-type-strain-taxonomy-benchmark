#!/usr/bin/env python3
"""Create intended within-genus pair universe and per-genus ID lists."""
import argparse
import csv
import itertools
import json
import re
from collections import defaultdict,Counter
from pathlib import Path

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panel",required=True)
    p.add_argument("--out",required=True)
    a=p.parse_args()
    with open(a.panel,newline="",encoding="utf-8") as f:
        reader=csv.DictReader(f,delimiter="\t")
        if not {"accession","domain","genus","species","role"}<=set(reader.fieldnames or []):
            raise ValueError("Invalid panel schema")
        rows=list(reader)
    seen=set()
    groups=defaultdict(list)
    for r in rows:
        acc=r["accession"]
        if not re.fullmatch(r"GCA_\d+\.\d+",acc) or acc in seen or r["role"] not in {"type","non_type"}:
            raise ValueError(f"Invalid or duplicate panel row {acc}")
        if not all(r[k].strip() for k in ("domain","genus","species")):
            raise ValueError(f"Missing taxonomy: {acc}")
        seen.add(acc)
        groups[(r["domain"].strip().casefold(),r["genus"].strip().casefold())].append(r)
    out=Path(a.out)
    out.mkdir(parents=True,exist_ok=False)
    (out/"groups").mkdir()
    counts=Counter()
    with (out/"intended_pairs.tsv").open("x",newline="") as f, (out/"groups.tsv").open("x",newline="") as g:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        gw=csv.writer(g,delimiter="\t",lineterminator="\n")
        w.writerow(["genome1","genome2","relation","comparison","group"])
        gw.writerow(["group","domain","genus","genomes"])
        for i,((domain,genus),group) in enumerate(sorted(groups.items()),1):
            gid=f"g{i:05d}"
            group.sort(key=lambda x:x["accession"])
            gw.writerow([gid,domain,genus,len(group)])
            (out/"groups"/(gid+".txt")).write_text("".join(r["accession"]+"\n" for r in group))
            for x,y in itertools.combinations(group,2):
                relation="SS" if x["species"].strip().casefold()==y["species"].strip().casefold() else "SGDS"
                comp="_".join(sorted([x["role"],y["role"]]))
                w.writerow([x["accession"],y["accession"],relation,comp,gid])
                counts[relation+"|"+comp]+=1
    (out/"counts.json").write_text(json.dumps(dict(counts),indent=2)+"\n")

if __name__=="__main__":
    main()
