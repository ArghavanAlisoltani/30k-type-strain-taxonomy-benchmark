#!/usr/bin/env python3
"""Stage exact, reviewed FASTA mappings without copying the genome collection."""
import argparse
import csv
import re
from pathlib import Path

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("ids","fasta-map","out"):
        p.add_argument("--"+k,required=True)
    a=p.parse_args()
    ids=Path(a.ids).read_text().split()
    if not ids or len(ids)!=len(set(ids)) or any(not re.fullmatch(r"GCA_\d+\.\d+",x) for x in ids):
        raise ValueError("Invalid group accession list")
    with open(a.fasta_map,newline="") as f:
        reader=csv.DictReader(f,delimiter="\t")
        if not {"accession","fasta"}<=set(reader.fieldnames or []):
            raise ValueError("Expected accession and fasta")
        mapping={}
        for r in reader:
            if r["accession"] in mapping:
                raise ValueError("Duplicate accession in FASTA mapping")
            mapping[r["accession"]]=r
    def validate(value):
        path=Path(value)
        if not path.is_absolute() or not path.is_file() or not path.stat().st_size:
            raise ValueError(f"Missing/non-absolute FASTA {path}")
        with path.open("rb") as f:
            if not f.read(1)==b">":
                raise ValueError(f"Expected plain uncompressed FASTA: {path}")
        return path.resolve()
    seqs={x:validate(mapping[x]["fasta"]) for x in ids}
    if len(set(seqs.values()))!=len(seqs):
        raise ValueError("Multiple accessions map to same FASTA path")
    protein_flags=[bool(mapping[x].get("protein","").strip()) for x in ids]
    if any(protein_flags) and not all(protein_flags):
        raise ValueError("Incomplete protein mapping")
    prots={x:validate(mapping[x]["protein"]) for x in ids} if all(protein_flags) else {}
    if len(set(prots.values()))!=len(prots):
        raise ValueError("Multiple accessions map to same protein path")
    out=Path(a.out).resolve()
    out.mkdir(parents=True,exist_ok=False)
    for data,dirname,ext,listname in ((seqs,"genomes","fna","genomes.list"),(prots,"proteins","faa","proteins.list")):
        if not data:
            continue
        d=out/dirname
        d.mkdir()
        paths=[]
        for x in sorted(data):
            target=d/(x+"."+ext)
            target.symlink_to(data[x])
            paths.append(str(target))
        (out/listname).write_text("\n".join(paths)+"\n")
if __name__=="__main__":
    main()
