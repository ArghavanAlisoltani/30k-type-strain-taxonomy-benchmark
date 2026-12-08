#!/usr/bin/env python3
"""Reconcile independently defined intended pairs and normalized scores for existing ROC/PR."""
import argparse
import pandas as pd
from pathlib import Path

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("pairs","panel","mash","fastani","fastaai","16s","out"):
        p.add_argument("--"+k,required=True)
    p.add_argument("--comparison",choices=["all","non_type_type","non_type_non_type","type_type"],default="all")
    a=p.parse_args()
    out=Path(a.out)
    d=pd.read_csv(a.pairs,sep="\t",dtype=str)
    if d.empty or not d.relation.isin(["SS","SGDS"]).all() or not d.comparison.isin(["non_type_type","non_type_non_type","type_type"]).all():
        raise ValueError("Invalid intended pairs")
    def keys(x):
        return x[["genome1","genome2"]].min(axis=1)+"|"+x[["genome1","genome2"]].max(axis=1)
    d["pair_id"]=keys(d)
    if d.pair_id.duplicated().any() or d.genome1.eq(d.genome2).any():
        raise ValueError("Duplicate or self intended pair")
    tax=pd.read_csv(a.panel,sep="\t",dtype=str).set_index("accession",verify_integrity=True)
    if not set(d.genome1)|set(d.genome2)<=set(tax.index):
        raise ValueError("Unknown intended accession")
    for side in (1,2):
        for k in ("domain","genus","species","phylum","role"):
            d[f"{k}{side}"]=d[f"genome{side}"].map(tax[k])
    if not (d.domain1.eq(d.domain2)&d.genus1.str.casefold().eq(d.genus2.str.casefold())).all():
        raise ValueError("Cross-genus or cross-domain intended pairs")
    if not d.relation.eq("SS").eq(d.species1.str.casefold().eq(d.species2.str.casefold())).all():
        raise ValueError("Inconsistent intended labels")
    comparison=d.role1.where(d.role1.le(d.role2),d.role2)+"_"+d.role2.where(d.role1.le(d.role2),d.role1)
    if not d.comparison.eq(comparison).all():
        raise ValueError("Inconsistent comparison stratum")
    d["y_ncbi"]=d.relation.eq("SS").astype(int)
    d["relationship_ncbi"]=d.relation.map({"SS":"same_species","SGDS":"same_genus_diff_species"})
    d["genus_eval"]=d.domain1+"|"+d.genus1
    d["phylum_eval"]=d.phylum1
    universe=set(d.pair_id)
    cols=[]
    for path,col,upper in ((a.mash,"mash_distance",1),(a.fastani,"fastani",100),(a.fastaai,"fastaai_jaccard",1),(getattr(a,"16s"),"identity_16s",100)):
        x=pd.read_csv(path,sep="\t",dtype={"genome1":str,"genome2":str})
        x["pair_id"]=keys(x)
        if x.pair_id.duplicated().any() or not set(x.pair_id)<=universe:
            raise ValueError(f"{col}: duplicate or outside intended universe")
        x[col]=pd.to_numeric(x.score,errors="raise")
        if not x[col].between(0,upper).all():
            raise ValueError(f"{col}: invalid score")
        keep=["pair_id",col]
        if col=="fastani":
            for k in ("matched_fragments","total_fragments","alignment_fraction"):
                x["fastani_"+k]=pd.to_numeric(x[k],errors="raise")
                keep.append("fastani_"+k)
            x["fastani_query"]=x.genome1
            x["fastani_reference"]=x.genome2
            keep+=["fastani_query","fastani_reference"]
        d=d.merge(x[keep],on="pair_id",how="left",validate="one_to_one")
        cols.append(col)
    if a.comparison!="all":
        d=d[d.comparison.eq(a.comparison)].copy()
    if d.empty:
        raise ValueError("No pairs in requested comparison")
    d["mash_detectable_similarity"]=d.mash_distance.lt(1)
    out.mkdir(parents=True,exist_ok=False)
    d.to_csv(out/"binary_analysis_core.tsv",sep="\t",index=False)
    report=[]
    for (relation,comparison),z in d.groupby(["relation","comparison"]):
        for col in cols:
            report.append(dict(relation=relation,comparison=comparison,method=col,intended=len(z),numeric=int(z[col].notna().sum()),missing=int(z[col].isna().sum())))
    pd.DataFrame(report).to_csv(out/"pair_recovery.tsv",sep="\t",index=False)
if __name__=="__main__":
    main()
