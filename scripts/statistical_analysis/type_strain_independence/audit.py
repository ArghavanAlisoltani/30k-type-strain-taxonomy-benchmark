#!/usr/bin/env python3
"""Audit repeated representation in the frozen 30,495-assembly benchmark."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import os
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd


FROZEN_SHA256 = {
    "gca_accessions_30495.txt": "22b39bc3038d5d6bca660829fd6dd559bbe4c4f1673a52e7eb2dda2af797dc53",
    "ncbi_assembly_metadata_key_columns_30495.tsv": "d6f54ba8af4b647eb224987df552fa2e81690e0dfad8c6dc8a226d1cbffc647a",
    "final_clean_taxonomy_30495_UPDATED.tsv": "978de411aefc5a8b8a1d667ac05585da8fcc867a423ea109e2c546ddf123ca8d",
    "binary_analysis_core.tsv": "796f78ad8b1a74597f172c2252f8dba015756eb6ceaf8c74e3f8df1414dd9fcf",
}
LEGACY_ID = re.compile(
    r"\b(ATCC|DSMZ|DSM|JCM|KCTC|LMG|NCTC|CIP|NBRC|CCUG|VKM|CECT|CGMCC|KACC|CCM|"
    r"CCTCC|NCCB|BCRC|IFO|CICC|CBS|NIES|IAM|NCIMB|MTCC|NRRL)\s*[-:]?\s*([A-Z]?\d[A-Z0-9.-]*)\b",
    re.IGNORECASE,
)
SCORES = ["identity_16s", "fastani", "mash_distance", "fastaai_jaccard"]
METADATA_FIELDS = {
    "gcf_accession": "gcf", "biosample_accession": "biosample", "bioproject_accession": "bioproject",
    "organism_name": "organism_name", "strain": "submitted_strain", "tax_id": "frozen_tax_id",
    "type_material_label": "frozen_type", "assembly_level": "assembly_level",
    "release_date": "release_date", "isolation_source": "isolation_source",
}


def sha256_file(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load_frozen(frozen_dir):
    metadata = pd.read_csv(frozen_dir / "ncbi_assembly_metadata_key_columns_30495.tsv",
                           sep="\t", dtype=str, keep_default_na=False)
    taxonomy = pd.read_csv(frozen_dir / "final_clean_taxonomy_30495_UPDATED.tsv",
                           sep="\t", dtype=str, keep_default_na=False)
    accessions = (frozen_dir / "gca_accessions_30495.txt").read_text().splitlines()
    if (len(accessions) != 30495 or len(set(accessions)) != 30495
            or any(not re.fullmatch(r"GCA_\d{9}\.\d+", x) for x in accessions)
            or set(metadata.gca_accession) != set(accessions) or set(taxonomy.accession) != set(accessions)):
        raise ValueError("Accession manifest mismatch")
    df = taxonomy.merge(metadata, left_on="accession", right_on="gca_accession", validate="one_to_one")
    if df.species.eq("").any() or len(df) != 30495:
        raise ValueError("Incomplete frozen taxonomy")
    return df


def legacy_ids(value):
    # Reproduce the earlier screen exactly. Punctuation removal here is never primary lineage evidence.
    return {prefix.upper() + ":" + re.sub(r"[.-]", "", identifier.upper())
            for prefix, identifier in LEGACY_ID.findall(value)}


def legacy_flags(x, y):
    sx, sy = x["strain_key"], y["strain_key"]
    same_label = bool(sx and sx == sy)
    shared_sample = bool(x["biosample_accession"] and x["biosample_accession"] == y["biosample_accession"])
    direct = same_label or shared_sample
    shared_id = x["strain_ids"] & y["strain_ids"]
    combined = direct or bool(shared_id)
    name_match = (x["strain_ids"] | x["name_ids"]) & (y["strain_ids"] | y["name_ids"])
    return dict(same_biosample=int(shared_sample), same_reported_strain=int(same_label),
                prior_direct=int(direct), prior_extra_129=int(bool(shared_id) and not direct),
                prior_combined=int(combined), prior_name_only=int(bool(name_match) and not combined),
                prior_shared_strain_tokens="|".join(sorted(shared_id)),
                prior_shared_tokens_including_names="|".join(sorted(name_match)))


def shared_assembly_representation(x, y):
    # Require the same versioned assembly or its explicit paired RefSeq link.
    return (x["accession"] == y["accession"]
            or bool(x["gcf_accession"] and x["gcf_accession"] == y["gcf_accession"]))


def representative_key(record):
    # Rank on frozen metadata only. Lower ranks win. Never inspect pair scores.
    grades = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}
    def numeric(field, missing):
        return float(record[field]) if record[field] else missing
    return (record.get("derived", False), grades.get(record["assembly_level"], 4),
            record["refseq_category"] != "reference genome",
            -numeric("checkm_completeness_percent", -1),
            numeric("checkm_contamination_percent", float("inf")),
            -numeric("contig_n50_bp", 0), record["accession"])


def positive_scores_and_manifest(core):
    include = ["pair_id", "genome1", "genome2", "relationship_ncbi", "y_ncbi", *SCORES,
               "fastani_alignment_fraction", "fastaai_scps"]
    positives = []
    for block in pd.read_csv(core, sep="\t", usecols=include, chunksize=120000):
        pos = block.loc[block["relationship_ncbi"] == "same_species"].copy()
        if len(pos):
            pos["accession_a"] = np.minimum(pos.genome1.to_numpy(), pos.genome2.to_numpy())
            pos["accession_b"] = np.maximum(pos.genome1.to_numpy(), pos.genome2.to_numpy())
            if not (pos.y_ncbi.eq(1).all() and pos.pair_id.eq(pos.accession_a+"||"+pos.accession_b).all()):
                raise ValueError("Invalid positive key or label")
            positives.append(pos[["accession_a", "accession_b", *SCORES, "fastani_alignment_fraction", "fastaai_scps"]])
    return pd.concat(positives, ignore_index=True)


def kind_summary(df):
    def numbers(v):
        acc = set(v.accession_a) | set(v.accession_b)
        return {"pairs": len(v), "genomes": len(acc), "species": v.original_species.nunique()}
    groups = {k: numbers(g) for k, g in df.groupby("primary_class")}
    for key in "ABCDEF":
        groups.setdefault(key, {"pairs": 0, "genomes": 0, "species": 0})
    for col in ("same_biosample", "prior_direct", "prior_extra_129", "prior_combined", "prior_name_only"):
        groups[col] = numbers(df[df[col].eq(1)])
    groups["confirmed"] = numbers(df[df.primary_class.isin(list("ABC"))])
    groups["confirmed_outside_3023"] = numbers(df[df.primary_class.isin(list("ABC")) & df.prior_combined.eq(0)])
    cats = pd.crosstab(df["primary_class"], [
        np.select([df.prior_direct.eq(1), df.prior_extra_129.eq(1), df.prior_name_only.eq(1)],
                  ["direct", "extra", "name"], default="other")])
    groups["legacy_by_class"] = cats.to_dict()
    groups["confidence"] = df.groupby(["primary_class","confidence"]).size().to_dict()
    groups["confidence"] = {"/".join(k):v for k,v in groups["confidence"].items()}
    return groups


class Components:
    def __init__(self, keys):
        self.parents = dict(zip(keys, keys))

    def root(self, key):
        while self.parents[key] != key:
            self.parents[key] = self.parents[self.parents[key]]
            key = self.parents[key]
        return key

    def join(self, left, right):
        a, b = self.root(left), self.root(right)
        if a != b:
            self.parents[max(a, b)] = min(a, b)


def read_dicts(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="", encoding="utf-8") as block:
        return list(csv.DictReader(block, delimiter="\t"))


def stable_culture_ids(value):
    # For probable-only flags, preserve internal punctuation and reject flanking derivative text.
    return {m.group(1).upper()+":"+m.group(2).upper()
            for segment in re.split(r"\s*(?:=|;|,|/)\s*",value.strip())
            if (m:=LEGACY_ID.fullmatch(segment.strip()))}


def joined_values(*values):
    return " | ".join(dict.fromkeys(x for x in values if x))


def endpoint_evidence(folder, records):
    endpoints = {v["accession"]:v for v in read_dicts(folder/"endpoint_evidence.tsv.gz")}
    extra = {v["accession"]:v for v in read_dicts(folder/"curated_endpoints.tsv")}
    restrictions = {v["accession"]:v for v in read_dicts(folder/"case_endpoints.tsv")}
    manual = {}
    for filename,default in (("verified_distinct.tsv.gz","D"),("case_pairs.tsv","")):
        for v in read_dicts(folder/filename):
            key=tuple(sorted((v["accession_a"],v["accession_b"])))
            decision=v.get("decision") or default
            if decision not in ("C","D","E","F"):
                raise ValueError(f"Bad adjudication class at {key}: {decision}")
            reason=v.get("reason") or v.get("rationale") or v.get("evidence") or ""
            refs=v.get("source") or v.get("source_refs") or ""
            manual[key]=decision,reason,refs
    for a,rec in records.items():
        ev=endpoints.get(a,{})
        cross=extra.get(a,{})
        review=restrictions.get(a,{})
        rec.update(authority=ev,independent=cross,restriction=review)
        rec["derived"]=bool(re.search(r"deriv|adapted|recombinant|domesticat"," ".join([
            rec["strain"],review.get("status",""),review.get("detail",""),cross.get("taxonomic_relation","")]),re.I))
        rec["blocked"]=review.get("status","")=="block_lineage"
    return manual


def adjudicate(x,y,fl,manual):
    key=(x["accession"],y["accession"])
    u,v=x["authority"],y["authority"]
    first,second=x["independent"],y["independent"]
    same_assembly=shared_assembly_representation(x,y)
    same_authority=bool(u.get("lineage_key") and u.get("lineage_key")==v.get("lineage_key"))
    e1,e2=first.get("evidence_lineage",""),second.get("evidence_lineage","")
    cross_shared=bool(e1 and e2 and e1.casefold()==e2.casefold())
    explicit=manual.get(key)
    generic_risk=(x["strain_key"] in {"MISSING","UNKNOWN","NOT PROVIDED","NOT APPLICABLE","TYPE STRAIN","T","TYPE"}
                  or x["strain_key"] in x["ambiguous_names"])
    restricted=x["blocked"] or y["blocked"]
    flags=dict(shared_versioned_assembly=int(same_assembly),same_authority_lineage=int(same_authority),
               same_curated_lineage=int(cross_shared),generic_or_reused_label=int(bool(fl["same_reported_strain"]) and generic_risk),
               lineage_exclusion_flag=int(restricted),manual_case=int(bool(explicit)))
    ref=""
    if same_assembly:
        cl,conf,reason="A","documented","Same explicit versioned assembly representation"
    elif fl["same_biosample"]:
        cl,conf,reason="B","documented","Both GCA records link to the same nonempty BioSample"
    elif explicit and (not restricted or explicit[0] in ("E","F")):
        cl,reason,ref=explicit
        conf={"C":"verified","D":"verified","E":"supported","F":"unresolved"}[cl]
    elif restricted:
        cl,conf,reason="F","unresolved","An endpoint's reported lineage is disputed or superseded"
    elif same_authority or cross_shared:
        cl,conf="C","verified"
        reason=("Both accession records map to the same documented type lineage"
                if same_authority else "Targeted nomenclatural and accession evidence establishes a common type lineage")
    else:
        specific=(fl["same_reported_strain"] and not generic_risk and len(x["strain_key"])>=4
                  and bool(re.search(r"[A-Z]",x["strain_key"])) and bool(re.search(r"\d",x["strain_key"])))
        probable_voucher=bool(x["stable_ids"] & y["stable_ids"])
        conflict=any(ev.get("conflict_notes","") for ev in (u,v)) or bool(
            u.get("lineage_key") and v.get("lineage_key") and not same_authority)
        probable=(specific or probable_voucher) and not conflict and not(x["derived"] or y["derived"])
        cl="F"
        conf="probable_same" if probable else "unresolved"
        if conflict:
            reason="Conflicting identifiers or different candidate types without decisive pair evidence"
        elif probable:
            reason="Specific submitted identifier agrees; independent accession-to-lineage support is incomplete"
        elif fl["prior_name_only"]:
            reason="Organism-name match lacks independent strain provenance for both endpoints"
        else:
            reason="Insufficient accession-level evidence of shared or distinct biological origin"
    if cl in "CDE" and not(ref or u.get("source_refs") or first.get("source")):
        raise ValueError(f"Missing source for adjudicated pair {key}")
    return flags | dict(primary_class=cl,confidence=conf,classification_basis=reason,case_sources=ref)


def endpoint_columns(rec):
    ev,cross,review=rec["authority"],rec["independent"],rec["restriction"]
    cols={name:rec.get(orig,"") for orig,name in METADATA_FIELDS.items()}
    for name in ("lineage_key","type_name","type_category","voucher_matches","taxids","identity_status",
                 "current_biosample_strain","current_culture_collection","current_type_annotation",
                 "current_biosample","current_type_label","current_accession","authority_evidence","current_isolate","current_organism","current_gcf","conflict_notes"):
        cols[name]=ev.get(name,"")
    cols["curated_type"]=cross.get("evidence_lineage","")
    cols["nomenclatural_relation"]=cross.get("taxonomic_relation","")
    cols["manual_endpoint_review"]=review.get("detail","")
    cols["endpoint_sources"]=joined_values(ev.get("source_refs",""),cross.get("source",""),review.get("source",""))
    return cols


def assign_groups(records,rows):
    # Merge shared samples first. Every pair within a component must have direct A/B/C support.
    order={"A":0,"B":1,"C":2}
    comp=Components(records)
    members={k:{k} for k in records}
    confirmed={(v["accession_a"],v["accession_b"]) for v in rows if v["primary_class"] in order}
    for v in sorted((v for v in rows if v["primary_class"] in order),
                    key=lambda v:(order[v["primary_class"]],v["accession_a"],v["accession_b"])):
        a,b=comp.root(v["accession_a"]),comp.root(v["accession_b"])
        if a==b or any(tuple(sorted((x,y))) not in confirmed for x in members[a] for y in members[b]):
            continue
        merged=members.pop(a)|members.pop(b)
        comp.join(a,b)
        members[comp.root(a)]=merged
    reps={group:min(items,key=lambda a:representative_key(records[a])) for group,items in members.items()}
    for row in rows:
        for s in ("a","b"):
            group=comp.root(row["accession_"+s])
            row["confirmed_group_"+s]=group
            row["representative_"+s]=reps[group]
    return dict(rejected_assemblies=sum(len(v)-1 for v in members.values()),
                nonsingleton_components=sum(len(v)>1 for v in members.values()),
                largest_component=max(map(len,members.values())),
                confirmed_cross_component_pairs=sum(comp.root(x)!=comp.root(y) for x,y in confirmed))


def build_master(frozen_dir,score_dir,evidence_dir):
    frozen=load_frozen(frozen_dir)
    counts=frozen.groupby("species").size()
    if (len(counts),int((counts==1).sum()),sum(counts*(counts-1)//2))!=(21971,16584,16402):
        raise ValueError("Unreconciled frozen species multiplicities")
    records={r["accession"]:r for r in frozen.to_dict("records")}
    label_species=defaultdict(set)
    for r in records.values():
        r["strain_key"]=" ".join(r["strain"].upper().split())
        r["strain_ids"],r["name_ids"]=legacy_ids(r["strain"]),legacy_ids(r["organism_name"])
        r["stable_ids"]=stable_culture_ids(r["strain"])
        if r["strain_key"]:
            label_species[r["strain_key"]].add(r["species"])
    ambiguous_names={k for k,v in label_species.items() if len(v)>1}
    manual=endpoint_evidence(evidence_dir,records)
    output={}
    for a,r in records.items():
        r["ambiguous_names"]=ambiguous_names
        output[a]=endpoint_columns(r)
    rows=[]
    for species,subset in frozen.groupby("species"):
        for a,b in itertools.combinations(sorted(subset.accession),2):
            x,y=records[a],records[b]
            flags=legacy_flags(x,y)
            row=dict(accession_a=a,accession_b=b,original_species=species,original_genus=x["genus"])
            row.update(flags)
            row.update(adjudicate(x,y,flags,manual))
            for suffix,accession in (("a",a),("b",b)):
                row.update({k+"_"+suffix:v for k,v in output[accession].items()})
            rows.append(row)
    groups=assign_groups(records,rows)
    df=pd.DataFrame.from_records(rows)
    core=positive_scores_and_manifest(score_dir/"binary_analysis_core.tsv")
    df=df.merge(core,on=["accession_a","accession_b"],how="outer",validate="one_to_one",indicator=True)
    if len(df)!=16402 or not df["_merge"].eq("both").all():
        raise ValueError("Within-species pairs differ from frozen core")
    df.drop(columns="_merge",inplace=True)
    for name in SCORES:
        state=np.where(df[name].isna(),"no_result","numeric")
        if name=="mash_distance":
            state=np.where(df[name].eq(1),"distance_1",state)
        df[name+"_status"]=state
    df=df.sort_values(["accession_a","accession_b"]).reset_index(drop=True)
    leading=["accession_a","accession_b","original_species","original_genus","primary_class","confidence",
             "classification_basis","prior_direct","prior_extra_129","prior_combined","prior_name_only",
             "same_biosample","same_reported_strain",*SCORES]
    df=df[leading+[x for x in df.columns if x not in leading]]
    old=(df.prior_direct.sum(),df.prior_extra_129.sum(),df.prior_combined.sum(),df.prior_name_only.sum())
    if old!=(2894,129,3023,738):
        raise ValueError(f"Legacy screen mismatch: {old}")
    return df,groups

"""Sensitivity of the frozen SS/SGDS score universe to strain representation."""
import numpy as np
import pandas as pd
from scipy.stats import t as student_t
from sklearn.metrics import average_precision_score, roc_auc_score

AUDIT_METHODS = {
    "16S": ("identity_16s", 98.65),
    "FastANI": ("fastani", 95.0),
    "Mash": ("mash_distance", 0.05),
    "FastAAI/Jaccard": ("fastaai_jaccard", None),
}


def _canonical_audit_pairs(a, b):
    a = np.asarray(a, dtype=object)
    b = np.asarray(b, dtype=object)
    return pd.MultiIndex.from_arrays([np.where(a <= b, a, b), np.where(a <= b, b, a)])


def _sensitivity_inputs(core_path, master):
    cat_cols = ["genome1", "genome2", "genus_eval", "gtdb_genus_eval"]
    cols = cat_cols + ["y_ncbi", "y_gtdb"] + [v[0] for v in AUDIT_METHODS.values()]
    core = pd.read_csv(core_path, sep="\t", usecols=cols,
                       dtype=dict.fromkeys(cat_cols, "category") | {"y_ncbi": "int8"})
    pos = core.y_ncbi.eq(1).to_numpy()
    if set(core.y_ncbi.unique()) != {0, 1} or (pos.sum(), (~pos).sum()) != (16402, 1754127):
        raise ValueError("Core differs from the frozen SS/SGDS populations")
    expected = _canonical_audit_pairs(core.loc[pos, "genome1"], core.loc[pos, "genome2"])
    indexed = master.set_index(_canonical_audit_pairs(master.accession_a, master.accession_b))
    if not expected.is_unique or not indexed.index.is_unique or not expected.sort_values().equals(indexed.index.sort_values()):
        raise ValueError("Master and core positive canonical pairs do not form an exact bijection")
    matched = indexed.loc[expected].reset_index(drop=True)
    classes = matched.primary_class
    if classes.isna().any() or not classes.isin(list("ABCDEF")).all():
        raise ValueError("Incomplete pair classification")
    rep_map = pd.concat([
        matched[["accession_" + s, "representative_" + s]].set_axis(["acc", "rep"], axis=1)
        for s in ["a", "b"]], ignore_index=True).drop_duplicates()
    if rep_map.acc.duplicated().any() or rep_map.rep.isna().any() or rep_map.rep.eq("").any():
        raise ValueError("Inconsistent representative map")
    reps = rep_map.set_index("acc").rep
    if not reps.loc[reps.unique()].eq(reps.unique()).all():
        raise ValueError("Representatives must identify retained accessions")
    discarded = reps.index[reps.ne(reps.index)]
    rep_keep = ~(core.genome1.isin(discarded) | core.genome2.isin(discarded)).to_numpy()
    pos_idx = np.flatnonzero(pos)
    def exclude_positive(mask):
        keep = np.ones(len(core), dtype=bool)
        keep[pos_idx[mask]] = False
        return keep
    scenarios = {
        "Original": np.ones(len(core), dtype=bool),
        "Exclude A+B pairs": exclude_positive(classes.isin(["A", "B"]).to_numpy()),
        "Exclude A+B+C pairs": exclude_positive(classes.isin(["A", "B", "C"]).to_numpy()),
        "One representative": rep_keep,
        "Representatives; D/E positives": rep_keep & exclude_positive(~classes.isin(["D", "E"]).to_numpy()),
    }
    return core, pos_idx, matched, scenarios


def _auc_cluster_parts(score, y, groups, n_groups):
    """Exact delete-one-genus AUC using concordances and half credit for ties."""
    order = np.argsort(score, kind="stable")
    s, labels, g = score[order], y[order], groups[order]
    starts = np.r_[0, 1 + np.flatnonzero(s[1:] != s[:-1])]
    sizes = np.diff(np.r_[starts, len(s)])
    ps = np.add.reduceat(labels, starts, dtype=np.float64)
    ns = sizes - ps
    lower_neg = np.cumsum(ns) - .5 * ns
    higher_pos = ps.sum() - np.cumsum(ps) + .5 * ps
    numerator = float(np.dot(ps, lower_neg))
    pos_contrib = np.bincount(g, labels * np.repeat(lower_neg, sizes), minlength=n_groups)
    neg_contrib = np.bincount(g, (1 - labels) * np.repeat(higher_pos, sizes), minlength=n_groups)
    # Pairs of observations both internal to one genus would otherwise be removed twice.
    order = np.argsort(g, kind="stable")
    sg, yg, gg = s[order], labels[order], g[order]
    starts = np.r_[0, 1 + np.flatnonzero((sg[1:] != sg[:-1]) | (gg[1:] != gg[:-1]))]
    sizes = np.diff(np.r_[starts, len(gg)])
    ps = np.add.reduceat(yg, starts, dtype=np.float64)
    ns = sizes - ps
    tie_groups = gg[starts]
    split = np.r_[0, 1 + np.flatnonzero(tie_groups[1:] != tie_groups[:-1])]
    preceding = np.cumsum(ns) - ns
    local_lower = preceding - np.repeat(preceding[split], np.diff(np.r_[split, len(ps)]))
    within = np.bincount(tie_groups, ps * (local_lower + .5 * ns), minlength=n_groups)
    pg = np.bincount(groups, weights=y, minlength=n_groups)
    ng = np.bincount(groups, weights=1-y, minlength=n_groups)
    denom = (pg.sum() - pg) * (ng.sum() - ng)
    loo = np.divide(numerator - pos_contrib - neg_contrib + within, denom,
                    out=np.full(n_groups, np.nan), where=denom > 0)
    return numerator / (pg.sum() * ng.sum()), loo


def _ap_genus_parts(score, y, groups, n_groups):
    """Exact AP after deleting each genus, evaluated at the positive score thresholds."""
    descending = np.sort(np.unique(-score[y == 1]))
    bins = np.searchsorted(descending, -score)
    k = len(descending)
    # Scores below the last positive threshold never enter average precision.
    pos = np.bincount(bins[y == 1], minlength=k+1)[:k]
    total = np.bincount(bins, minlength=k+1)[:k]
    cumulative_pos, cumulative_all = np.cumsum(pos), np.cumsum(total)
    global_ap = float(np.dot(pos, cumulative_pos/cumulative_all) / pos.sum())
    order = np.argsort(groups, kind="stable")
    group_order, bins, labels = groups[order], bins[order], y[order]
    starts = np.r_[0, 1 + np.flatnonzero(group_order[1:] != group_order[:-1]), len(group_order)]
    out = np.full(n_groups, global_ap)
    for a, b in zip(starts[:-1], starts[1:]):
        locals_all = np.bincount(bins[a:b], minlength=k+1)[:k]
        locals_pos = np.bincount(bins[a:b][labels[a:b] == 1], minlength=k+1)[:k]
        numer = cumulative_pos - np.cumsum(locals_pos)
        denom = cumulative_all - np.cumsum(locals_all)
        pr = np.divide(numer, denom, out=np.zeros(k), where=denom > 0)
        remain = pos - locals_pos
        out[group_order[a]] = np.dot(remain, pr)/remain.sum() if remain.sum() else np.nan
    return global_ap, out


def _evaluate_population(keep, valid, y, genus, score, threshold, low_is_better, jackknife):
    n_groups = int(genus.max()) + 1
    intended = keep & (y >= 0)
    ready = intended & valid & (genus >= 0)
    positive = y == 1
    pg = np.bincount(genus[ready & positive], minlength=n_groups)
    ng = np.bincount(genus[ready & ~positive], minlength=n_groups)
    both = (pg > 0) & (ng > 0)
    eligible = ready & both[genus]  # genus=-1 is removed by ready
    row = {
        "intended_ss": int((intended & positive).sum()), "intended_sgds": int((intended & ~positive).sum()),
        "recovered_ss": int((intended & valid & positive).sum()),
        "recovered_sgds": int((intended & valid & ~positive).sum()),
        "eligible_ss": int(pg[both].sum()), "eligible_sgds": int(ng[both].sum()),
        "eligible_genera": int(both.sum()),
    }
    extras = {"groups": both}
    if both.sum() < 2 or row["eligible_ss"] < 2:
        return row, extras
    labels, g, raw = y[eligible], genus[eligible], score[eligible]
    oriented = -raw if low_is_better else raw
    row["roc_auc"] = float(roc_auc_score(labels, oriented))
    row["ap"] = float(average_precision_score(labels, oriented))
    row["prevalence"] = float(labels.mean())
    if jackknife:
        rank_auc, extras["auc_loo"] = _auc_cluster_parts(oriented, labels, g, n_groups)
        rank_ap, extras["ap_loo"] = _ap_genus_parts(oriented, labels, g, n_groups)
        if abs(rank_auc - row["roc_auc"]) > 1.e-12 or abs(rank_ap - row["ap"]) > 1.e-12:
            raise ValueError("Tie-weighted AUC or AP disagrees with scikit-learn")
    if threshold is not None:
        hit = raw <= threshold if low_is_better else raw >= threshold
        tp = int(np.sum(hit & (labels == 1)))
        fp = int(np.sum(hit & (labels == 0)))
        fn, tn = row["eligible_ss"] - tp, row["eligible_sgds"] - fp
        row.update(tp=tp, fn=fn, tn=tn, fp=fp, sensitivity=tp / (tp + fn),
                   specificity=tn / (tn + fp), precision=tp/(tp+fp) if tp+fp else np.nan)
        if jackknife:
            group_tp = np.bincount(g, weights=hit & (labels == 1), minlength=n_groups)
            denom = row["eligible_ss"] - np.where(both, pg, 0)
            extras["sensitivity_loo"] = np.divide(tp - group_tp, denom,
                        out=np.full(n_groups, np.nan), where=denom > 0)
            group_fp = np.bincount(g, weights=hit & (labels == 0), minlength=n_groups)
            neg_left = row["eligible_sgds"] - np.where(both, ng, 0)
            fp_left, tp_left = fp-group_fp, tp-group_tp
            extras["specificity_loo"] = np.divide(neg_left-fp_left, neg_left,
                        out=np.full(n_groups, np.nan), where=neg_left > 0)
            extras["precision_loo"] = np.divide(tp_left, tp_left+fp_left,
                        out=np.full(n_groups, np.nan), where=(tp_left+fp_left) > 0)
    return row, extras


def _paired_genus_interval(point_delta, reduced, original, groups):
    valid = (reduced - original)[groups]
    if len(valid) < 2 or not np.isfinite(valid).all():
        return np.nan, np.nan
    se = np.sqrt((len(valid) - 1) / len(valid) * np.sum((valid - valid.mean()) ** 2))
    half = student_t.ppf(.975, df=len(valid) - 1) * se
    return point_delta - half, point_delta + half


def _descriptive_ani(matched, scores):
    d = matched.loc[np.isfinite(scores), ["original_species", "prior_direct"]].copy()
    d["above"] = scores[np.isfinite(scores)] >= 95.
    if not d.prior_direct.isin([0, 1]).all():
        raise ValueError("prior_direct must be boolean or 0/1")
    d["prior_direct"] = d.prior_direct.astype(int)
    by = d.groupby(["original_species", "prior_direct"]).above.agg(["sum", "count"]).unstack(fill_value=0)
    # Raw difference and deletion shift use pair weights; mixed-species contrast gives
    # each comparable species one vote and hence changes the target population.
    obs = np.column_stack([by["sum", 1], by["count", 1], by["sum", 0], by["count", 0]]).astype(float)
    def estimates(array):
        mh, mn, oh, on = array.sum(axis=0)
        z = array[(array[:, 1] > 0) & (array[:, 3] > 0)]
        contrast = (z[:, 0]/z[:, 1] - z[:, 2]/z[:, 3]).mean() if len(z) else np.nan
        return np.array([mh/mn - oh/on, (mh+oh)/(mn+on) - oh/on, contrast])
    mix = obs[(obs[:, 1] > 0) & (obs[:, 3] > 0)]
    baseline = estimates(obs)
    rng = np.random.default_rng(20260914)
    boots = np.stack([estimates(obs[rng.integers(0, len(obs), len(obs))]) for _ in range(2500)])
    ci = np.nanquantile(boots, [.025, .975], axis=0)
    names = ["matched_minus_other", "all_minus_other", "mixed_species_equal_weight_difference"]
    result = {n: {"point_pp": float(100*baseline[i]), "lower_pp": float(100*ci[0, i]),
                  "upper_pp": float(100*ci[1, i])} for i,n in enumerate(names)}
    result.update(direct_pass=int(obs[:, 0].sum()), direct_n=int(obs[:, 1].sum()),
                  comparison_pass=int(obs[:, 2].sum()), comparison_n=int(obs[:, 3].sum()),
                  numerical_species=len(obs), matched_species=int((obs[:, 1]>0).sum()),
                  other_species=int((obs[:, 3]>0).sum()), mixed_species=len(mix),
                  mixed_direct_pass=int(mix[:, 0].sum()), mixed_direct_n=int(mix[:, 1].sum()),
                  mixed_other_pass=int(mix[:, 2].sum()), mixed_other_n=int(mix[:, 3].sum()),
                  bootstrap_reps=len(boots), bootstrap_seed=20260914)
    return result


def compute_sensitivity(core_path, master):
    """Return audit statistics and direct-match ANI summaries. No files written."""
    core, pos_idx, matched, scenarios = _sensitivity_inputs(core_path, master)
    columns = {m: core[c].to_numpy(dtype=float) for m, (c, _) in AUDIT_METHODS.items()}
    mscore = columns["Mash"]
    ncbi = core.y_ncbi.to_numpy()
    valid_by_method = {m: np.isfinite(raw) for m, raw in columns.items()}
    valid_by_method["Mash"] &= mscore < 1.
    complete = np.logical_and.reduce(list(valid_by_method.values()))
    labels = {
        "NCBI": (ncbi, core.genus_eval.cat.codes.to_numpy()),
        "GTDB R232": (core.y_gtdb.fillna(-1).to_numpy(dtype=np.int8), core.gtdb_genus_eval.cat.codes.to_numpy()),
    }
    output = []
    for method, (_, threshold) in AUDIT_METHODS.items():
        raw = columns[method]
        for reference, (y, genus) in labels.items():
            plans = {"Method-specific": valid_by_method[method]}
            if reference == "NCBI":
                plans["Four-method complete-case"] = complete
            if method == "Mash":
                plans["Submitted numeric Mash"] = np.isfinite(raw)
            for population, valid in plans.items():
                base_stats = base_parts = None
                for scenario, keep in scenarios.items():
                    primary = reference == "NCBI" and population == "Method-specific"
                    row, parts = _evaluate_population(keep, valid, y, genus, raw, threshold,
                                                        method == "Mash", primary)
                    if scenario == "Original":
                        base_stats, base_parts = row.copy(), parts
                    else:
                        row["lost_eligible_genera"] = int((base_parts["groups"] & ~parts["groups"]).sum())
                        if primary and row["eligible_genera"] >= 2:
                            # Keep exactly the final eligible genera in the original as well.
                            # This separates genus selection from pair removal within those genera.
                            fixed = (genus >= 0) & parts["groups"][genus]
                            old_same_genera, _ = _evaluate_population(fixed, valid, y, genus, raw, threshold,
                                                                      method == "Mash", False)
                            for metric in ["roc_auc", "ap", "sensitivity", "specificity", "precision"]:
                                if metric in row and metric in old_same_genera:
                                    row["delta_within_retained_genera_"+metric] = row[metric] - old_same_genera[metric]
                    for metric in ["roc_auc", "ap", "sensitivity", "specificity", "precision"]:
                        if metric not in row or metric not in base_stats:
                            continue
                        delta = row[metric] - base_stats[metric]
                        row["delta_"+metric] = delta
                        key = "auc_loo" if metric == "roc_auc" else metric+"_loo"
                        if primary and key in parts and key in base_parts:
                            lo, hi = _paired_genus_interval(delta, parts[key], base_parts[key],
                                                 parts["groups"] | base_parts["groups"])
                            row.update({"delta_"+metric+"_lo": lo, "delta_"+metric+"_hi": hi})
                    row.update(scenario=scenario, method=method, reference=reference, population=population)
                    output.append(row)
    ani = _descriptive_ani(matched, columns["FastANI"][pos_idx])
    s5_scores = np.isfinite(np.column_stack(list(columns.values()))).all(axis=1)
    s5 = _evaluate_population(scenarios["Original"], s5_scores, ncbi, labels["NCBI"][1],
                              columns["FastANI"], 95., False, False)[0]
    ani["submitted_common_case_eligible_ss"] = s5["eligible_ss"]
    ani["submitted_common_case_eligible_sgds"] = s5["eligible_sgds"]
    ani["submitted_common_case_eligible_genera"] = s5["eligible_genera"]
    ani["mash_one_ss"] = int(((mscore == 1.) & (ncbi == 1)).sum())
    ani["mash_one_sgds"] = int(((mscore == 1.) & (ncbi == 0)).sum())
    ani["retained_rows"] = {k: int(v.sum()) for k, v in scenarios.items()}
    ani["historical_flags"] = {}
    for flag in ["prior_direct", "prior_combined"]:
        if flag not in matched:
            continue
        flag_data = matched[flag]
        if not flag_data.isin([0, 1]).all():
            raise ValueError("Historical candidate flag must be boolean or 0/1")
        flag_mask = flag_data.to_numpy(dtype=bool)
        candidate_scores = columns["FastANI"][pos_idx[flag_mask]]
        keep = scenarios["Original"].copy()
        keep[pos_idx[flag_mask]] = False
        row, _ = _evaluate_population(keep, valid_by_method["FastANI"], ncbi, labels["NCBI"][1],
                                      columns["FastANI"], 95., False, False)
        row["flagged_pairs"] = int(flag_mask.sum())
        row["flagged_scored"] = int(np.isfinite(candidate_scores).sum())
        row["flagged_ge95"] = int((candidate_scores >= 95).sum())
        row["retained_scored_ge95"] = int((columns["FastANI"][pos_idx[~flag_mask]] >= 95).sum())
        ani["historical_flags"][flag] = row
    distinct = matched.primary_class.isin(["D", "E"])
    ani["documented_distinct_ss"] = int(distinct.sum())
    ani["documented_distinct_species"] = int(matched.loc[distinct, "original_species"].nunique())
    ani["documented_distinct_genera"] = int(core.iloc[pos_idx[distinct]].genus_eval.nunique())
    return pd.DataFrame(output), ani

"""Independent SQLite import and result display. The verification logic is in verify.sql."""
import csv
import hashlib
import json
import re
import sqlite3
from pathlib import Path


def verify_sql(sql_path, frozen_dir, score_dir, master_path=None, extra_queries=(), sensitivity_reference=None):
    """Read original TSVs into an in-memory SQLite database; leave source files untouched."""
    db = sqlite3.connect(":memory:")
    db.create_function("rx_replace", 3, lambda p, r, s: re.sub(p, r, s), deterministic=True)
    db.create_function("rx_all", 2, lambda p, s: json.dumps(re.findall(p, s)), deterministic=True)
    db.create_function("upper_unicode", 1, str.upper, deterministic=True)
    db.create_function("rx_full", 2, lambda p, s: bool(re.fullmatch(p, s)), deterministic=True)
    db.execute("PRAGMA temp_store=MEMORY")

    def load_tsv(path, table, columns, header=True, numeric=()):
        with Path(path).open(encoding="utf-8-sig", newline="") as stream:
            reader = csv.reader(stream, delimiter="\t")
            if header:
                fields = next(reader)
                if len(set(fields)) != len(fields):
                    raise ValueError(f"{path}: duplicate column names")
                indices = [fields.index(c) for c in columns]
            else:
                indices = list(range(len(columns)))
            numeric_indices = {columns.index(c) for c in numeric}
            declarations = [f'"{c}" '+("REAL" if i in numeric_indices else "TEXT")
                            for i, c in enumerate(columns)]
            db.execute(f'CREATE TABLE "{table}" ({", ".join(declarations)})')

            def records():
                for line in reader:
                    values = [line[i] for i in indices]
                    for n in numeric_indices:
                        value = values[n]
                        values[n] = None if value in ("", "NA", "N/A", "NaN", "nan") else float(value)
                    yield values

            db.executemany(f'INSERT INTO "{table}" VALUES ('+", ".join("?" for _ in columns)+")", records())

    load_tsv(frozen_dir / "gca_accessions_30495.txt", "manifest", ["accession"], False)
    load_tsv(frozen_dir / "final_clean_taxonomy_30495_UPDATED.tsv", "taxonomy", ["accession", "genus", "species"])
    load_tsv(frozen_dir / "ncbi_assembly_metadata_key_columns_30495.tsv", "metadata",
             ["gca_accession", "gcf_accession", "organism_name", "strain", "biosample_accession", "type_material_label"])
    metrics = ["fastani", "identity_16s", "mash_distance", "fastaai_jaccard"]
    load_tsv(score_dir / "binary_analysis_core.tsv", "core",
             ["pair_id", "genome1", "genome2", "relationship_ncbi", "y_ncbi", "genus_eval"]+metrics, numeric=metrics)
    for table, method in (("F-ANI.dat", "ani"), ("MASH.dat", "mash"), ("VSEARCH.dat", "rna")):
        load_tsv(score_dir/table, "input_"+method, ["a", "b", "value"], False, ["value"])
    load_tsv(score_dir / "F-AAI.dat", "input_aai", ["#target", "query", "Jaccard"], True, ["Jaccard"])
    master_columns = ["accession_a","accession_b","original_species","primary_class","prior_direct","prior_extra_129",
                      "prior_name_only","prior_combined","same_biosample","same_reported_strain",
                      "confirmed_group_a","confirmed_group_b","representative_a","representative_b"] + metrics
    if master_path:
        load_tsv(master_path, "master", master_columns, numeric=metrics)
    instructions, scenario_query = Path(sql_path).read_text(encoding="utf-8").split("-- SCENARIO QUERY")
    baseline, master_checks = instructions.split("-- AUDITED MASTER")
    db.executescript(baseline)
    scenarios = ["Original"]
    if master_path:
        db.executescript(master_checks)
        scenarios += ["Exclude A+B pairs", "Exclude A+B+C pairs", "One representative", "Representatives; D/E positives"]
    else:
        db.execute("CREATE TEMP VIEW pair_mask AS SELECT rowid id, 0 exclude_ab, 0 exclude_abc, 0 discard_rep, 0 exclude_not_de FROM core")

    numbers = {k:v for k,v in db.execute("SELECT metric, measured FROM results ORDER BY metric")}
    disagreements = list(db.execute("SELECT metric, measured, expected FROM checks WHERE measured IS NOT expected"))
    for metric, measured, expected in db.execute("SELECT metric, measured, expected FROM checks ORDER BY metric"):
        print(f"SQL\t{metric}\t{measured}\texpected {expected}")
    for row in db.execute("SELECT group_name, pairs, reported, ge95, round(rate,6) FROM fastani_strata ORDER BY group_name"):
        print("SQL\tFastANI\t"+"\t".join(map(str,row)))
    for metric, value in sorted(numbers.items()):
        print(f"SQL\t{metric}\t{value}")
    for label, predicate in {"all":"1","direct":"direct","additional":"additional",
                             "expanded":"combined","name_only":"name_only"}.items():
        digest = hashlib.sha256()
        for (key,) in db.execute("SELECT k FROM legacy WHERE "+predicate+" ORDER BY k"):
            digest.update((key+"\n").encode("utf-8"))
        numbers["key_sha256_"+label] = digest.hexdigest()
        print(f"SQL\tkey_sha256_{label}\t{digest.hexdigest()}")
    thresholds = {"16S":98.65, "FastANI":95., "Mash":-.05, "FastAAI/Jaccard":None}
    scenario_rows = []
    for scenario in scenarios:
        for method, cutoff in thresholds.items():
            result = db.execute(scenario_query, dict(scenario=scenario, method=method, cut=cutoff))
            row = dict(zip((column[0] for column in result.description), result.fetchone()))
            print("SQL scenario", json.dumps(row), sep="\t", flush=True)
            scenario_rows.append(row)
    if sensitivity_reference is not None:
        rows = {(r["scenario"],r["method"]):r for r in sensitivity_reference
                if r["reference"]=="NCBI" and r["population"]=="Method-specific"}
        for row in scenario_rows:
            counterpart = rows[row["scenario"],row["method"]]
            for col, value in row.items():
                if col in ("scenario", "method") or value is None:
                    continue
                expected = counterpart[col]
                if not np.isclose(float(value), float(expected), atol=1e-10, rtol=0):
                    disagreements.append((row["scenario"]+"/"+row["method"]+"/"+col,value,expected))
    numbers["scenario_results"] = scenario_rows
    for query in extra_queries:
        print("SQL diagnostic", query, list(db.execute(query)), sep="\t")
    db.close()
    if disagreements:
        raise ValueError(f"SQL verification failures: {disagreements}")
    return numbers



"""Adjudicate versioned assemblies against a frozen NCBI type-material registry.

Independent of method scores. Separate formal nomenclatural types from the accepted
species, genome TaxID, BioSample-level designations and assembly-level type label.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from itertools import combinations
import json
from pathlib import Path
import re
import unicodedata

TYPE_FIELDS = ['accession','lineage_key','type_name','type_category','voucher_matches','taxids','identity_status','current_biosample_strain','current_culture_collection','current_type_annotation','current_isolate','current_organism','current_gcf','conflict_notes','source_refs','current_type_label','current_accession','current_biosample','authority_evidence']
D_FIELDS = ['accession_a','accession_b','rationale','source_refs']
SUPPORTED = {'TYPE_MATERIAL','TYPE_MATERIAL_SYN','TYPE_MATERIAL_NEOTYPE'}
FORMAL = {'type strain','neotype strain'}
DERIVED = re.compile(r'\b(?:recombinant|derivative|derived|mutants?|mutagenized|transformed|variant|engineered|subclones?|subline|passaged|attenuated|knockout|laboratory[- ]evolved|spontaneous|tagged)\b|(?:^|\s)(?:flag|delta|egfp|gfp)[- +/]|(?:Δ|∆)|\b(?:rif[- ]?[rR]|StrR)\b',re.I)
BAD = {'','none','na','n/a','missing','unknown','not collected','not provided','not applicable','unavailable'}
SPLIT = re.compile(r'\s*(?:[;,=]|\s/\s|\s+and\s+|\s+or\s+)\s*',re.I)
PICRO = {'GCA_000008265.1':('Picrophilus torridus','https://www.ncbi.nlm.nih.gov/bioproject/10641;https://lpsn.dsmz.de/species/picrophilus-torridus'), 'GCA_900176435.1':('Picrophilus oshimae','https://www.ncbi.nlm.nih.gov/biosample/SAMN02745355;https://lpsn.dsmz.de/species/picrophilus-oshimae')}

def read_tsv(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def read_dump(path):
    with Path(path).open(encoding='utf-8') as f:
        for line in f:
            yield line.rstrip('\n').removesuffix('\t|').split('\t|\t')

def normal(s):
    s = unicodedata.normalize('NFKC',s).upper().strip()
    return re.sub(r'\s+','',s)

def binomial(name):
    words = name.split()
    return ' '.join(words[:2]) if len(words)>=2 else name

def name_key(name):
    m = re.fullmatch(r'(\S+) (\S+) subsp\. (\S+)',name)
    return ' '.join(m.groups()[:2]) if m and m.group(2)==m.group(3) else name

def split_values(value):
    return [part.strip() for part in SPLIT.split(value or '') if part.strip().lower() not in BAD]

def dump_voucher(raw):
    # Keep intra-identifier punctuation. Consume only recognized collection/code separators.
    personal = raw.lower().startswith(('personal::','strain '))
    if personal:
        text = re.sub(r'^(personal::|strain )','',raw,flags=re.I)
        return ('personal',normal(text))
    # The same identifier usually appears as both COLLECTION:ID and COLLECTION ID.
    m = re.fullmatch(r'([A-Za-z][A-Za-z0-9/._-]*)(?:\s*:\s*|\s+)(.+)',raw)
    if not m or ':' in m[2] or not re.search(r'\d',m[2]): return ('','')
    p,v = m.groups()
    return p.upper(),normal(v)

class Registry:
    def __init__(self, root):
        self.vouchers = defaultdict(set)
        self.personal = defaultdict(set)
        self.excluded = defaultdict(set)
        self.scopes = defaultdict(set)
        self.idnames = defaultdict(set)
        self.taxids = defaultdict(set)
        self.name_types = defaultdict(set)
        self.prefixes = set()
        self.same_deposit = defaultdict(set)
        for taxid,name,kind,raw in read_dump(root/'typematerial.dmp'):
            if kind not in FORMAL: continue
            k = kind,name_key(name)
            self.taxids[k].add(taxid)
            self.scopes[binomial(name)].add(taxid)
            self.idnames[taxid].add(binomial(name))
            self.name_types[name.lower()].add(k)
            self.name_types[k[1].lower()].add(k)
            pref,v = dump_voucher(raw)
            if not pref: continue
            if pref=='personal': self.personal[v].add(k); continue
            self.prefixes.add(pref)
            self.vouchers[pref+':'+v].add(k)
            self.same_deposit[k].add(pref+':'+v)
        for tid,name,kind,raw in read_dump(root/'excludedfromtype.dmp'):
            pref,v = dump_voucher(raw)
            if pref:
                self.excluded[pref+':'+v].add((tid,name,kind))
        # Multiple names can represent a common nomenclatural type. Conservative:
        # unite only names already co-scoped by taxonomy and sharing at least two
        # independently named collection prefixes, in the same formal category.
        shared = defaultdict(set)
        for voucher, groups in self.vouchers.items():
            pref = voucher.split(':',1)[0]
            if '/' in pref or len(groups)>8: continue
            for a,b in combinations(sorted(groups),2):
                if a[0]==b[0] and self.taxids[a] & self.taxids[b]: shared[a,b].add(pref)
        self.parent={k:k for k in self.taxids}
        def find(k):
            while self.parent[k] != k:
                self.parent[k] = self.parent[self.parent[k]]; k=self.parent[k]
            return k
        for (a,b),prefixes in shared.items():
            if len(prefixes)>=2:
                ra,rb=find(a),find(b);self.parent[max(ra,rb)] = min(ra,rb)
        self.parent = {k:find(k) for k in self.parent}
        self.group_aliases=defaultdict(set)
        for k,root_key in self.parent.items():self.group_aliases[root_key].add(k)
        pref_regex='|'.join(map(re.escape,sorted(self.prefixes,key=lambda p:(-len(p),p))))
        self.deposit_re = re.compile(r'^('+pref_regex+r')(?:\s*[: ]\s*|-?(?=\d))(.+)$',re.I)
        self.in_name = re.compile(r'(?<![A-Za-z0-9])('+pref_regex+r')(?:\s*:\s*|\s+|-?(?=\d))(?=[A-Za-z.-]{0,8}\d)([A-Za-z0-9.-]*\d[A-Za-z0-9.-]*)(?![A-Za-z0-9])',re.I)

    def parse(self,s):
        s=re.sub(r'^strain\s+','',s.strip(),flags=re.I)
        s=re.sub(r'\s*\(T\)$','',s,flags=re.I)
        m=self.deposit_re.fullmatch(s)
        if m and re.search(r'\d',m[2]):
            return m[1].upper()+':'+normal(m[2])
        return ''

    def scope(self,tax,meta,extra):
        use={meta['tax_id']}
        for n in (tax['species'],binomial(meta['organism_name']),binomial(extra.get('organism',''))):
            use.update(self.scopes[n]);use.update(self.scopes[name_key(n)])
        return use

    def endpoint(self,tax,meta,extra):
        acc=meta['gca_accession']; use=self.scope(tax,meta,extra)
        refs=set(); notes=set(); evidence=set(); matched=set(); excluded=set(); bad=[]; personal_found=set(); type_hint=set()
        if extra:
            refs.add('https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/'+acc+'/dataset_report')
        def matches(groups):
            return {k for k in groups if self.taxids[k] & use}
        for part in split_values(extra.get('type_annotation','')):
            m=re.fullmatch(r'(?:type strain|neotype strain) of (.+)',part,re.I)
            if m: type_hint.update(self.name_types[m[1].strip().lower()])
        all_groups=[]
        for src,col in [('frozen_strain',meta['strain']),('sample_culture',extra.get('culture','')),('sample_strain',extra.get('strain','')),('isolate',extra.get('isolate',''))]:
            for part in split_values(col):
                v=self.parse(part)
                if v:
                    found=matches(self.vouchers.get(v,set()))
                    if found:
                        matched.add(v);all_groups.append({self.parent[k] for k in found});evidence.add(src+'='+v)
                    elif self.vouchers.get(v) or self.excluded.get(v):
                        bad.append(v)
                    for tid,n,k in self.excluded.get(v,[]):
                        if tid in use: excluded.add(n+' ('+k+')')
                elif normal(part) in self.personal:
                    found=matches(self.personal[normal(part)])
                    # A local strain designation is supplementary only. Require a
                    # specific, globally unique personal token and a second source
                    # explicitly assigning the sample to this named type.
                    unique={self.parent[k] for k in self.personal[normal(part)]}
                    token=normal(part)
                    if len(unique)==1 and len(token)>=6 and re.search('[A-Z]',token) and re.search('[0-9]',token) and matches(type_hint):
                        agree=found & type_hint
                        if agree:personal_found.update(agree); evidence.add(src+'=personal:'+token)
                    for tid,n,k in self.excluded.get('personal:'+token,[]):
                        if tid in use: excluded.add(n+' ('+k+')')
        group_set=set.intersection(*all_groups) if all_groups else {self.parent[k] for k in personal_found}
        scope_hint=matches(type_hint);hint_keys={self.parent[k] for k in scope_hint}
        current=extra.get('type_label',''); old=meta['type_material_label']
        if old not in SUPPORTED: notes.add('frozen designation '+old)
        if extra and (not current or current not in SUPPORTED):notes.add('current type designation '+(current or 'absent'))
        if extra and extra.get('live_acc') and extra['live_acc']!=acc:notes.add('assembly version superseded')
        if extra and extra.get('biosample') and meta['biosample_accession'] and extra['biosample']!=meta['biosample_accession']:notes.add('BioSample changed')
        if extra and extra.get('sample_status') in ('withdrawn','suppressed'):notes.add('BioSample '+extra['sample_status'])
        if bad: notes.add('competing or out-of-scope voucher '+','.join(sorted(set(bad))))
        if excluded: notes.add('excluded voucher '+','.join(sorted(excluded)))
        if DERIVED.search(' '.join([meta['organism_name'],meta['strain'],extra.get('strain',''),extra.get('isolate',''),extra.get('sample_title','')])):notes.add('derivative or modified culture wording')
        if all_groups and not group_set: notes.add('declared vouchers assign conflicting types')
        if type_hint and group_set and not group_set & hint_keys:notes.add('BioSample named type conflicts')
        if group_set and hint_keys: group_set&=hint_keys
        org_v=[]
        for text in (meta['organism_name'],extra.get('organism','')):
            for m in self.in_name.finditer(text):
                v=m[1].upper()+':'+normal(m[2]); additional=matches(self.vouchers.get(v,set()))
                if additional:org_v.append({self.parent[k] for k in additional})
        if group_set and any(not(v&group_set) for v in org_v):notes.add('organism name implies another type')
        if acc in PICRO and group_set and any(PICRO[acc][0]==k[1] for k in group_set):
            notes.discard('organism name implies another type');refs.update(PICRO[acc][1].split(';'));evidence.add('manual=heterotypic organism-name artifact resolved')
        if len(group_set)>1: notes.add('voucher maps to multiple distinct types')
        if group_set and (old=='TYPE_MATERIAL_NEOTYPE' or current=='TYPE_MATERIAL_NEOTYPE') and all(k[0]!='neotype strain' for k in group_set):notes.add('neotype category conflict')
        if group_set and (old=='TYPE_MATERIAL' or current=='TYPE_MATERIAL') and all(k[0]=='neotype strain' for k in group_set):notes.add('type versus neotype requires review')
        key=next(iter(group_set)) if len(group_set)==1 and not notes and (matched or personal_found) else None
        tids=sorted({tid for k in group_set for alias in self.group_aliases[k] for tid in self.taxids[alias]})
        if group_set or excluded or bad:
            refs.add('NCBI:new_taxdump:2026-11-23:typematerial.dmp');refs.update('https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id='+t for t in tids)
        if excluded:refs.add('NCBI:new_taxdump:2026-11-23:excludedfromtype.dmp')
        status=('verified_collection_voucher' if matched else 'verified_named_personal_and_BioSample') if key else ('conflict_or_ineligible' if notes else 'no_qualified_voucher')
        return dict(zip(TYPE_FIELDS,[acc,'|'.join(key) if key else '',key[1] if key else '',key[0] if key else '', ';'.join(sorted(matched)), ';'.join(tids),status,extra.get('strain',''),extra.get('culture',''),extra.get('type_annotation',''),extra.get('isolate',''),extra.get('organism',''),extra.get('gcf',''),'; '.join(sorted(notes)),';'.join(sorted(refs)),current,extra.get('live_acc',''),extra.get('biosample',''),';'.join(sorted(evidence))]))


def make_curation(metadata,taxonomy,registry_dir,extra_path,out_dir):
    registry=Registry(Path(registry_dir))
    meta={r['gca_accession']:r for r in read_tsv(metadata)};tax={r['accession']:r for r in read_tsv(taxonomy)}
    if set(meta)!=set(tax): raise ValueError('Assembly records differ between frozen inputs')
    extras={}
    if extra_path and Path(extra_path).exists():
        with gzip.open(extra_path,'rt',encoding='utf-8') as f: extras={r['acc']:r for l in f if (r:=json.loads(l))}
    out_dir=Path(out_dir);out_dir.mkdir(parents=True,exist_ok=True)
    groups=defaultdict(list);results={}
    with (out_dir/'endpoint_evidence.tsv').open('w',newline='') as f:
        writer=csv.DictWriter(f,TYPE_FIELDS,delimiter='\t',lineterminator='\n');writer.writeheader()
        for a in sorted(meta):
            r=registry.endpoint(tax[a],meta[a],extras.get(a,{}));writer.writerow(r); results[a]=r; groups[tax[a]['species']].append(a)
    with (out_dir/'verified_distinct.tsv').open('w',newline='') as f:
        writer=csv.DictWriter(f,D_FIELDS,delimiter='\t',lineterminator='\n');writer.writeheader()
        for s,items in sorted(groups.items()):
            for a,b in combinations(items,2):
                x,y=results[a],results[b];n,m=x['type_name'],y['type_name']; r=''
                if not n or not m or n==m or x['type_category']!='type strain' or y['type_category']!='type strain':continue
                # A unique registered deposit, the same species scope and a shared
                # taxid alone do not prove heterotypy. Require a publicly named
                # synonym type or two distinct subspecies with explicit types.
                suba=bool(re.fullmatch(re.escape(s)+r' subsp\. \S+',n));subb=bool(re.fullmatch(re.escape(s)+r' subsp\. \S+',m))
                if (suba and (m==s or subb)) or (subb and n==s): r='different named non-nominotypical subspecies types in NCBI Taxonomy'
                if {a,b}==set(PICRO):r='two published heterotypic types independently verified by LPSN and original projects'
                if not r: continue
                refs=';'.join(sorted(set(x['source_refs'].split(';'))|set(y['source_refs'].split(';'))));writer.writerow(dict(zip(D_FIELDS,[a,b,r,refs])))
    print('Endpoints',Counter(r['identity_status'] for r in results.values()))
    return results



if __name__ == "__main__":
    p=argparse.ArgumentParser()
    for k in ("frozen","scores","output"):
        p.add_argument("--"+k,type=Path,required=True)
    args=p.parse_args()
    folder=Path(__file__).resolve().parent
    for name,expected in FROZEN_SHA256.items():
        source=(args.scores if name.startswith("binary") else args.frozen)/name
        if sha256_file(source)!=expected: raise ValueError("Unexpected source hash: "+str(source))
    args.output.mkdir(parents=True,exist_ok=True)
    master,groups=build_master(args.frozen,args.scores,folder/"evidence")
    path=args.output/"type_strain_independence_master.tsv"
    master.to_csv(path,sep="\t",index=False)
    print(json.dumps(groups),flush=True)
    results,notes=compute_sensitivity(args.scores/"binary_analysis_core.tsv",master)
    results.to_csv(args.output/"scenario_scratch.tsv",sep="\t",index=False)
    (args.output/"estimates.json").write_text(json.dumps(notes,indent=2))
    verify_sql(folder/"verify.sql",args.frozen,args.scores,path,sensitivity_reference=results.to_dict("records"))
