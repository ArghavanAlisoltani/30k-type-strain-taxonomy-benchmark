#!/usr/bin/env python3
"""Compare eligible species sets using explicitly identified inventory columns."""
import argparse
import csv
import json
from collections import Counter
from pathlib import Path

def norm(s):
    return " ".join(s.split()).casefold()

def rows(path, required):
    with open(path, encoding="utf-8-sig", newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        if not r.fieldnames or not set(required) <= set(r.fieldnames):
            raise ValueError(f"{path}: expected {required}; found {r.fieldnames}")
        for row in r:
            if None in row or any(v is None for v in row.values()):
                raise ValueError(f"{path}: malformed row")
            yield row

def inventory(path, species, count, minimum):
    d = {}
    for row in rows(path, [species, count]):
        key = norm(row[species])
        n = int(row[count])
        if not key or key in d or n < 0:
            raise ValueError(f"{path}: blank/duplicate species or invalid count: {key}")
        d[key] = n
    return {k for k, n in d.items() if n >= minimum}, d

def audit(old, new, panel, inv_species, count, panel_species, target=2241, minimum=5):
    a, ac = inventory(old, inv_species, count, minimum)
    b, bc = inventory(new, inv_species, count, minimum)
    c = Counter(norm(r[panel_species]) for r in rows(panel, [panel_species]))
    report = dict(old_eligible=len(a), new_eligible=len(b), selected_species=len(c),
                  selected_records=sum(c.values()), eligible_species=sorted(b), old_inventory_rows=len(ac),
                  new_inventory_rows=len(bc), old_only=sorted(a-b), new_only=sorted(b-a),
                  eligible_not_selected=sorted(b-set(c)), selected_not_eligible=sorted(set(c)-b),
                  count_changes={k:[ac[k],bc[k]] for k in sorted(ac.keys() & bc.keys()) if ac[k]!=bc[k]},
                  incorrect_panel_counts={k:v for k,v in c.items() if v!=minimum})
    ok = (len(a)==len(b)==len(c)==target and a==b==set(c) and
          not report["incorrect_panel_counts"] and not report["count_changes"])
    report["status"] = "INVENTORY_MATCH_ONLY" if ok else "REVIEW_REQUIRED"
    return report, ok

def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("old","new","panel","inventory-species-column","count-column","panel-species-column","out"):
        p.add_argument("--"+arg, required=True)
    p.add_argument("--target", type=int, default=2241)
    p.add_argument("--minimum", type=int, default=5)
    a = p.parse_args()
    if a.target<1 or a.minimum<1:
        p.error("positive target and minimum required")
    report, ok = audit(a.old,a.new,a.panel,a.inventory_species_column,a.count_column,a.panel_species_column,a.target,a.minimum)
    with Path(a.out).open("x", encoding="utf-8") as f:
        json.dump(report,f,indent=2)
        f.write("\n")
    print(report["status"])
    return 0 if ok else 1

if __name__=="__main__":
    raise SystemExit(main())
