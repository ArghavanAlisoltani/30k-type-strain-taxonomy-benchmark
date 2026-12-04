"""Check the targeted curation inputs and report structural evidence limitations."""
from itertools import combinations
from pathlib import Path
import pandas as pd


def check(root):
    evidence = root/"evidence"
    reviewed = root/"sources/curation"
    frozen = root/"inputs/repository/data"
    def read(path):
        return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    def verify(frame, name):
        pd.testing.assert_frame_equal(frame.reset_index(drop=True), read(evidence/name))
    metadata = read(frozen/"ncbi_assembly_metadata_key_columns_30495.tsv").set_index("gca_accession")
    species = read(frozen/"final_clean_taxonomy_30495_UPDATED.tsv").set_index("accession").species
    cross = read(reviewed/"curated_endpoints.tsv")
    cross = cross[cross.taxonomic_relation != "documented_domesticated_descendant"]
    verify(cross, "curated_endpoints.tsv")
    cases = read(reviewed/"endpoints.tsv").to_dict("records")
    blocked = metadata.index[(metadata.strain == "168") & species.reindex(metadata.index).eq("Bacillus subtilis")]
    for accession in [*blocked, "GCA_016746035.1", "GCA_024618585.1"]:
        if any(row["accession"] == accession for row in cases):
            continue
        source = ("https://www.atcc.org/products/23857" if accession in blocked else
                  "https://www.ncbi.nlm.nih.gov/biosample/"+metadata.at[accession,"biosample_accession"])
        cases.append(dict(accession=accession, status="block_lineage",
                          detail="Local isolate or laboratory designation conflicts with assignment to authenticated type.",
                          source=source))
    verify(pd.DataFrame(cases), "case_endpoints.tsv")
    pairs = read(reviewed/"pairs.tsv").to_dict("records")
    for _, group in cross.groupby(cross.accession.map(species)):
        for left, right in combinations(group.itertuples(),2):
            if left.evidence_lineage == right.evidence_lineage:
                continue
            if any("neotype" in rec.taxonomic_relation for rec in (left,right)):
                continue
            a,b = sorted([left.accession,right.accession])
            pairs.append(dict(accession_a=a, accession_b=b, decision="D",
                              reason="Distinct name-bearing types documented in the targeted nomenclatural crosswalk",
                              source=left.source+" | "+right.source))
    verify(pd.DataFrame(pairs).drop_duplicates(["accession_a","accession_b"]), "case_pairs.tsv")


if __name__ == "__main__":
    check(Path(__file__).resolve().parent)
    print("PASS: all three targeted curation input tables")
