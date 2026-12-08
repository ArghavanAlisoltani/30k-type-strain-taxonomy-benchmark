# Independent metadata verification

Retrieve NCBI Datasets JSON for primary, reserve and chosen type anchors with the exact accession.version. Use the cluster's original fetch_json.py and json.sbatch or the handover fetch_ncbi_json.sbatch after auditing their CLI. Capture datasets version, requested IDs, returned IDs, missing/changed versions, JSON checksum and retrieval date. Do not replace an accession silently. Use archived GTDB R232 metadata for independent comparison; absence from GTDB is not evidence of being non-type or of passing quality.

For every candidate, preserve raw evidence and review:
- Assembly version and GCA/GCF crosswalk, BioSample, strain/isolate names, culture collection numbers, assembly category, species TaxID and NCBI lineage; identify suppressed/replaced or non-isolate records.
- Type material flags from NCBI, GTDB and original type-strain culture aliases; reconcile multiple accession versions and the 39 historical unmatched IDs.
- Completeness >=90 and contamination <=5 with explicit source, version and units. Missing metrics cannot be silently treated as passing; confirm whether the historical selector allowed them.
- GTDB species assignment, type flags, discordance and missingness. Preserve the frozen NCBI label for primary evaluation; use GTDB as a sensitivity analysis, not an outcome-informed exclusion.
- Distinct biological lineage IDs and BioSamples within and across species; check shared strain aliases even if BioSample IDs differ. Use manual evidence for ambiguous aliases; never assert independence from unique accession IDs alone.
- Record reviewer, source evidence, decision, reason and any reserve replacement. Do not accept a candidate with unresolved type/lineage concerns. Do not select on ANI, Mash, FastAAI or 16S values.

Build two reviewed TSVs using the schema in 03_freeze. Provide one row for each admitted non-type or type anchor and a separate full decision log for all screened primary/reserve candidates, including rejected ones. Independent human review remains mandatory. Quality filtering may bias towards well-sequenced isolates; report missingness and distribution across domains/phyla/species. Verify candidate accessions against the expanded manifest including reserves, not just a list of names.
