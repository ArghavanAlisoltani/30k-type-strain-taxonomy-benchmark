# Freeze reviewed accessions

Run only after the selection audit and independent metadata review. The approved non-type and anchor TSVs both require columns accession, biosample, lineage_id, reviewer, evidence, decision, type_status. Non-type rows additionally require completeness, contamination, quality_source. Set decision=approved; type_status=non_type or type respectively. Lineage IDs must be manually reconciled biological strain identities, not accession IDs. Evidence should identify exact source records. For anchors, require the frozen historical GCA version and verified type material. Record any historical version reconciliation separately. A missing old exact accession must not be silently replaced.

The candidate manifest must contain primary and reserve accessions with their species labels; if reserves are elsewhere, first combine them in an explicitly documented normalized TSV. Use primary and reserve ID lists from the expanded run. The freeze tool requires an inventory audit report with INVENTORY_MATCH_ONLY and enforces its exact species list through the primary panel and replacement checks. It does not validate reviewer evidence itself. Keep the full decisions for rejected candidates and reserve substitutions alongside the approved TSVs.

```bash
python3 non_type_analysis/03_freeze/freeze_panel.py --help
```
Output is a new panel.tsv, ids.txt, replacements.tsv and summary.json under a fresh directory. Preserve input checksums. One anchor per species is a proposed design choice to limit repeated type strain lineages; report the choice and comparison against the original type-type panel separately.
