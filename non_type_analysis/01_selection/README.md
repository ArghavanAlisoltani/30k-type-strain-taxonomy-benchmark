# Selection and independent audit

Original parameters: --species 500 --isolates 5 --reserve 1 --seed 30495 --completeness 90 --contamination 5. Expanded: --species 2241; all other selection parameters unchanged. Preserve original and expanded outputs separately. Use the original metadata snapshot, not an updated online search.

On Cimarron, after job 60061 completes, collect these diagnostics (read-only):
```bash
W=/scratch/arghavan/30k/external
R=/scratch/arghavan/shared/IJSEM_non_type_2241x5_60061
sacct -j 60061 --format=JobID,State,Elapsed,AllocCPUS,MaxRSS,ExitCode
cat "$R/STATUS.txt" "$R/selection/expanded/summary.json"
head -n 3 "$W/res/56627/species_inventory.tsv"
head -n 3 "$R/selection/expanded/species_inventory.tsv"
head -n 2 "$R/selection/expanded/candidate_manifest.tsv"
head -n 2 "$R/selection/expanded/anchor_mapping_audit.tsv"
sha256sum "$W/code/select.py" "$W/code/select.py.bak" "$R/provenance/original_code/select.py"
diff -u "$W/code/select.py.bak" "$W/code/select.py" || test "$?" -eq 1
cat "$R/logs/selection_command.sh"
```
Read the actual selector to establish whether the inventory count is independent isolates after all filters, whether it is exhaustive, how missing quality and absent GTDB matches are treated, and whether reserves are optional. Check the December 3 change against the actual job script and metadata parsing, not just timestamps. Inspect selection order, strain normalization, BioSample deduplication, accession roots, GCA/GCF mappings, type strain culture collection aliases, species taxids and synonyms. Audit GTDB quality values and missingness separately; do not equate a RefSeq exclusion flag with low completeness. Reconcile the 39 original unmatched versions by accession lineage and record the effect on type exclusion and anchor availability.

After identifying the inventory columns, run audit_inventory.py with explicit field names for species and post-deduplication isolate counts. It checks both eligible species sets against the selected panel. It does not establish that the inventory is exhaustive or that counts are biological isolates. If the inventory contains only eligible or selected species, reconstruct the exhaustive inventory from the original selector before certifying coverage. Compare the original 500-species subset with the expanded selection for changes in candidate membership; record any changes rather than forcing old IDs. Inspect all failed/excluded filter strata and missing values. Do not alter the running job or overwrite its outputs.

Archive exact scripts (including select.py, select.sbatch, fetch_metadata.sh, fetch_json.py, json.sbatch, finalize.py, handover scripts and reviewed December 3 diff) and metadata checksums. The actual files must be copied from the cluster, not reconstructed here.
