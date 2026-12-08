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

## Correction after job 60061

Observed: 2,241 eligible species, 862 selected species, 4,310 primary candidates and 783 reserves. The previous subset sampler excludes genera with fewer than two eligible species and takes at most four species per genus. This is inappropriate for an exhaustive panel. The original selector SHA256 is 5bab9fd976fa4fdd14dd13e5a91c6124e36ed12b4e75a301f90b2719d90afadd. Its December 3 change was limited to metadata header parsing; aggregate filtering counts reproduced. The original file and failed output are retained.

The new patch_all_species.py checks the exact source checksum, preserves the old subset logic, and bypasses the genus/phylum sampling block only when the requested count equals the eligible count. It does not modify filters, the seeded greedy isolate selector, or cross-species BioSample checking. The latter can still stop selection if fewer than five candidates survive. audit_all_species.py compares the full 21,816-row inventories, exact 2,241 species TaxIDs and labels, role-specific lists, quality, strain tokens, BioSamples, original accession roots and anchor coverage. Expected 11,205 primary candidates and up to 2,019 reserves. The audit reports candidate counts, not verified independent biological isolates.

Reuse the frozen metadata already copied for 60061; no new bulk download or duplicate metadata copy. From a clean clone of this repository submit:
```bash
sbatch --account=sa-pi1-daveu /absolute/path/repo/non_type_analysis/01_selection/retry_all_species.sbatch /scratch/arghavan/shared/IJSEM_non_type_2241x5_60061 /absolute/path/repo momtaz
```
Fresh outputs and logs use the new SLURM job ID. Only after the audit passes, the previous selection/expanded is archived as selection/failed_60061 and selection/expanded becomes a symlink to the corrected output. Do not resubmit blindly after a late-stage failure; inspect logs and directory state. The old handover paths remain valid after promotion.

Scientific limitations confirmed by the source excerpt: (1) NCBI records excluded from RefSeq are removed, an ascertainment restriction, not a direct quality measurement; (2) candidate assemblies must match exact GTDB R232 GCA or identical GCF and have CheckM2 values; (3) missing type flags are allowed as negative proxies; (4) greedy distinct BioSamples and strain tokens are not independent biological lineage verification, and the capped greedy count is not a maximum matching or full census; (5) the NCBI prokaryote type strain report is not used in the displayed selection logic and should be cross-checked independently. Do not change these criteria during the exhaustive-sampling correction. Record any revised eligibility after manual review separately.

All eligible species should contribute to SS and method recovery. Genus-level ROC/PR requires both SS and SGDS comparisons. Singleton eligible genera therefore need a separate prespecified set of verified same-genus type references outside the selected panel or exclusion from discrimination metrics with transparent denominators. Do not discard those species from the primary recovery analysis.
