# Non-type candidate selection

The selector here is byte-identical to the source executed in successful SLURM job 60078. SHA256: f3e6d4ed3f56936fcd15cd641fa8a6a8ec417bb2f42d8a4b68829d60c28e968c. It uses the Python 3.10+ standard library. For exhaustive selection it bypasses the subset sampler's genus caps; the original subset behavior is preserved.

Inputs: frozen 30,495 GCA accession versions, frozen taxonomy TSV, and the original metadata directory containing assembly_summary_genbank.txt, bac120_metadata_r232.tsv.gz, ar53_metadata_r232.tsv.gz and taxdump.tar.gz. Reuse the archived snapshots; current downloads are not guaranteed to reproduce the panel.

```bash
R=/absolute/path/benchmark_repository
I=/absolute/path/frozen_inputs
O=/absolute/path/new_selection
sbatch --account=ACCOUNT "$R/non_type_analysis/01_selection/run_selection.sbatch" "$R/non_type_analysis/01_selection/select.py" "$I/gca_accessions_30495.txt" "$I/final_clean_taxonomy_30495_UPDATED.tsv" "$I/metadata" "$O" 2241
```

Parameters: five primary isolates, one optional reserve, seed 30495, CheckM2 completeness >=90%, contamination <=5%. Expected outputs: candidate_gca_ids.txt (11,205), reserve_gca_ids.txt (2,019), candidate_manifest.tsv, species_inventory.tsv, type_anchor_manifest.tsv, anchor_mapping_audit.tsv and summary.json.

Selection uses exact GCA or identical GCF metadata mappings, excludes explicitly RefSeq-flagged assemblies, and screens known type flags, aliases, accession roots and BioSamples. Greedy distinct strain tokens and BioSamples are independence proxies, not proof of biological identity. GTDB membership and RefSeq exclusion filtering restrict ascertainment; discordant GTDB clusters are retained. Review missing type flags and the 39 unmatched historical type accessions independently.

Audit the outputs using the archived Cimarron audit code before release. The successful run's exact inputs, outputs, logs and original selector are retained separately. No genome download is needed to reproduce this metadata-only selection.
