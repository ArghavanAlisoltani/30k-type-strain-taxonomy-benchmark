# Non-type genome external validation

Separate workflow for the IJSEM revision. Target: all 2,241 previously eligible species, five independent non-type isolates per species (11,205 candidates). Original type-material dataset: 30,495 frozen GCA accession versions. Do not alter the original analysis. This directory contains new audit and orchestration code, not evidence of historical execution.

## Execution order
1. 01_selection: archive the exact selector, metadata snapshots, original job 56627 and expanded job 60061. Inspect the selector and compare the eligible species inventories. Confirm the denominator is all eligible species, not only selected rows.
2. 02_metadata_verification: independently reconcile current assembly records, BioSamples, strain aliases, type status, quality, GTDB assignments and 39 unmatched historical type accessions. Approve or reject each isolate. Replacement is limited to verified same-species reserve candidates; document every replacement. Never use one of the evaluated similarity scores to choose or reject genomes for the primary evaluation.
3. 03_freeze: generate the reviewed panel, one verified type anchor per species, five non-type isolates per species, explicit taxonomy and FASTA mapping. Do not silently drop species or change accession versions. If the target cannot be met, report a revised denominator as a separate approved design.
4. 04_pairs: generate same-species (SS) and same-genus/different-species (SGDS) intended pairs. Include type/non-type and non-type/non-type strata, and type/type baseline if desired. Retain pair IDs and reference taxonomy independently of observed scores.
5. 05_methods: run original method scripts and commands for Mash, FastANI, FastAAI and RNAmmer/VSEARCH. Confirm historical discrepancies and real-genome smoke tests before production.
6. 06_statistics: reconcile intended and observed pairs and reuse the existing statistical scripts/standard scikit-learn methods; no new bespoke ROC implementation.
7. 07_reproducibility: tests, checksums, decision log, software versions, full commands and provenance. Record SLURM resource usage, failures and output coverage.

## Current limitations
The exact Cimarron selector (select.py and its backup), source metadata and expanded results were not accessible during authoring. Job 56627 summary records 2,241 eligible species, 408,059 candidate rows, 2,500 primary and 445 reserve accessions, 30,456 exact current original accessions out of 30,495. These are preliminary metadata-derived values, not verified biological counts. Job 60061 is not certified by this repository. Read the selection audit before reuse. The original selector must be archived from Cimarron; do not replace it with a guessed implementation.

The repository is public. Do not commit credentials, private sample metadata, ACLs, large genome files or unreviewed data. Keep working data on the shared HPC workspace and publish only approved code/data.
