# Non-type genome external validation

External validation for the 30,495 type-material genome benchmark. The provisional panel selected in job 60078 contains 11,205 primary non-type genome candidates (five per species), 2,241 species, 546 genera and 22 phyla. An additional 2,019 candidates are reserves for same-species replacement only. The metadata-based panel passed structural checks; independent verification of biological strain identity, non-type status and taxonomy is still required.

## Workflow
1. [Selection](01_selection/README.md): use the exact successful selector and archived NCBI/GTDB R232 metadata.
2. [Metadata verification](02_metadata_verification/README.md): verify candidate identities, type status and quality; freeze the panel only after review.
3. [Panel freeze](03_freeze/README.md): reconcile approved primary/replacement genomes and verified original type anchors.
4. [Pair generation](04_pairs/README.md): define the intended same-species and same-genus/different-species comparison sets before generating scores.
5. [Methods](05_methods/README.md): use the original RNAmmer/VSEARCH, FastANI, Mash and FastAAI software and parameters. FastAAI uses --genomes and raw Jaccard similarity.
6. [Statistics](06_statistics/README.md): normalize observed scores, retain intended denominators and missingness, and reuse the original scikit-learn ROC/PR pipeline.

Do not select genomes using the evaluated similarity scores. Do not silently change accession versions, taxonomic labels or historical parameters. Include all eligible species in recovery analyses; ROC/PR requires both positive and negative pairs. Resolve the reference-panel design before production. Real-genome method pilots and external statistics are not yet certified.

## Reproducibility
The exact successful selector is 01_selection/select.py (SHA256 f3e6d4ed3f56936fcd15cd641fa8a6a8ec417bb2f42d8a4b68829d60c28e968c). Keep archived metadata, selection outputs, audit code/results, job logs, checksums, reviewer decisions and execution provenance in the HPC workspace. Operational audit materials from the successful selection are preserved in its pinned repository snapshot (commit 53f6aef378caae90aa3631a36e8bc118af14ebc7), not duplicated in the current repository tree. The original type-strain workflow is unchanged.
