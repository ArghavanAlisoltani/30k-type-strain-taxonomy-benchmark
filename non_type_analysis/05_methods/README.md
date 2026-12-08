# Run the four original methods

Use only a reviewed, frozen panel. Acquire exact nucleotide GCA versions using NCBI Datasets (or reuse validated type assemblies); preserve official accession/assembly reports and file checksums. If using predicted proteins for FastAAI, establish original annotation source, software/version and prediction parameters. Do not substitute GCF assemblies or newer versions silently. Stage one uncompressed assembly FASTA per accession, with verified mapping from the download manifest. Verify that every expected accession is present exactly once and no extras are staged.

Prepare FASTA mapping TSV with accession and fasta columns, absolute paths, and optional protein column if the confirmed FastAAI workflow uses FAA. Record sha256 checksums of FASTAs and source manifests independently. Stage each same-genus group with:
```bash
python3 non_type_analysis/05_methods/stage_group.py --ids /absolute/path/pairs/groups/g00001.txt --fasta-map /absolute/path/fasta_map.tsv --out /absolute/path/stage/g00001
```
Run methods on real pilot groups (include a multi-contig bacterial genome and archaeal genomes if available). Verify software versions, help, expected results, output IDs, elapsed time/memory, and equality to a historical real-pair subset. All group runs use the same membership. Use independent job directories; never reuse partial outputs. Use batch jobs or throttled SLURM arrays according to the site quota. Check storage and memory before launching every genus.

The method subdirectories contain shell runners. Submit with sbatch --wrap or execute within a SLURM allocation after activating the original environments. Set threads to SLURM_CPUS_PER_TASK. FastAAI input mode and VSEARCH mode are explicit mandatory choices because historical notes differ; obtain Benny/Ranabir confirmation. Group-wise results must be checked against the original full-panel execution on a real subset before use. If differences arise, retain the original strategy and document the discrepancy. Retain raw scores, logs, software versions and output checksums. Method failures are not biological non-recovery.
