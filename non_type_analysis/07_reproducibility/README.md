# Reproducibility and verification checklist

Record exact repository commit, Python and package versions, actual program versions, command lines, SLURM jobs and resource consumption, NCBI/GTDB metadata release dates, frozen input/output SHA256 checksums, lineage reviewer decisions and accession versions. Never overwrite original results.

Before production:
```bash
python3 -m compileall -q non_type_analysis
find non_type_analysis -name '*.sh' -print0 | xargs -0 -r -n1 bash -n
python3 -m unittest discover -s non_type_analysis/07_reproducibility/tests -v
```
Tests cover structural validation only; test fixtures are not scientific datasets or performance benchmarks. Perform real-genome pilot tests using the original software versions and real data, including comparing all four scores with the original pairwise outputs. Document differences in orientation, no-recovery, marker calls, output formats and parameters. Do not infer scientific agreement from code tests.

Keep code-only snapshots of the exact cluster selector and helper scripts in 01_selection/source after checking for credentials/private data. Preserve the original backup and a reviewed diff; do not edit code to make its historical output match. For the running shared job, use its frozen provenance copy rather than the current mutable cluster source. Large files and private evidence remain on the shared cluster space. The code in this directory was authored after job 60061 was submitted; it is not proof that job 60061 used it.
