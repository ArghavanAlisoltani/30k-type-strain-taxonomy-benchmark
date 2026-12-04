# Genome comparison and taxonomy utilities

## Software

- Python 3.9+ (standard library only)
- FastANI 1.33 for the blockwise runner
- Mash 2.3 for triangular distance matrices

## 1. Check the taxonomy dictionary

Use an input `GenID={...}` dictionary with the frozen accession manifest. The 30,495-genome dataset excludes `GCA_041504555.1` and `GCA_041505935.1`.

```bash
python /absolute/path/to/repo/scripts/taxonomy/audit_dictionary.py \
  --dictionary /absolute/path/to/dictionary.py \
  --manifest /absolute/path/to/repo/data/gca_accessions_30495.txt \
  --reference-tsv /absolute/path/to/repo/data/final_clean_taxonomy_30495_UPDATED.tsv
```

The script reports accession and rank-label differences without writing files. Add `--export-tsv /absolute/path/to/new_taxonomy_subset.tsv` to write a new TSV limited to the frozen accession list. The output is a new file; the input reference TSV is unchanged.

## 2. FastANI in blocks

`fastani_run` accepts a genome directory, the FastANI executable, and an output directory. It enumerates `.fna`, `.fa`, `.fasta` and their gzipped forms and writes genome lists for `--ql` and `--rl`.

```bash
BATCH_SIZE=500 THREADS=16 FRAGLEN=3000 MINFRACTION=0.2 \
  bash /absolute/path/to/repo/scripts/fastani/fastani_run \
  /absolute/path/to/genomes \
  /absolute/path/to/fastANI \
  /absolute/path/to/fastani_results
```

Blocks run sequentially, with 16 FastANI threads per block. Set `EXTENDED_GLOB=1` to search subdirectories. The script compares block i against block j for j >= i, removes self hits and mirrored duplicates, and keeps the first observed result per pair. Query and reference identifiers remain associated with their original directional fragment counts.

Outputs: `lists/`, `blocks/`, `logs/`, and `fastani_all_pairs.tsv` (header: `genome_a`, `genome_b`, `ani`, `fragments_mapped`, `total_fragments`). Genome_a is the query. Alignment fraction is `fragments_mapped / total_fragments`. An empty result after successful execution indicates no reported comparison. A nonzero exit stops execution. Resume only with unchanged inputs and parameters; use a new output directory for a changed run.

## 3. Mash triangular matrix to pairs

For lower-triangular relaxed-PHYLIP output (without `-E`):

```bash
mash triangle -p 16 /absolute/path/to/genomes.msh > /absolute/path/to/mash_triangle.txt
bash /absolute/path/to/repo/scripts/mash/matrix2list.awk /absolute/path/to/mash_triangle.txt
```

The first line must contain the genome count, followed by rows containing an ID and distances to preceding genomes. IDs must not contain whitespace. Output: `mash_triangle.txt.pairs`, three tab-separated columns (genome1, genome2, distance), no header.

For `mash triangle -E` or `mash dist` edge-list output, do not run `matrix2list.awk`. Retain columns 1–3 for the downstream distance table after selecting the intended pairs.

See [`30K_FastANI_Mash_FastAAI_Commands.md`](30K_FastANI_Mash_FastAAI_Commands.md) for the method commands.

## 4. Tests

```bash
python -m unittest discover -s /absolute/path/to/repo/tests -p 'test_score_generation.py' -v
```

Tests cover shell syntax, triangular matrix conversion, pair orientation and accession filtering.
