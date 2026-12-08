# Statistics and recovery

Never use Mash output to define the intended pair universe. The original prepare_inputs.py has hard-coded counts (30,495, 16,402 and 1,754,127) and must not be run unchanged for this panel.

First ensure every group/method completed successfully; failed jobs are reruns, not biological non-recovery. Normalize only actual native output tables using normalize_scores.py. Supply exact output files from completed jobs and actual FastAAI raw-Jaccard header names, not the estimated AAI column. Preserve native output files and logs. Explicitly choose and document FastANI direction (canonical uses the lexical query direction if available and reverse otherwise; first retains the first observed hit in sorted input-file order). Compare with historical orientation on real pairs; report sensitivity to orientation. The current VSEARCH mode uses representative sequences; validate all-copy historical comparisons separately if needed.

```bash
python3 non_type_analysis/06_statistics/normalize_scores.py --help
python3 non_type_analysis/06_statistics/prepare_core.py --help
```

Prepare separate core tables for type/non-type and non-type/non-type comparisons, plus all pairs if desired. With one type anchor per species, type/type comparisons contain no SS pairs and cannot yield a standalone ROC/PR estimate; use the original independent type-type dataset instead. The intended pairs are always the denominator for method recovery. Missing numeric values remain missing, not zeros. Mash distance 1 is valid numeric but has no detectable sketch similarity; separately report detectable-only sensitivity. FastANI alignment fraction is directional. Check whether original analysis excluded distance 1 from primary ROC and reproduce the agreed historical rule exactly.

Reuse original primary_roc_pr.py and common.py, including the original scikit-learn roc_auc_score, average_precision_score, roc_curve, precision_recall_curve and auc, in a new isolated workspace. Copy the original scripts and config, not the old data. The original config currently records 16S >=98.65, FastANI >=95, Mash <=0.05, no fixed FastAAI Jaccard cutoff. Verify these against the submitted manuscript and historical analysis (previous notes mention 96% ANI and 98.5% 16S). Do not silently change them or optimize thresholds on the external panel. If historical records conflict, report both as prespecified sensitivity analyses. Genus macro metrics and genus-blocked uncertainty are important because within-species/genus pairs are dependent. PR AUC and average precision differ, and depend on class prevalence; use matched sampling and report prevalence.

```bash
R=/absolute/path/to/pinned/benchmark_repo
S=/absolute/path/to/new_statistical_run
CORE=/absolute/path/to/prepared/binary_analysis_core.tsv
mkdir "$S"
mkdir -p "$S/scripts" "$S/config" "$S/inputs/derived"
cp "$R/scripts/statistical_analysis/final_species_discrimination/scripts/"{primary_roc_pr.py,common.py} "$S/scripts/"
cp "$R/scripts/statistical_analysis/final_species_discrimination/config/analysis_config.json" "$S/config/"
cp "$CORE" "$S/inputs/derived/"
python "$S/scripts/primary_roc_pr.py"
```

This is an NCBI-based core adapter; GTDB sensitivity requires a separately reviewed accession-level R232 taxonomy table and recomputed pair labels (same GTDB genus, same/different GTDB species) on the fixed intended universe. Report transitions and missingness. Do not use the original 30,495 GTDB master for non-type IDs. Do not claim that the GTDB, species-balanced bootstrap or combined manuscript analysis has run until results are inspected. A small/one-class stratum may not support ROC/PR; do not invent values.
