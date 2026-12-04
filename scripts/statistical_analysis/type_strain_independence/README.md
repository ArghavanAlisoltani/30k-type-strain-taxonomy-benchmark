# Type-strain independence audit

1. Extract the self-contained type_strain_independence_pipeline.zip. Its type_strain_audit directory contains the frozen inputs, evidence, expected results, SHA256SUMS and copies of the four scripts here.
2. From that directory, use Python 3.12 and install the packages in requirements.txt. Run `python reproduce.py`. Use `--output /absolute/path/to/new_results` to choose a fresh results directory.
3. reproduce.py verifies input hashes, runs check_curation.py to check the targeted decisions, regenerates the registry evidence, then calls audit.py to enumerate pairs and calculate performance. verify.sql checks the NCBI results for five scenarios. Outputs are the pair master, performance.tsv, estimates.json and verification.log.

The original comparator is ../final_species_discrimination/scripts/primary_roc_pr.py with its common.py and analysis_config.json. Both analyses use sklearn.metrics.roc_auc_score for pooled ROC AUC and average_precision_score for AP, after requiring eligible genera to have both classes. For Mash, match the numeric or detectable-only population before comparing results. The original script also reports trapezoidal PR AUC separately. The audit reports paired delete-one-genus intervals for changes between scenarios.
