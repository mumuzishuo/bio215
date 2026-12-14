# METABRIC ER model and analysis archive

[Project home](../README.md) · [中文建模指南](../METABRIC_ER_Model_Build_Guide.md) · [Scoring guide](USER_GUIDE.md)

The BIO215 analysis predicts curated ER status from mRNA measurements. The analysis archive contains the original model-development outputs. You can use the [R package or Shiny app](../downloads/README.md) without rerunning the training pipeline.

## Follow the evidence

| Question | Files |
| --- | --- |
| Which data and scripts were used? | [Source table](../data/METABRIC_RNA_Mutation.csv) · [Scripts](../scripts/) · [Package versions](../table4_package_versions.csv) |
| How did competing models perform? | [Test metrics](../outputs/4_test_eval_and_robustness/tables/table3_test_evaluation_all_models.csv) · [Benchmark figure](../outputs/4_test_eval_and_robustness/figures/fig3_model_benchmark_evaluation.pdf) |
| Which patients were misclassified? | [Test predictions](../outputs/4_test_eval_and_robustness/tables/test_set_predictions_detailed.csv) · [Error cases](../outputs/4_test_eval_and_robustness/tables/table_s3_misclassified_test_cases.csv) |
| Which genes influenced predictions? | [Attribution figure](../outputs/5_model_interpretation/figures/fig5_shap_global_and_concordance.pdf) · [Interpretation files](../outputs/5_model_interpretation/) |

## Reproduce the homepage counts

Run this in R from the repository root. The score plot uses horizontal position for the ER-positive score and vertical jitter to separate overlapping observations. The table compares curated labels with calls at the fixed threshold.

```r
test <- read.csv("outputs/4_test_eval_and_robustness/tables/test_set_predictions_detailed.csv")
call <- ifelse(test$prob_pos >= 0.545, "Positive", "Negative")
stopifnot(nrow(test) == 381L, all(call == test$pred_oof))
table(observed = test$er_status, predicted = call)
mean(call == test$er_status)
```

## Key Results at a Glance

| Evaluation Tier | Metric | Value | Notes |
| :--- | :--- | :--- | :--- |
| **Champion Model** | Algorithm | **Elastic Net (`Top-15 + 7 FE`)** | `alpha = 0.1`, `lambda.min = 0.002676`, training OOF threshold `0.545` |
| **Held-Out Test Set (`n = 381`)** *(Primary Final Evaluation)* | **AUROC** | **0.9942** (95% CI: `0.9868–0.9989`) | 2,000 stratified bootstrap replicates |
| | **AUPRC (ER+ / ER−)** | **0.9984 / 0.9677** | Class prevalence baselines: `0.766` / `0.234` |
| | **Accuracy / Balanced Acc** | **96.85% (369/381) / 97.16%** | Sens `96.6%` (`282/292`), Spec `97.8%` (`87/89`), Macro-F1 `0.9573` |
| | **Brier Score** | **0.0224** | Unweighted probabilities; assess calibration separately from overall probability error |
| **Fixed-Panel Nested 5-Fold CV** *(Hyperparameter Tuning Check)* | **AUROC (±SD)** | **0.9917 ± 0.0029** | Inner 3-fold hyperparameter re-tuning after fixing full-training Top-15 (not a full-pipeline unbiased estimate; see Methodological Boundaries) |
| **Internal Cohort-Held-Out** *(METABRIC Cohorts 1–5)* | **Strict Full-Pipeline AUROC** | **0.9884–0.9964** | 4-method gene re-selection + FE + `alpha` + OOF thr inside 4 cohorts (`12–15/15` gene overlap) |
| **Clinical IHC Concordance** (`n = 377`) | **AUROC / Accuracy** | **0.9613 / 94.16%** | Curated-label vs. IHC agreement is `94.69%`, a descriptive reference; `5/12` test discrepancies match IHC |
| **Cross-Model Attribution Concordance** | **Spearman ρ** | **0.950 (`p < 1e-7`)** | Linear-component gene attributions vs. XGBoost TreeSHAP; interaction and panel-SD terms remain separate |

---

## Rerun the analysis

The archived scripts use the original author's absolute paths. Work in a fresh copy so the archived outputs remain available for comparison. Before running the [master script](../scripts/0_utils/run_all.R), install the analysis dependencies from the [version record](../table4_package_versions.csv). In the [shared configuration](../scripts/0_utils/00_config_and_utils.R), point both `PROJ_DIR` and `WORK_DIR` at the repository root for this checkout. Set `script_root` in the runner to the local scripts directory and adapt absolute `source()` calls in the numbered scripts. Check paths before launching the 20 scripts in sequence.

The [archive](../outputs/) includes intermediate RDS objects. Check the corresponding stage below before rerunning individual scripts. Model training and the end-to-end runner were outside this documentation check.

## Stage-by-Stage Script, Table & Figure Manifest

### Stage 1: `1_data_process/` — Data Audit, Baseline Characteristics & Stratified Splitting
| Script | Tracked Tables (`outputs/1_data_process/tables/`) | Tracked Figures (`outputs/1_data_process/figures/`) |
| :--- | :--- | :--- |
| `01_load_and_audit_columns.R` | `table_s1_column_audit.csv`<br>`table_s2_ihc_concordance_raw.csv`<br>*(Also writes `table4_package_versions.csv` at project root)* | — |
| `02_clinical_baseline_table1.R` | `table1_clinical_baseline.csv` | — |
| `03_stratified_split_and_cv.R` | *(Writes `outputs/1_data_process/rds/03_split_and_folds.rds`)* | — |
| `04_train_differential_expression.R` | `table_train_de_genes.csv` | — |
| `05_plot_fig1_workflow.R` | — | `fig1_workflow_diagram.{png,pdf}` |

### Stage 2: `2_feature_selection/` — 4-Method Consensus Selection & Nested Panel-Size Selection
| Script | Tracked Tables (`outputs/2_feature_selection/tables/`) | Tracked Figures (`outputs/2_feature_selection/figures/`) |
| :--- | :--- | :--- |
| `06_consensus_feature_selection.R` | `table_feature_selection_consensus.csv` | — |
| `07_nested_cv_panel_size.R` | `table_nested_cv_panel_size.csv`<br>`table_nested_cv_panel_size_raw.csv` | — |
| `08_plot_fig2_data_and_fs.R` | — | `fig2_data_and_feature_selection.{png,pdf}` *(Cohort distribution, DE volcano, 4-method rank heatmap, nested CV panel-size curve)* |

### Stage 3: `3_model_training_and_cv/` — Tuning, Training-Set CV Benchmarks & Threshold Selection
| Script | Tracked Tables (`outputs/3_model_training_and_cv/tables/`) | Tracked Figures |
| :--- | :--- | :--- |
| `09_hyperparameter_tuning.R` | `tune_glmnet.csv`, `tune_ranger.csv`, `tune_xgboost.csv`, `tune_svm.csv`, `tune_mlp.csv` | — |
| `10_nested_and_dev_cv_benchmark.R` | `table_nested_cv_model_benchmark.csv`<br>`table_nested_cv_model_benchmark_raw.csv`<br>`table_cv_benchmark_summary.csv`<br>`table_cv_benchmark_raw15_folds.csv` | — |
| `11_imbalance_and_threshold_opt.R` | `table_cv_imbalance_comparison.csv`<br>`table_oof_threshold_optimization.csv` | — |

### Stage 4: `4_test_eval_and_robustness/` — Locked Test Set, Exploratory Ablations, Cohort Holdout & Clinical IHC
| Script | Tracked Tables (`outputs/4_test_eval_and_robustness/tables/`) | Tracked Figures (`outputs/4_test_eval_and_robustness/figures/`) |
| :--- | :--- | :--- |
| `12_final_train_and_test_eval.R` | `table3_test_evaluation_all_models.csv`<br>`table_champion_enet_coefficients.csv` | — |
| `13_plot_fig3_benchmark_and_test.R` | — | `fig3_model_benchmark_evaluation.{png,pdf}` *(Dev/fixed-panel nested CV, test ROC, ER+/ER− PRC, confusion matrix, calibration)* |
| `14_ablation_studies.R` | `table_ablation_study.csv` | — |
| `15_internal_cohort_heldout.R` | `table_loco_cohort_validation.csv` | — |
| `16_ihc_concordance_and_subgroups.R` | `test_set_predictions_detailed.csv`<br>`table_s3_misclassified_test_cases.csv`<br>`table_subgroup_test_performance.csv` | — |
| `17_plot_fig4_ablations_cohort_ihc.R` | — | `fig4_ablations_loco_subgroups.{png,pdf}` *(Exploratory ablations, internal cohort-held-out, clinical subgroups, IHC concordance)* |

### Stage 5: `5_model_interpretation/` — Permutation Importance & Model Attributions
| Script | Tracked Tables (`outputs/5_model_interpretation/tables/`) | Tracked Figures (`outputs/5_model_interpretation/figures/`) |
| :--- | :--- | :--- |
| `18_permutation_and_shap.R` | `table2_top15_gene_annotations.csv`<br>`table_permutation_importance_raw15.csv`<br>`table_shap_champion_22features.csv`<br>`table_shap_xgboost_raw15.csv`<br>`table_shap_case_studies.csv` | — |
| `19_plot_fig5_shap_global.R` | — | `fig5_shap_global_and_concordance.{png,pdf}` *(Permutation importance, linear SHAP & TreeSHAP beeswarms, cross-model concordance)* |
| `20_plot_fig6_shap_dependence_cases.R` | — | `fig6_shap_dependence_and_cases.{png,pdf}` *(4 TreeSHAP dependence curves & 4 individual linear SHAP waterfall cases)* |

---

## Methodological Boundaries & Quality Safeguards

1. **Supervised Anti-Leakage & Pre-Standardization Disclosure**: All supervised/label-dependent steps (differential expression, 4-method consensus selection, FE module direction fitting, hyperparameter search, OOF threshold selection) are strictly confined to the 80% training split (`n = 1,523`) or inner training folds. As an explicit data limitation, the 489 mRNA columns in Kaggle/cBioPortal `METABRIC_RNA_Mutation.csv` are upstream cohort-wide z-scores (`mean = 0.0000`, `SD = 1.0003`); anti-leakage guarantees apply strictly to supervised/label-related steps.
2. **Scope of Training-Set CV Benchmarks & OOF Threshold Selection**:
   * **Panel-size nested CV (`07`)**: Re-ranks all 489 genes strictly inside each outer 4/5 training fold to justify `K = 15`.
   * **Fixed-panel nested 5-fold CV (`10`, Part A)**: Re-tunes model hyperparameters via inner 3-fold CV inside each outer fold (avoiding `Rep1` tuning-fold reuse), **after fixing the full-training-set Top-15 panel from `06`**. Because outer validation samples participated in `06` gene selection, these numbers evaluate hyperparameter tuning conditional on the fixed Top-15 panel rather than providing an unbiased estimate of the full gene-selection-to-modeling pipeline.
   * **Development 5×3 CV (`10`, Part B) & OOF threshold (`11`)**: `09` tunes hyperparameters on `Rep1`, `10` Part B includes `Rep1` in the 5×3 CV summary, and `11` selects threshold `0.545` (Max Macro-F1) from those same OOF predictions. Therefore, `0.545` is a training-set development choice, and its in-training OOF metrics (e.g., OOF Macro-F1) are **not** independent threshold performance estimates. The **locked 20% independent test set (`n = 381`)** remains the primary final evaluation benchmark for both model discrimination and the locked `0.545` cutoff.
3. **Exploratory Post-Hoc Ablations**: Script `14` evaluates 10 ablation variants on the test set without altering champion selection and reports both nominal and multiplicity-adjusted (**BH-FDR** and **Holm-Bonferroni**) DeLong p-values; post-hoc differences are interpreted as exploratory signals.
4. **Internal Cohort-Held-Out Robustness**: Script `15` evaluates METABRIC internal cohorts 1–5 by re-running the full 4-method selection + FE + `alpha` tuning + OOF threshold pipeline inside the 4 non-held-out cohorts (alongside an optimistic fixed-panel reference). This is framed strictly as **internal cohort-held-out robustness**, not independent external hospital validation.
5. **Attribution Scope**: Script `18` computes exact additive log-odds contributions in the 22-feature representation, using the training feature means as background. The SHAP interpretation uses an interventional, marginal-background convention; additivity alone does not establish conditional SHAP for correlated genes. The 15-gene comparison redistributes linear engineered components, while the `ar * erbb2` interaction and panel standard deviation remain separate. These are model explanations and do not establish a biological mechanism.
6. **PR-AUC Interval Definition**: Point estimates use `precrec::evalmod()`; the current bootstrap helper uses a different, custom trapezoidal PR implementation. Align these estimators and their treatment of ties before final reporting. Published intervals have not been recomputed in this review.

## Dataset Source

The file is distributed as [Breast Cancer Gene Expression Profiles (METABRIC) on Kaggle](https://www.kaggle.com/datasets/raghadalharbi/breast-cancer-gene-expression-profiles-metabric).
The exact uploaded CSV matches the MD5 of the
[author-deposited Zenodo v1](https://zenodo.org/records/4768794).
Use this verified version for the frozen model. The database module must provide the
entire source dataset, including columns excluded from model fitting.

