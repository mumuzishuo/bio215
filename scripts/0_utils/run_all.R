#!/usr/bin/env Rscript
# ==============================================================================
# run_all.R
# Master Pipeline Runner — Executes All 20 Modular Scripts Across 5 Stages
# Usage from the repository root: Rscript scripts/0_utils/run_all.R --check
# Pass --run only in a working copy. Stages overwrite outputs and the version table.

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
root <- if (length(script_arg)) {
  # Rscript on Unix may escape spaces in --file as ~+~.
  from_cli <- sub("^--file=", "", script_arg[[1L]])
  if (!file.exists(from_cli)) from_cli <- gsub("~+~", " ", from_cli, fixed = TRUE)
  dirname(dirname(dirname(normalizePath(from_cli, mustWork = TRUE))))
} else normalizePath(Sys.getenv("BIO215_ROOT", "."), mustWork = TRUE)
script_root <- file.path(root, "scripts")
scripts <- c(
  # Stage 1: Data Processing, Audit, Splitting & Workflow Diagram
  "1_data_process/01_load_and_audit_columns.R",
  "1_data_process/02_clinical_baseline_table1.R",
  "1_data_process/03_stratified_split_and_cv.R",
  "1_data_process/04_train_differential_expression.R",
  "1_data_process/05_plot_fig1_workflow.R",
  # Stage 2: Feature Selection & Nested Panel-Size Selection
  "2_feature_selection/06_consensus_feature_selection.R",
  "2_feature_selection/07_nested_cv_panel_size.R",
  "2_feature_selection/08_plot_fig2_data_and_fs.R",
  # Stage 3: Model Training, Tuning, CV Benchmarks & Threshold Selection
  "3_model_training_and_cv/09_hyperparameter_tuning.R",
  "3_model_training_and_cv/10_nested_and_dev_cv_benchmark.R",
  "3_model_training_and_cv/11_imbalance_and_threshold_opt.R",
  # Stage 4: Independent Test Set Evaluation, Ablations, Cohort & IHC Checks
  "4_test_eval_and_robustness/12_final_train_and_test_eval.R",
  "4_test_eval_and_robustness/13_plot_fig3_benchmark_and_test.R",
  "4_test_eval_and_robustness/14_ablation_studies.R",
  "4_test_eval_and_robustness/15_internal_cohort_heldout.R",
  "4_test_eval_and_robustness/16_ihc_concordance_and_subgroups.R",
  "4_test_eval_and_robustness/17_plot_fig4_ablations_cohort_ihc.R",
  # Stage 5: Mechanistic Interpretability (Permutation & Dual Exact SHAP)
  "5_model_interpretation/18_permutation_and_shap.R",
  "5_model_interpretation/19_plot_fig5_shap_global.R",
  "5_model_interpretation/20_plot_fig6_shap_dependence_cases.R"
)

mode <- commandArgs(trailingOnly = TRUE)
if (!length(mode)) mode <- "--check"
if (length(mode) != 1L || !mode %in% c("--check", "--run")) stop("Use --check or --run.")
stopifnot(length(scripts) == 20L, !anyDuplicated(scripts),
          file.exists(file.path(root, "data", "METABRIC_RNA_Mutation.csv")))
for (file in c("0_utils/00_config_and_utils.R", scripts)) {
  invisible(parse(file.path(script_root, file)))
}
versions <- read.csv(file.path(root, "table4_package_versions.csv"), stringsAsFactors = FALSE)
packages <- setdiff(versions$Package, "R (base runtime)")
missing <- setdiff(packages, rownames(installed.packages()))
message("Paths and syntax verified for 20 scripts and shared configuration.")
if (length(missing)) message("Missing training packages: ", paste(missing, collapse = ", "))
if (mode == "--check") {
  message("Check only. No training or archived results changed.")
} else {
  if (length(missing)) stop("Install missing packages before training.")
  Sys.setenv(BIO215_ROOT = root)
  t0_all <- proc.time()
  cat("======================================================================\n")
  cat("  BIO215 METABRIC ER Status 5-Stage Modular Pipeline (20 Scripts)\n")
  cat("======================================================================\n")

  for (sc in scripts) {
    cat(sprintf("\n>>> Running %s ...\n", sc))
    t0 <- proc.time()
    status <- system2(file.path(R.home("bin"), "Rscript"), args = c("--vanilla", shQuote(file.path(script_root, sc))))
    elapsed <- (proc.time() - t0)["elapsed"]
    if (status != 0L) {
      stop(sprintf("FAILED at %s (exit code %d) after %.1fs", sc, status, elapsed))
    }
    cat(sprintf("<<< Completed %s in %.1fs\n", sc, elapsed))
  }

  cat("\n======================================================================\n")
  cat(sprintf("  ALL 20 MODULAR SCRIPTS COMPLETED SUCCESSFULLY in %.1fs!\n",
              (proc.time() - t0_all)["elapsed"]))
  cat("======================================================================\n")
}
