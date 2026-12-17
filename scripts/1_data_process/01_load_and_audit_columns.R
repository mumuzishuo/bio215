#!/usr/bin/env Rscript
# ==============================================================================
# Stage 1 (Data Process) — 01_load_and_audit_columns.R
# Outputs:
#   - outputs/1_data_process/tables/table_s1_column_audit.csv
#   - outputs/1_data_process/tables/table_s2_ihc_concordance_raw.csv
#   - outputs/1_data_process/rds/01_clean_data.rds
#   - table_package_versions.csv (project root environment manifest)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tibble)
})
source(file.path(Sys.getenv("BIO215_ROOT", "."), "scripts", "0_utils", "00_config_and_utils.R"))

cat("[01] Loading METABRIC_RNA_Mutation.csv...\n")
raw_df <- fread(DATA_PATH, data.table = FALSE, check.names = FALSE)
cat(sprintf("     Dimensions: %d rows x %d columns\n", nrow(raw_df), ncol(raw_df)))

mut_cols      <- grep("_mut$", names(raw_df), value = TRUE)
first_mut_idx <- min(which(names(raw_df) %in% mut_cols))
clin_cols     <- names(raw_df)[1:31]
mrna_cols     <- names(raw_df)[32:(first_mut_idx - 1)]

stopifnot(length(clin_cols) == 31L, length(mrna_cols) == 489L, length(mut_cols) == 173L)
stopifnot(length(clin_cols) + length(mrna_cols) + length(mut_cols) == ncol(raw_df))

dup_ids      <- sum(duplicated(raw_df$patient_id))
na_target    <- sum(is.na(raw_df$er_status) | trimws(raw_df$er_status) == "")
na_mrna      <- sum(is.na(raw_df[, mrna_cols]))
non_num_mrna <- sum(!vapply(raw_df[, mrna_cols], is.numeric, logical(1)))
mrna_sds     <- apply(raw_df[, mrna_cols], 2, sd, na.rm = TRUE)
mrna_means   <- apply(raw_df[, mrna_cols], 2, mean, na.rm = TRUE)

cat(sprintf("     Dup IDs: %d | Missing er_status: %d | mRNA NAs: %d | Non-numeric mRNA: %d\n",
            dup_ids, na_target, na_mrna, non_num_mrna))
cat(sprintf("     [Data limitation] Upstream pre-standardized mRNA z-scores: mean in [%.4f, %.4f], SD in [%.4f, %.4f]\n",
            min(mrna_means), max(mrna_means), min(mrna_sds), max(mrna_sds)))

df <- raw_df %>%
  filter(!is.na(er_status), er_status %in% c("Positive", "Negative")) %>%
  mutate(
    er_ihc_clean = case_when(
      er_status_measured_by_ihc %in% c("Positve", "Positive") ~ "Positive",
      er_status_measured_by_ihc == "Negative" ~ "Negative",
      TRUE ~ NA_character_
    ),
    er_status_factor = factor(er_status, levels = c("Negative", "Positive")),
    y_bin = as.integer(er_status == "Positive")
  )

mut_bin_df <- as.data.frame(sapply(df[, mut_cols, drop = FALSE], function(x) {
  xc <- trimws(as.character(x))
  as.integer(!is.na(xc) & xc != "" & xc != "0")
}))
names(mut_bin_df) <- mut_cols

direct_leak   <- c("er_status_measured_by_ihc")
subtype_leak  <- c("3-gene_classifier_subtype", "pam50_+_claudin-low_subtype", "integrative_cluster")
tx_leak       <- c("hormone_therapy", "chemotherapy", "radio_therapy", "type_of_breast_surgery")
outcome_leak  <- c("overall_survival", "overall_survival_months", "death_from_cancer")
id_admin      <- c("patient_id", "cohort")
parallel_clin <- setdiff(clin_cols, c("er_status", direct_leak, subtype_leak, tx_leak, outcome_leak, id_admin))

audit_clin <- tibble(
  column_name = clin_cols,
  block = "Clinical",
  data_type = vapply(raw_df[, clin_cols], function(x) paste(class(x), collapse = "/"), character(1)),
  n_missing_or_blank = vapply(raw_df[, clin_cols], function(x) sum(is.na(x) | trimws(as.character(x)) == ""), integer(1)),
  pct_missing = round(100 * n_missing_or_blank / nrow(raw_df), 2),
  role_in_modeling = case_when(
    column_name == "er_status"       ~ "Target variable (Y)",
    column_name == "patient_id"      ~ "Excluded: Identifier",
    column_name == "cohort"          ~ "Excluded from X (internal cohort-held-out robustness only)",
    column_name %in% direct_leak     ~ "Excluded: Direct target leakage",
    column_name %in% subtype_leak    ~ "Excluded: Subtype proxy leakage",
    column_name %in% tx_leak         ~ "Excluded: Downstream treatment leakage",
    column_name %in% outcome_leak    ~ "Excluded: Future survival outcome leakage",
    column_name %in% parallel_clin   ~ "Excluded from X (Table 1 / post-hoc subgroup only)"
  ),
  rationale = case_when(
    column_name == "er_status"                 ~ "Primary binary endpoint (Positive = 1,459; Negative = 445)",
    column_name == "patient_id"                ~ "Unique patient ID; deduplication check only",
    column_name == "cohort"                    ~ "Internal METABRIC cohort index (1-5); used in full-pipeline cohort-held-out robustness",
    column_name == "er_status_measured_by_ihc" ~ "Direct IHC assay of ER; post-hoc orthogonal concordance only",
    column_name %in% subtype_leak              ~ "Molecular subtype definitions directly incorporate or reflect ER status",
    column_name == "hormone_therapy"           ~ "Endocrine therapy prescribed because of ER+ status (classic leakage)",
    column_name %in% setdiff(tx_leak, "hormone_therapy") ~ "Post-diagnosis clinical treatment decisions",
    column_name %in% outcome_leak              ~ "Post-diagnosis longitudinal survival endpoints",
    column_name %in% c("pr_status", "her2_status", "her2_status_measured_by_snp6") ~ "Parallel clinical receptor assay; excluded for pure transcriptomic panel",
    TRUE                                       ~ "Clinical pathology metadata; summarized in Table 1 and subgroup evaluation"
  )
)

audit_summary <- bind_rows(
  audit_clin,
  tibble(
    column_name = sprintf("%s ... %s (489 columns)", mrna_cols[1], mrna_cols[length(mrna_cols)]),
    block = "mRNA z-scores (pre-standardized)", data_type = "numeric",
    n_missing_or_blank = na_mrna, pct_missing = 0.0,
    role_in_modeling = "Primary candidate feature pool (X)",
    rationale = "Upstream cohort-wide z-scores (SD = 1.0003; data limitation noted; esr1/foxa1/pgr absent). All supervised steps restricted to training split."
  ),
  tibble(
    column_name = sprintf("%s ... %s (173 columns)", mut_cols[1], mut_cols[length(mut_cols)]),
    block = "Somatic mutations (*_mut)", data_type = "character (binarized 0/1)",
    n_missing_or_blank = sum(is.na(raw_df[, mut_cols])),
    pct_missing = round(100 * sum(is.na(raw_df[, mut_cols])) / (nrow(raw_df) * length(mut_cols)), 2),
    role_in_modeling = "Exploratory multi-omics ablation only",
    rationale = "Amino acid mutation strings binarized (wild-type '0' vs mutated '1')"
  )
)
fwrite(audit_summary, file.path(OUT_S1_TAB, "table_s1_column_audit.csv"))

ihc_tab <- as.data.frame(table(
  IHC = ifelse(is.na(df$er_ihc_clean), "Missing", df$er_ihc_clean),
  ER_status = df$er_status
))
fwrite(ihc_tab, file.path(OUT_S1_TAB, "table_s2_ihc_concordance_raw.csv"))

saveRDS(list(
  df = df, clin_cols = clin_cols, mrna_cols = mrna_cols,
  mut_cols = mut_cols, mut_bin_df = mut_bin_df
), file.path(OUT_S1_RDS, "01_clean_data.rds"))

used_pkgs <- c("data.table", "dplyr", "tidyr", "tibble", "ggplot2", "patchwork",
               "ggrepel", "scales", "glmnet", "ranger", "xgboost", "e1071",
               "nnet", "Boruta", "pROC", "precrec", "shapviz")
pkg_roles <- c(
  data.table = "Fast CSV I/O", dplyr = "Data manipulation", tidyr = "Data reshaping",
  tibble = "Tidy data frames", ggplot2 = "Publication graphics", patchwork = "Multi-panel composition",
  ggrepel = "Non-overlapping labels", scales = "Axis formatting",
  glmnet = "LASSO selection & Champion Elastic Net", ranger = "Random Forest benchmark",
  xgboost = "Gradient boosting & exact TreeSHAP", e1071 = "RBF SVM benchmark",
  nnet = "MLP neural network benchmark", Boruta = "All-relevant feature confirmation",
  pROC = "ROC curves, AUC & DeLong tests", precrec = "PRC curves & exact AUPRC",
  shapviz = "SHAP beeswarm, dependence & waterfall plots"
)
# Standalone data auditing should not require downstream modelling packages.
available <- installed.packages()
pkg_version <- function(p) {
  if (!p %in% rownames(available)) return(NA_character_)
  as.character(packageVersion(p))
}
pkg_source <- function(p) {
  if (!p %in% rownames(available)) return("Not installed")
  repo <- packageDescription(p, fields = "Repository")
  if (is.na(repo)) "Installed locally" else repo
}
table_package <- bind_rows(
  tibble(Package = "R (base runtime)", Version = paste(R.version$major, R.version$minor, sep = "."),
         Source = R.version$platform, Role = "Core statistical computing environment"),
  tibble(Package = used_pkgs, Version = vapply(used_pkgs, pkg_version, character(1)),
         Source = vapply(used_pkgs, pkg_source, character(1)), Role = unname(pkg_roles[used_pkgs]))
)
fwrite(table_package, file.path(WORK_DIR, "table_package_versions.csv"))

cat("[01] Saved outputs/1_data_process/{rds/01_clean_data.rds, tables/table_s1 & table_s2} & project/table_package_versions.csv\n")
