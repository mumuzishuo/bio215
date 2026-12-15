#!/usr/bin/env Rscript
# ==============================================================================
# Stage 4 (Test Evaluation & Robustness) — 16_ihc_concordance_and_subgroups.R
# Outputs -> outputs/4_test_eval_and_robustness/:
#   - tables/test_set_predictions_detailed.csv
#   - tables/table_s3_misclassified_test_cases.csv
#   - tables/table_subgroup_test_performance.csv
#   - rds/16_ihc_subgroups.rds
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tibble)
  library(pROC)
  library(precrec)
})
source(file.path(Sys.getenv("BIO215_ROOT", "."), "scripts", "0_utils", "00_config_and_utils.R"))

cat("[16] Evaluating orthogonal clinical IHC concordance & post-hoc subgroups...\n")
d1  <- readRDS(file.path(OUT_S1_RDS, "01_clean_data.rds"))
d3  <- readRDS(file.path(OUT_S1_RDS, "03_split_and_folds.rds"))
d12 <- readRDS(file.path(OUT_S4_RDS, "12_final_models_eval.rds"))

thr_oof <- d12$thr_oof
te_meta <- d1$df[d3$test_idx, c("patient_id", "cohort", "age_at_diagnosis", "er_status", "er_ihc_clean",
                                "pam50_+_claudin-low_subtype", "pr_status", "her2_status",
                                "neoplasm_histologic_grade", "tumor_stage", "hormone_therapy")] %>%
  mutate(
    prob_pos = d12$test_probs$champ,
    pred_oof = ifelse(prob_pos >= thr_oof, "Positive", "Negative"),
    pred_050 = ifelse(prob_pos >= 0.50,    "Positive", "Negative"),
    correct_oof = pred_oof == er_status,
    outcome_type = case_when(
      er_status == "Positive" & pred_oof == "Positive" ~ "TP",
      er_status == "Negative" & pred_oof == "Negative" ~ "TN",
      er_status == "Negative" & pred_oof == "Positive" ~ "FP",
      er_status == "Positive" & pred_oof == "Negative" ~ "FN"
    )
  )
fwrite(te_meta, file.path(OUT_S4_TAB, "test_set_predictions_detailed.csv"))

ihc_ok      <- te_meta %>% filter(!is.na(er_ihc_clean))
m_ihc       <- calc_all_metrics(as.integer(ihc_ok$er_ihc_clean == "Positive"), ihc_ok$prob_pos, thr_oof)
cur_ihc_agr <- mean(ihc_ok$er_status == ihc_ok$er_ihc_clean)
mis_te      <- te_meta %>% filter(!correct_oof) %>% arrange(outcome_type, desc(prob_pos))
n_err_ihc   <- sum(!is.na(mis_te$er_ihc_clean) & mis_te$pred_oof == mis_te$er_ihc_clean)
fwrite(mis_te, file.path(OUT_S4_TAB, "table_s3_misclassified_test_cases.csv"))

te_sub <- te_meta %>% mutate(
  age_grp   = case_when(age_at_diagnosis < 50 ~ "<50 yr", age_at_diagnosis <= 65 ~ "50-65 yr", TRUE ~ ">65 yr"),
  stage_grp = case_when(is.na(tumor_stage) ~ "Missing", tumor_stage <= 1 ~ "Stage 0-I",
                        tumor_stage == 2 ~ "Stage II", TRUE ~ "Stage III-IV"),
  grade_grp = ifelse(is.na(neoplasm_histologic_grade), "Missing", paste0("Grade ", neoplasm_histologic_grade)),
  pam50_grp = `pam50_+_claudin-low_subtype`
)

eval_subgroup <- function(dat, col_nm, grp_label) {
  dat %>% group_by(Level = .data[[col_nm]]) %>%
    summarise(Subgroup = grp_label, n = n(),
              n_pos = sum(er_status == "Positive"), n_neg = sum(er_status == "Negative"),
              accuracy = mean(pred_oof == er_status),
              auroc = ifelse(n_pos >= 2 & n_neg >= 2, calc_auroc(as.integer(er_status == "Positive"), prob_pos), NA_real_),
              brier = mean((prob_pos - as.integer(er_status == "Positive"))^2), .groups = "drop") %>%
    select(Subgroup, Level, everything())
}

sub_tbl <- bind_rows(
  eval_subgroup(te_sub, "pam50_grp",   "PAM50 Subtype"),
  eval_subgroup(te_sub, "grade_grp",   "Histologic Grade"),
  eval_subgroup(te_sub, "stage_grp",   "Tumor Stage"),
  eval_subgroup(te_sub, "age_grp",     "Age at Diagnosis"),
  eval_subgroup(te_sub, "her2_status", "HER2 Status"),
  eval_subgroup(te_sub, "pr_status",   "PR Status")
)
fwrite(sub_tbl, file.path(OUT_S4_TAB, "table_subgroup_test_performance.csv"))
saveRDS(list(te_meta = te_meta, mis_te = mis_te, sub_tbl = sub_tbl,
             ihc_metrics = m_ihc, cur_ihc_agreement = cur_ihc_agr),
        file.path(OUT_S4_RDS, "16_ihc_subgroups.rds"))

cat(sprintf("[16] vs Clinical IHC (n=%d): AUROC = %.4f, Acc = %.2f%% | %d/%d test 'errors' match clinical IHC\n",
            nrow(ihc_ok), m_ihc["auroc"], 100 * m_ihc["accuracy"], n_err_ihc, nrow(mis_te)))
