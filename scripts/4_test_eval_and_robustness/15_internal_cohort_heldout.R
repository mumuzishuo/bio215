#!/usr/bin/env Rscript
# ==============================================================================
# Stage 4 (Test Evaluation & Robustness) — 15_internal_cohort_heldout.R
# Internal METABRIC Cohort-Held-Out Robustness Analysis (Cohorts 1-5)
#   Mode 1 (Primary): Full-pipeline strict holdout (4-method selection + FE +
#                     inner 5-fold alpha tuning + inner OOF threshold)
#   Mode 2 (Secondary): Optimistic fixed-panel reference (pooled-train Top-15)
# Outputs -> outputs/4_test_eval_and_robustness/{tables/table_loco_cohort_validation.csv,
#                                                rds/15_cohort_heldout.rds}
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tibble)
  library(glmnet)
  library(ranger)
  library(xgboost)
  library(pROC)
  library(precrec)
})
source(file.path(Sys.getenv("BIO215_ROOT", "."), "scripts", "0_utils", "00_config_and_utils.R"))

cat("[15] Running Internal METABRIC Cohort-Held-Out Robustness Analysis (Cohorts 1-5)...\n")
d1  <- readRDS(file.path(OUT_S1_RDS, "01_clean_data.rds"))
d12 <- readRDS(file.path(OUT_S4_RDS, "12_final_models_eval.rds"))

df <- d1$df; mrna_cols <- d1$mrna_cols
top15_genes <- d12$top15_genes; thr_oof <- d12$thr_oof
alpha_grid  <- c(0, 0.1, 0.25, 0.5, 0.75, 1.0)
thr_grid    <- seq(0.20, 0.85, by = 0.005)

loco_rows <- bind_rows(lapply(sort(unique(df$cohort)), function(ch) {
  cat(sprintf("     Cohort %d held out (full 4-method selection + alpha tuning + OOF threshold)...\n", ch))
  itr <- which(df$cohort != ch); ite <- which(df$cohort == ch)
  yt  <- df$y_bin[itr]; ye <- df$y_bin[ite]
  Xa_t <- as.matrix(df[itr, mrna_cols]); Xa_e <- as.matrix(df[ite, mrna_cols])

  rk_c  <- rank_genes_4methods_shared(Xa_t, yt, seed = 12000L + ch, rf_trees = 400L, xgb_rounds = 120L)
  sel_c <- rk_c$gene[order(-rk_c$mrr)[seq_len(K_FINAL)]]
  n_ov  <- length(intersect(sel_c, top15_genes))

  in_fids <- make_stratified_folds_vec(yt, v = 5L, seed = 12100L + ch)
  alpha_aucs <- numeric(length(alpha_grid)); alpha_lls <- numeric(length(alpha_grid))
  alpha_oofs <- vector("list", length(alpha_grid))

  for (ai in seq_along(alpha_grid)) {
    a <- alpha_grid[ai]; oof_p <- numeric(length(yt))
    for (f in 1:5) {
      f_tr <- which(in_fids != f); f_va <- which(in_fids == f)
      fp_f <- fit_fe_params(Xa_t[f_tr, sel_c, drop = FALSE], yt[f_tr])
      set.seed(12200L + ch * 100 + ai * 10 + f)
      gf_f <- cv.glmnet(apply_fe(Xa_t[f_tr, sel_c, drop = FALSE], fp_f), yt[f_tr],
                        family = "binomial", alpha = a, type.measure = "deviance", nfolds = 5)
      oof_p[f_va] <- as.numeric(predict(gf_f, newx = apply_fe(Xa_t[f_va, sel_c, drop = FALSE], fp_f),
                                        s = "lambda.min", type = "response"))
    }
    alpha_aucs[ai] <- calc_auroc(yt, oof_p); alpha_lls[ai] <- calc_logloss(yt, oof_p); alpha_oofs[[ai]] <- oof_p
  }
  best_ai <- order(-alpha_aucs, alpha_lls)[1]
  best_a  <- alpha_grid[best_ai]
  best_th <- thr_grid[which.max(sapply(thr_grid, function(th) calc_metrics_at_thr(yt, alpha_oofs[[best_ai]], th)$macro_f1))]

  fp_c <- fit_fe_params(Xa_t[, sel_c, drop = FALSE], yt)
  set.seed(12500L + ch)
  gf_c <- cv.glmnet(apply_fe(Xa_t[, sel_c, drop = FALSE], fp_c), yt, family = "binomial", alpha = best_a, type.measure = "deviance", nfolds = 10)
  pe_c <- as.numeric(predict(gf_c, newx = apply_fe(Xa_e[, sel_c, drop = FALSE], fp_c), s = "lambda.min", type = "response"))
  m_strict <- calc_all_metrics(ye, pe_c, best_th)

  Xt_f <- as.matrix(df[itr, top15_genes]); Xe_f <- as.matrix(df[ite, top15_genes])
  fp_f <- fit_fe_params(Xt_f, yt)
  set.seed(GLOBAL_SEED + ch)
  gf_f <- cv.glmnet(apply_fe(Xt_f, fp_f), yt, family = "binomial", alpha = 0.1, type.measure = "deviance", nfolds = 10)
  m_fix <- calc_all_metrics(ye, as.numeric(predict(gf_f, newx = apply_fe(Xe_f, fp_f), s = "lambda.min", type = "response")), thr_oof)

  bind_rows(
    tibble(cohort = paste0("Cohort ", ch), mode = "Full-Pipeline Strict Cohort-Held-Out (Primary)",
           n_test = length(ite), n_pos = sum(ye == 1L), n_neg = sum(ye == 0L),
           overlap_with_main15 = n_ov, chosen_alpha = best_a, chosen_thr = best_th,
           auroc = m_strict["auroc"], auprc_pos = m_strict["auprc_pos"], auprc_neg = m_strict["auprc_neg"],
           accuracy = m_strict["accuracy"], bal_accuracy = m_strict["bal_accuracy"],
           macro_f1 = m_strict["macro_f1"], brier = m_strict["brier"]),
    tibble(cohort = paste0("Cohort ", ch), mode = "Fixed-Panel Reference (Optimistic: pooled-train Top-15)",
           n_test = length(ite), n_pos = sum(ye == 1L), n_neg = sum(ye == 0L),
           overlap_with_main15 = K_FINAL, chosen_alpha = 0.1, chosen_thr = thr_oof,
           auroc = m_fix["auroc"], auprc_pos = m_fix["auprc_pos"], auprc_neg = m_fix["auprc_neg"],
           accuracy = m_fix["accuracy"], bal_accuracy = m_fix["bal_accuracy"],
           macro_f1 = m_fix["macro_f1"], brier = m_fix["brier"])
  )
}))

fwrite(loco_rows, file.path(OUT_S4_TAB, "table_loco_cohort_validation.csv"))
saveRDS(loco_rows, file.path(OUT_S4_RDS, "15_cohort_heldout.rds"))
st_loco <- loco_rows %>% filter(grepl("Strict", mode))
cat(sprintf("[15] Full-Pipeline Strict Cohort-Held-Out AUROC: %.4f - %.4f (overlap %d-%d/15)\n",
            min(st_loco$auroc), max(st_loco$auroc), min(st_loco$overlap_with_main15), max(st_loco$overlap_with_main15)))
