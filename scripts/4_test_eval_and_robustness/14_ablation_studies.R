#!/usr/bin/env Rscript
# ==============================================================================
# Stage 4 (Test Evaluation & Robustness) — 14_ablation_studies.R
# Exploratory Post-Hoc Ablation Study (Raw, BH-FDR & Holm DeLong p-values)
# Outputs -> outputs/4_test_eval_and_robustness/{tables/table_ablation_study.csv,
#                                                rds/14_ablation.rds}
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tibble)
  library(glmnet)
  library(pROC)
  library(precrec)
})
source(file.path(Sys.getenv("BIO215_ROOT", "."), "scripts", "0_utils", "00_config_and_utils.R"))

cat("[14] Running 10-configuration exploratory post-hoc ablation study...\n")
d1  <- readRDS(file.path(OUT_S1_RDS, "01_clean_data.rds"))
d3  <- readRDS(file.path(OUT_S1_RDS, "03_split_and_folds.rds"))
d12 <- readRDS(file.path(OUT_S4_RDS, "12_final_models_eval.rds"))

top15_genes <- d12$top15_genes
X_tr_15 <- d12$X_tr_15; X_te_15 <- d12$X_te_15
X_tr_fe <- d12$X_tr_fe; X_te_fe <- d12$X_te_fe
y_tr    <- d12$y_tr;    y_te    <- d12$y_te
p_te_champ <- d12$test_probs$champ
roc_champ  <- pROC::roc(y_te, p_te_champ, quiet = TRUE, direction = "<")

mut_tr    <- as.matrix(d1$mut_bin_df[d3$train_idx, , drop = FALSE])
mut_te    <- as.matrix(d1$mut_bin_df[d3$test_idx,  , drop = FALSE])
cand_muts <- names(which(colMeans(mut_tr) >= 0.02))
mut_pvals <- sapply(cand_muts, function(mc) fisher.test(table(factor(mut_tr[, mc], levels = c(0, 1)), factor(y_tr, levels = c(0, 1))))$p.value)
top15_muts <- names(sort(mut_pvals))[seq_len(min(15L, length(mut_pvals)))]

run_enet_ablation <- function(label, Xtr_m, Xte_m, use_fe = FALSE) {
  cv_aucs <- c(); cv_briers <- c()
  for (rn in names(d3$cv_repeats)) {
    fids <- d3$cv_repeats[[rn]]
    for (f in 1:5) {
      itr <- which(fids != f); iva <- which(fids == f)
      Xt <- Xtr_m[itr, , drop = FALSE]; Xv <- Xtr_m[iva, , drop = FALSE]
      if (use_fe) { fp <- fit_fe_params(Xt, y_tr[itr]); Xt <- apply_fe(Xt, fp); Xv <- apply_fe(Xv, fp) }
      if (ncol(Xt) == 1L) {
        gf <- glm(y ~ x, data = data.frame(y = y_tr[itr], x = Xt[, 1]), family = binomial())
        pv <- as.numeric(predict(gf, newdata = data.frame(x = Xv[, 1]), type = "response"))
      } else {
        set.seed(8100 + f)
        gf <- cv.glmnet(Xt, y_tr[itr], family = "binomial", alpha = 0.1, type.measure = "deviance", nfolds = 5)
        pv <- as.numeric(predict(gf, newx = Xv, s = "lambda.min", type = "response"))
      }
      cv_aucs <- c(cv_aucs, calc_auroc(y_tr[iva], pv)); cv_briers <- c(cv_briers, mean((pv - y_tr[iva])^2))
    }
  }
  Xt_f <- Xtr_m; Xe_f <- Xte_m
  if (use_fe) { fp <- fit_fe_params(Xt_f, y_tr); Xt_f <- apply_fe(Xt_f, fp); Xe_f <- apply_fe(Xe_f, fp) }
  if (ncol(Xt_f) == 1L) {
    gf <- glm(y ~ x, data = data.frame(y = y_tr, x = Xt_f[, 1]), family = binomial())
    pe <- as.numeric(predict(gf, newdata = data.frame(x = Xe_f[, 1]), type = "response"))
  } else {
    set.seed(GLOBAL_SEED)
    gf <- cv.glmnet(Xt_f, y_tr, family = "binomial", alpha = 0.1, type.measure = "deviance", nfolds = 10)
    pe <- as.numeric(predict(gf, newx = Xe_f, s = "lambda.min", type = "response"))
  }
  ms <- calc_all_metrics(y_te, pe, 0.50); ci <- bootstrap_ci(y_te, pe, 0.50, B = 1500, seed = GLOBAL_SEED)
  dl <- if (max(abs(pe - p_te_champ)) < 1e-12) NA_real_ else
    pROC::roc.test(roc_champ, pROC::roc(y_te, pe, quiet = TRUE, direction = "<"), method = "delong")$p.value
  tibble(
    ablation = label, analysis_type = "Exploratory_PostHoc", n_features = ncol(Xt_f),
    cv_auroc_mean = mean(cv_aucs), cv_auroc_sd = sd(cv_aucs), cv_brier_mean = mean(cv_briers),
    test_auroc = ms["auroc"], test_auroc_lo = ci$lo["auroc"], test_auroc_hi = ci$hi["auroc"],
    test_auprc_pos = ms["auprc_pos"], test_auprc_neg = ms["auprc_neg"],
    test_brier = ms["brier"], test_acc = ms["accuracy"],
    test_bal_acc = ms["bal_accuracy"], test_macro_f1 = ms["macro_f1"], delong_p_raw = dl
  )
}

X_tr_all <- as.matrix(d1$df[d3$train_idx, d1$mrna_cols]); X_te_all <- as.matrix(d1$df[d3$test_idx, d1$mrna_cols])
no_gata3 <- setdiff(top15_genes, "gata3"); no_top2 <- setdiff(top15_genes, c("gata3", "mapt")); top5_g <- top15_genes[1:5]

ablation_tbl <- bind_rows(
  run_enet_ablation("1. GATA3 only (1 gene)", X_tr_15[, "gata3", drop = FALSE], X_te_15[, "gata3", drop = FALSE], FALSE),
  run_enet_ablation("2. Top-5 genes (raw)", X_tr_15[, top5_g], X_te_15[, top5_g], FALSE),
  run_enet_ablation("3. No-Top2 (13 genes, drop GATA3 & MAPT)", X_tr_15[, no_top2], X_te_15[, no_top2], FALSE),
  run_enet_ablation("4. No-GATA3 (14 genes, raw)", X_tr_15[, no_gata3], X_te_15[, no_gata3], FALSE),
  run_enet_ablation("5. No-GATA3 (14 genes + FE)", X_tr_15[, no_gata3], X_te_15[, no_gata3], TRUE),
  run_enet_ablation("6. Top-15 genes (raw)", X_tr_15, X_te_15, FALSE),
  run_enet_ablation("7. Champion: Top-15 + FE (22)", X_tr_15, X_te_15, TRUE),
  run_enet_ablation("8. Multi-omics: Top-15+FE + Top-15 mut + burden",
                    cbind(X_tr_fe, mut_tr[, top15_muts], mut_burden = rowSums(mut_tr)),
                    cbind(X_te_fe, mut_te[, top15_muts], mut_burden = rowSums(mut_te)), FALSE),
  run_enet_ablation("9. All 489 mRNA genes", X_tr_all, X_te_all, FALSE),
  run_enet_ablation("10. All 489 mRNA + 173 mutations (662)", cbind(X_tr_all, mut_tr), cbind(X_te_all, mut_te), FALSE)
)

non_ref <- !is.na(ablation_tbl$delong_p_raw)
ablation_tbl$delong_p_bh   <- NA_real_; ablation_tbl$delong_p_holm <- NA_real_
ablation_tbl$delong_p_bh[non_ref]   <- p.adjust(ablation_tbl$delong_p_raw[non_ref], method = "BH")
ablation_tbl$delong_p_holm[non_ref] <- p.adjust(ablation_tbl$delong_p_raw[non_ref], method = "holm")

fwrite(ablation_tbl, file.path(OUT_S4_TAB, "table_ablation_study.csv"))
saveRDS(list(ablation_tbl = ablation_tbl, top15_muts = top15_muts), file.path(OUT_S4_RDS, "14_ablation.rds"))
cat(sprintf("[14] Saved table_ablation_study.csv (No-GATA3 raw p=%.4f / BH=%.4f)\n",
            ablation_tbl$delong_p_raw[4], ablation_tbl$delong_p_bh[4]))
