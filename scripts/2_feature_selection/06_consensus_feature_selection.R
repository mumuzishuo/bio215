#!/usr/bin/env Rscript
# ==============================================================================
# Stage 2 (Feature Selection) — 06_consensus_feature_selection.R
# Outputs -> outputs/2_feature_selection/{tables/table_feature_selection_consensus.csv,
#                                         rds/06_consensus_fs.rds}
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tibble)
  library(glmnet)
  library(ranger)
  library(xgboost)
  library(Boruta)
})
source(file.path(Sys.getenv("BIO215_ROOT", "."), "scripts", "0_utils", "00_config_and_utils.R"))

cat("[06] Running 4-method consensus feature selection across 15 CV resamples...\n")
d1 <- readRDS(file.path(OUT_S1_RDS, "01_clean_data.rds"))
d3 <- readRDS(file.path(OUT_S1_RDS, "03_split_and_folds.rds"))
de_train <- readRDS(file.path(OUT_S1_RDS, "04_de_train.rds"))

mrna_cols   <- d1$mrna_cols
X_train_all <- as.matrix(d1$df[d3$train_idx, mrna_cols])
y_train_all <- d1$df$y_bin[d3$train_idx]
y_train_fac <- factor(ifelse(y_train_all == 1L, "Positive", "Negative"), levels = c("Negative", "Positive"))

res_list <- vector("list", length(d3$resamples))
for (k_idx in seq_along(d3$resamples)) {
  rs <- d3$resamples[[k_idx]]
  cat(sprintf("     [%02d/15] %s (n_train = %d)\n", k_idx, rs$id, length(rs$tr)))
  res_list[[k_idx]] <- rank_genes_4methods_shared(
    X_train_all[rs$tr, , drop = FALSE], y_train_all[rs$tr],
    seed = 20260L + k_idx, rf_trees = 400L, xgb_rounds = 120L
  )
}

mat_rw   <- sapply(res_list, `[[`, "r_wilcox"); mat_rl   <- sapply(res_list, `[[`, "r_lasso")
mat_rrf  <- sapply(res_list, `[[`, "r_rf");     mat_rxgb <- sapply(res_list, `[[`, "r_xgb")
mat_cmin <- sapply(res_list, `[[`, "coef_min"); mat_c1se <- sapply(res_list, `[[`, "coef_1se")
mat_rf   <- sapply(res_list, `[[`, "rf_imp");   mat_xgb  <- sapply(res_list, `[[`, "xgb_gain")
mat_mrr  <- sapply(res_list, `[[`, "mrr")

cat("[06] Running Boruta confirmation on full training set (maxRuns = 80)...\n")
set.seed(GLOBAL_SEED)
bor_fit   <- Boruta(x = as.data.frame(X_train_all, check.names = FALSE), y = y_train_fac,
                    doTrace = 0, maxRuns = 80, num.trees = 500, num.threads = 4)
bor_stats <- attStats(bor_fit)
bor_tbl   <- tibble(
  gene = mrna_cols,
  boruta_meanImp = bor_stats[mrna_cols, "meanImp"],
  boruta_medianImp = bor_stats[mrna_cols, "medianImp"],
  boruta_normHits = bor_stats[mrna_cols, "normHits"],
  boruta_decision = as.character(bor_stats[mrna_cols, "decision"])
)

top20_w <- rowMeans(mat_rw <= 20);  top20_l <- rowMeans(mat_rl <= 20)
top20_r <- rowMeans(mat_rrf <= 20); top20_x <- rowMeans(mat_rxgb <= 20)

consensus_tbl <- tibble(
  gene = mrna_cols,
  mean_rank_wilcox = rowMeans(mat_rw), mean_rank_lasso = rowMeans(mat_rl),
  mean_rank_rf     = rowMeans(mat_rrf), mean_rank_xgb  = rowMeans(mat_rxgb),
  mean_lasso_coef_min = rowMeans(mat_cmin), lasso_freq_min = rowMeans(mat_cmin > 0),
  lasso_freq_1se = rowMeans(mat_c1se > 0), mean_rf_perm = rowMeans(mat_rf),
  mean_xgb_gain = rowMeans(mat_xgb),
  top20_freq_wilcox = top20_w, top20_freq_lasso = top20_l,
  top20_freq_rf = top20_r, top20_freq_xgb = top20_x,
  top20_freq_overall = (top20_w + top20_l + top20_r + top20_x) / 4,
  n_methods_top20_half = (top20_w >= 0.5) + (top20_l >= 0.5) + (top20_r >= 0.5) + (top20_x >= 0.5),
  consensus_rrf_score = rowMeans(mat_mrr)
) %>%
  left_join(bor_tbl, by = "gene") %>%
  left_join(de_train %>% select(gene, mean_diff, cohens_d, univ_auc_sym, direction, p_value, fdr), by = "gene") %>%
  arrange(desc(consensus_rrf_score)) %>%
  mutate(consensus_rank = row_number()) %>%
  select(consensus_rank, gene, direction, mean_diff, cohens_d, univ_auc_sym, fdr,
         consensus_rrf_score, top20_freq_overall, n_methods_top20_half,
         mean_rank_wilcox, mean_rank_lasso, mean_rank_rf, mean_rank_xgb,
         lasso_freq_1se, mean_rf_perm, mean_xgb_gain,
         boruta_decision, boruta_meanImp, boruta_normHits, everything())

fwrite(consensus_tbl, file.path(OUT_S2_TAB, "table_feature_selection_consensus.csv"))
saveRDS(list(
  consensus_tbl = consensus_tbl, resample_results = res_list,
  boruta_tbl = bor_tbl, top15_genes = consensus_tbl$gene[seq_len(K_FINAL)]
), file.path(OUT_S2_RDS, "06_consensus_fs.rds"))

cat(sprintf("[06] Locked Top-%d genes: %s\n", K_FINAL, paste(consensus_tbl$gene[seq_len(K_FINAL)], collapse = ", ")))
