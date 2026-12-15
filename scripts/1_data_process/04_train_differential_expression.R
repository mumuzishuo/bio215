#!/usr/bin/env Rscript
# ==============================================================================
# Stage 1 (Data Process) — 04_train_differential_expression.R
# Outputs -> outputs/1_data_process/{tables/table_train_de_genes.csv, rds/04_de_train.rds}
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tibble)
})
source(file.path(Sys.getenv("BIO215_ROOT", "."), "scripts", "0_utils", "00_config_and_utils.R"))

cat("[04] Running training-set-only differential expression (489 mRNA genes)...\n")
d1 <- readRDS(file.path(OUT_S1_RDS, "01_clean_data.rds"))
d3 <- readRDS(file.path(OUT_S1_RDS, "03_split_and_folds.rds"))

X_tr   <- as.matrix(d1$df[d3$train_idx, d1$mrna_cols])
is_pos <- d1$df$y_bin[d3$train_idx] == 1L

de_train <- bind_rows(lapply(seq_along(d1$mrna_cols), function(j) {
  g  <- d1$mrna_cols[j]
  xp <- X_tr[is_pos, j]; xn <- X_tr[!is_pos, j]
  wt <- wilcox.test(xp, xn)
  mp <- mean(xp); mn <- mean(xn); sp <- sd(xp); sn <- sd(xn)
  pooled_sd <- sqrt(((length(xp) - 1) * sp^2 + (length(xn) - 1) * sn^2) / (length(xp) + length(xn) - 2))
  auc_u <- as.numeric(wt$statistic) / (as.numeric(length(xp)) * as.numeric(length(xn)))
  tibble(
    gene = g, mean_pos = mp, mean_neg = mn,
    mean_diff = mp - mn, abs_mean_diff = abs(mp - mn),
    cohens_d = (mp - mn) / pooled_sd,
    univ_auc_sym = max(auc_u, 1 - auc_u),
    direction = ifelse(mp >= mn, "ER+ enriched", "ER- enriched"),
    p_value = wt$p.value
  )
})) %>%
  mutate(fdr = p.adjust(p_value, method = "BH"), neg_log10_fdr = -log10(pmax(fdr, 1e-300))) %>%
  arrange(fdr, desc(abs_mean_diff))

fwrite(de_train, file.path(OUT_S1_TAB, "table_train_de_genes.csv"))
saveRDS(de_train, file.path(OUT_S1_RDS, "04_de_train.rds"))

cat(sprintf("[04] Significant genes (FDR < 0.001): %d / %d (ER+ up: %d, ER- up: %d)\n",
            sum(de_train$fdr < 0.001), nrow(de_train),
            sum(de_train$fdr < 0.001 & de_train$mean_diff > 0),
            sum(de_train$fdr < 0.001 & de_train$mean_diff < 0)))
