#!/usr/bin/env Rscript
# ==============================================================================
# Stage 1 (Data Process) — 03_stratified_split_and_cv.R
# Output -> outputs/1_data_process/rds/03_split_and_folds.rds
# ==============================================================================

source(file.path(Sys.getenv("BIO215_ROOT", "."), "scripts", "0_utils", "00_config_and_utils.R"))

cat("[03] Performing stratified 80/20 Train/Test split (seed = 2026)...\n")
d1 <- readRDS(file.path(OUT_S1_RDS, "01_clean_data.rds"))
df <- d1$df

set.seed(GLOBAL_SEED)
pos_idx   <- which(df$er_status == "Positive")
neg_idx   <- which(df$er_status == "Negative")
train_pos <- sample(pos_idx, size = round(0.80 * length(pos_idx)))
train_neg <- sample(neg_idx, size = round(0.80 * length(neg_idx)))
train_idx <- sort(c(train_pos, train_neg))
test_idx  <- sort(setdiff(seq_len(nrow(df)), train_idx))

stopifnot(length(intersect(train_idx, test_idx)) == 0L)
stopifnot(length(train_idx) + length(test_idx) == nrow(df))

cat(sprintf("     Train: n = %d (ER+ = %d [%.2f%%], ER- = %d [%.2f%%])\n",
            length(train_idx), sum(df$y_bin[train_idx] == 1L), 100 * mean(df$y_bin[train_idx]),
            sum(df$y_bin[train_idx] == 0L), 100 * mean(df$y_bin[train_idx] == 0L)))
cat(sprintf("     Test:  n = %d (ER+ = %d [%.2f%%], ER- = %d [%.2f%%])  [LOCKED]\n",
            length(test_idx), sum(df$y_bin[test_idx] == 1L), 100 * mean(df$y_bin[test_idx]),
            sum(df$y_bin[test_idx] == 0L), 100 * mean(df$y_bin[test_idx] == 0L)))

y_train <- df$y_bin[train_idx]
cv_repeats <- list(
  Rep1 = make_stratified_folds_vec(y_train, v = 5L, seed = 20261L),
  Rep2 = make_stratified_folds_vec(y_train, v = 5L, seed = 20262L),
  Rep3 = make_stratified_folds_vec(y_train, v = 5L, seed = 20263L)
)

saveRDS(list(
  train_idx          = train_idx,
  test_idx           = test_idx,
  cv_repeats         = cv_repeats,
  nested_outer_folds = cv_repeats$Rep1,
  resamples          = build_resample_list(cv_repeats),
  seed               = GLOBAL_SEED,
  positive_class     = "Positive"
), file.path(OUT_S1_RDS, "03_split_and_folds.rds"))

cat("[03] Saved outputs/1_data_process/rds/03_split_and_folds.rds\n")
