#!/usr/bin/env Rscript
# ==============================================================================
# Stage 3 (Model Training & CV) — 11_imbalance_and_threshold_opt.R
# Outputs -> outputs/3_model_training_and_cv/:
#   - tables/table_cv_imbalance_comparison.csv
#   - tables/table_oof_threshold_optimization.csv
#   - rds/11_threshold_opt.rds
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

cat("[11] Comparing class-imbalance strategies & optimizing OOF thresholds...\n")
d1  <- readRDS(file.path(OUT_S1_RDS, "01_clean_data.rds"))
d3  <- readRDS(file.path(OUT_S1_RDS, "03_split_and_folds.rds"))
d6  <- readRDS(file.path(OUT_S2_RDS, "06_consensus_fs.rds"))
d9  <- readRDS(file.path(OUT_S3_RDS, "09_tuned_params.rds"))
d10 <- readRDS(file.path(OUT_S3_RDS, "10_cv_benchmark.rds"))

X_tr_raw <- as.matrix(d1$df[d3$train_idx, d6$top15_genes])
y_tr     <- d1$df$y_bin[d3$train_idx]
bp       <- d9$best_params

fe_models <- list(
  "Elastic Net (Top-15 + FE)" = function(Xtr, ytr, Xva, w, seed) {
    set.seed(seed)
    fit <- cv.glmnet(Xtr, ytr, family = "binomial", alpha = bp$enet_fe$alpha, weights = w, type.measure = "deviance", nfolds = 5)
    as.numeric(predict(fit, newx = Xva, s = bp$enet_fe$s_rule, type = "response"))
  },
  "Random Forest (Top-15 + FE)" = function(Xtr, ytr, Xva, w, seed) {
    fit <- ranger(dependent.variable.name = "y", data = data.frame(y = factor(ytr, levels = c(0, 1)), Xtr, check.names = FALSE),
                  num.trees = 800, mtry = bp$rf_fe$mtry, min.node.size = bp$rf_fe$min_node_size,
                  sample.fraction = bp$rf_fe$sample_fraction, case.weights = w, probability = TRUE, num.threads = 4, seed = seed)
    predict(fit, data = data.frame(Xva, check.names = FALSE))$predictions[, "1"]
  },
  "XGBoost (Top-15 + FE)" = function(Xtr, ytr, Xva, w, seed) {
    set.seed(seed)
    fit <- xgb.train(params = list(objective = "binary:logistic", eval_metric = "logloss", max_depth = bp$xgb_fe$max_depth,
                                   eta = bp$xgb_fe$eta, subsample = 0.8, colsample_bytree = bp$xgb_fe$colsample_bytree,
                                   min_child_weight = bp$xgb_fe$min_child_weight, lambda = bp$xgb_fe$reg_lambda, alpha = 0.2, nthread = 4),
                     data = xgb.DMatrix(Xtr, label = ytr, weight = w), nrounds = bp$xgb_fe$nrounds, verbose = 0)
    predict(fit, xgb.DMatrix(Xva))
  }
)

imb_rows <- list(); ptr <- 0L
for (mnm in names(fe_models)) {
  for (imb in c("none", "weights", "oversample")) {
    ev <- eval_cv_fn(X_tr_raw, y_tr, fe_models[[mnm]], use_fe = TRUE, imbalance = imb, resamp_subset = d3$resamples)
    ptr <- ptr + 1L
    imb_rows[[ptr]] <- tibble(
      model = mnm, strategy = imb,
      auroc_mean = mean(ev$folds$auroc), auroc_sd = sd(ev$folds$auroc),
      auprc_mean = mean(ev$folds$auprc), brier_mean = mean(ev$folds$brier),
      acc_mean = mean(ev$folds$accuracy), bal_acc_mean = mean(ev$folds$bal_accuracy),
      sens_mean = mean(ev$folds$sensitivity), spec_mean = mean(ev$folds$specificity),
      macro_f1_mean = mean(ev$folds$macro_f1)
    )
  }
}
imb_df <- bind_rows(imb_rows)
fwrite(imb_df, file.path(OUT_S3_TAB, "table_cv_imbalance_comparison.csv"))

thr_grid <- seq(0.10, 0.90, by = 0.005)
find_thresholds <- function(oof_sub, model_label) {
  agg <- oof_sub %>% group_by(train_row, y_true) %>% summarise(prob = mean(prob), .groups = "drop")
  scan <- bind_rows(lapply(thr_grid, function(th) {
    m <- calc_metrics_at_thr(agg$y_true, agg$prob, th)
    tibble(thr = th, accuracy = m$accuracy, bal_acc = m$bal_accuracy, sens = m$sensitivity, spec = m$specificity,
           youden = m$sensitivity + m$specificity - 1, f1_pos = m$f1_pos, macro_f1 = m$macro_f1, mcc = m$mcc)
  }))
  bind_rows(
    scan %>% filter(abs(thr - 0.50) < 1e-9) %>% mutate(criterion = "Default (0.50)"),
    scan %>% slice_max(youden,   n = 1, with_ties = FALSE) %>% mutate(criterion = "Max Youden's J"),
    scan %>% slice_max(macro_f1, n = 1, with_ties = FALSE) %>% mutate(criterion = "Max Macro-F1"),
    scan %>% slice_max(accuracy, n = 1, with_ties = FALSE) %>% mutate(criterion = "Max Accuracy")
  ) %>% mutate(model = model_label) %>% select(model, criterion, everything())
}

thr_models <- c("Elastic Net (Raw 15)", "Elastic Net (Top-15 + FE)", "XGBoost (Raw 15)",
                "XGBoost (Top-15 + FE)", "Random Forest (Top-15 + FE)", "MLP Neural Net (Top-15 + FE)")
thr_picks_df <- bind_rows(lapply(thr_models, function(m) find_thresholds(d10$cv_oof_df %>% filter(model == m), m)))
fwrite(thr_picks_df, file.path(OUT_S3_TAB, "table_oof_threshold_optimization.csv"))

thr_oof    <- thr_picks_df %>% filter(model == "Elastic Net (Top-15 + FE)", criterion == "Max Macro-F1") %>% pull(thr) %>% `[`(1)
thr_youden <- thr_picks_df %>% filter(model == "Elastic Net (Top-15 + FE)", criterion == "Max Youden's J") %>% pull(thr) %>% `[`(1)

saveRDS(list(imb_df = imb_df, thr_picks_df = thr_picks_df, thr_oof = thr_oof, thr_youden = thr_youden),
        file.path(OUT_S3_RDS, "11_threshold_opt.rds"))
cat(sprintf("[11] Locked Champion OOF thresholds: Max Macro-F1 = %.3f | Youden = %.3f\n", thr_oof, thr_youden))
