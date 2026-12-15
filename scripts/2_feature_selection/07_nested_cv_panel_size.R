#!/usr/bin/env Rscript
# ==============================================================================
# Stage 2 (Feature Selection) — 07_nested_cv_panel_size.R
# Outputs -> outputs/2_feature_selection/{tables/table_nested_cv_panel_size*.csv,
#                                         rds/07_nested_cv.rds}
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

cat("[07] Running true nested 5-fold CV panel-size curve (K = 1 to 489)...\n")
d1 <- readRDS(file.path(OUT_S1_RDS, "01_clean_data.rds"))
d3 <- readRDS(file.path(OUT_S1_RDS, "03_split_and_folds.rds"))
d6 <- readRDS(file.path(OUT_S2_RDS, "06_consensus_fs.rds"))

X_train_all <- as.matrix(d1$df[d3$train_idx, d1$mrna_cols])
y_train_all <- d1$df$y_bin[d3$train_idx]
outer_folds <- d3$nested_outer_folds
k_grid      <- c(1, 2, 3, 5, 8, 10, 12, 15, 20, 25, 30, 50, 100, 489)

nested_rows <- list(); row_ptr <- 0L
for (f in 1:5) {
  in_tr  <- which(outer_folds != f); in_val <- which(outer_folds == f)
  X_tr_f <- X_train_all[in_tr, , drop = FALSE];  y_tr_f  <- y_train_all[in_tr]
  X_val_f <- X_train_all[in_val, , drop = FALSE]; y_val_f <- y_train_all[in_val]
  rk <- d6$resample_results[[f]]
  ordered_genes <- rk$gene[order(-rk$mrr)]

  for (K in k_grid) {
    sel_g  <- ordered_genes[seq_len(K)]
    Xtr_k  <- X_tr_f[, sel_g, drop = FALSE]; Xval_k <- X_val_f[, sel_g, drop = FALSE]

    if (K == 1) {
      glm_f  <- glm(y ~ x, data = data.frame(y = y_tr_f, x = Xtr_k[, 1]), family = binomial())
      p_enet <- as.numeric(predict(glm_f, newdata = data.frame(x = Xval_k[, 1]), type = "response"))
    } else {
      set.seed(3000 + f * 100 + K)
      cv_e   <- cv.glmnet(Xtr_k, y_tr_f, family = "binomial", alpha = 0.5, type.measure = "auc", nfolds = 5)
      p_enet <- as.numeric(predict(cv_e, newx = Xval_k, s = "lambda.min", type = "response"))
    }

    set.seed(4000 + f * 100 + K)
    rf_k <- ranger(dependent.variable.name = "y",
                   data = data.frame(y = factor(y_tr_f, levels = c(0, 1)), Xtr_k, check.names = FALSE),
                   num.trees = 500, probability = TRUE, num.threads = 4, seed = 4000 + f * 100 + K)
    p_rf <- predict(rf_k, data = data.frame(Xval_k, check.names = FALSE))$predictions[, "1"]

    set.seed(5000 + f * 100 + K)
    xgb_k <- xgb.train(
      params = list(objective = "binary:logistic", eval_metric = "auc", max_depth = 3, eta = 0.05,
                    subsample = 0.8, colsample_bytree = ifelse(K <= 5, 1.0, 0.7), min_child_weight = 3, nthread = 4),
      data = xgb.DMatrix(Xtr_k, label = y_tr_f), nrounds = 150, verbose = 0
    )
    p_xgb <- predict(xgb_k, xgb.DMatrix(Xval_k))

    for (mname in c("ElasticNet", "RandomForest", "XGBoost")) {
      pr <- switch(mname, ElasticNet = p_enet, RandomForest = p_rf, XGBoost = p_xgb)
      row_ptr <- row_ptr + 1L
      nested_rows[[row_ptr]] <- tibble(
        fold = f, K = K, model = mname,
        auroc = calc_auroc(y_val_f, pr), auprc = calc_auprc(y_val_f, pr),
        accuracy = mean((pr >= 0.5) == (y_val_f == 1L)), brier = mean((pr - y_val_f)^2)
      )
    }
  }
  cat(sprintf("     Completed outer fold %d / 5\n", f))
}

nested_df <- bind_rows(nested_rows)
nested_summary <- nested_df %>%
  group_by(model, K) %>%
  summarise(auroc_mean = mean(auroc), auroc_sd = sd(auroc), auprc_mean = mean(auprc), auprc_sd = sd(auprc),
            acc_mean = mean(accuracy), acc_sd = sd(accuracy), brier_mean = mean(brier), brier_sd = sd(brier),
            .groups = "drop")

fwrite(nested_df,      file.path(OUT_S2_TAB, "table_nested_cv_panel_size_raw.csv"))
fwrite(nested_summary, file.path(OUT_S2_TAB, "table_nested_cv_panel_size.csv"))
saveRDS(list(nested_df = nested_df, nested_summary = nested_summary), file.path(OUT_S2_RDS, "07_nested_cv.rds"))

k15 <- nested_summary %>% filter(K == 15, model == "ElasticNet")
cat(sprintf("[07] Nested CV at K = 15 (ElasticNet): AUROC = %.4f ± %.4f | Brier = %.4f\n",
            k15$auroc_mean, k15$auroc_sd, k15$brier_mean))
