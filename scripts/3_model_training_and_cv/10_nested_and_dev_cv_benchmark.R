#!/usr/bin/env Rscript
# ==============================================================================
# Stage 3 (Model Training & CV) — 10_nested_and_dev_cv_benchmark.R
# Outputs -> outputs/3_model_training_and_cv/:
#   - tables/table_nested_cv_model_benchmark.csv & _raw.csv  (unbiased nested CV)
#   - tables/table_cv_benchmark_summary.csv & _raw15_folds.csv (dev 5x3 CV)
#   - rds/10_cv_benchmark.rds
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tibble)
  library(glmnet)
  library(ranger)
  library(xgboost)
  library(e1071)
  library(nnet)
  library(pROC)
  library(precrec)
})
source(file.path(Sys.getenv("BIO215_ROOT", "."), "scripts", "0_utils", "00_config_and_utils.R"))

d1 <- readRDS(file.path(OUT_S1_RDS, "01_clean_data.rds"))
d3 <- readRDS(file.path(OUT_S1_RDS, "03_split_and_folds.rds"))
d6 <- readRDS(file.path(OUT_S2_RDS, "06_consensus_fs.rds"))
d9 <- readRDS(file.path(OUT_S3_RDS, "09_tuned_params.rds"))

X_tr_raw <- as.matrix(d1$df[d3$train_idx, d6$top15_genes])
y_tr     <- d1$df$y_bin[d3$train_idx]
bp       <- d9$best_params

# PART A: TRUE NESTED 5-FOLD CV (Outer-Fold Inner 3-Fold Re-Tuning)
cat("[10A] Running TRUE Nested 5-Fold CV (zero tuning-fold reuse)...\n")
outer_fids <- d3$nested_outer_folds

inner_eval_auc_ll <- function(X_in, y_in, fit_pred_fn, use_fe, inner_fids, seed_base) {
  aucs <- numeric(3); lls <- numeric(3)
  for (k in 1:3) {
    itr <- which(inner_fids != k); iva <- which(inner_fids == k)
    Xt <- X_in[itr, , drop = FALSE]; Xv <- X_in[iva, , drop = FALSE]
    if (use_fe) { fep <- fit_fe_params(Xt, y_in[itr]); Xt <- apply_fe(Xt, fep); Xv <- apply_fe(Xv, fep) }
    pr <- fit_pred_fn(Xt, y_in[itr], Xv, seed_base + k)
    aucs[k] <- calc_auroc(y_in[iva], pr); lls[k] <- calc_logloss(y_in[iva], pr)
  }
  c(auroc = mean(aucs), logloss = mean(lls))
}

nested_rows <- list(); ptr <- 0L
for (f in 1:5) {
  itr_out <- which(outer_fids != f); iva_out <- which(outer_fids == f)
  X_out_tr <- X_tr_raw[itr_out, , drop = FALSE]; y_out_tr <- y_tr[itr_out]
  X_out_va <- X_tr_raw[iva_out, , drop = FALSE]; y_out_va <- y_tr[iva_out]
  in_fids  <- make_stratified_folds_vec(y_out_tr, v = 3L, seed = 61000L + f)

  fep_out     <- fit_fe_params(X_out_tr, y_out_tr)
  X_out_tr_fe <- apply_fe(X_out_tr, fep_out)
  X_out_va_fe <- apply_fe(X_out_va, fep_out)

  record_nested <- function(mname, fset, pr, cfg_str) {
    m50 <- calc_metrics_at_thr(y_out_va, pr, 0.5)
    ptr <<- ptr + 1L
    nested_rows[[ptr]] <<- tibble(
      outer_fold = f, model = mname, feature_set = fset, chosen_params = cfg_str,
      auroc = calc_auroc(y_out_va, pr), auprc = calc_auprc(y_out_va, pr),
      brier = mean((pr - y_out_va)^2), logloss = calc_logloss(y_out_va, pr),
      accuracy = m50$accuracy, bal_accuracy = m50$bal_accuracy,
      macro_f1 = m50$macro_f1, mcc = m50$mcc
    )
  }

  en_grid <- expand.grid(alpha = c(0, 0.1, 0.25, 0.5, 0.75, 1.0), s_rule = c("lambda.min", "lambda.1se"), stringsAsFactors = FALSE)
  for (uf in c(TRUE, FALSE)) {
    sc <- t(sapply(seq_len(nrow(en_grid)), function(g) {
      a <- en_grid$alpha[g]; sr <- en_grid$s_rule[g]
      inner_eval_auc_ll(X_out_tr, y_out_tr, function(Xt, yt, Xv, sd) {
        set.seed(sd)
        fit <- cv.glmnet(Xt, yt, family = "binomial", alpha = a, type.measure = "deviance", nfolds = 5)
        as.numeric(predict(fit, newx = Xv, s = sr, type = "response"))
      }, use_fe = uf, inner_fids = in_fids, seed_base = 62000 + f * 100 + g)
    }))
    bi <- order(-sc[, "auroc"], sc[, "logloss"])[1]
    set.seed(62500 + f)
    fit_o <- cv.glmnet(if (uf) X_out_tr_fe else X_out_tr, y_out_tr, family = "binomial",
                       alpha = en_grid$alpha[bi], type.measure = "deviance", nfolds = 5)
    pr_o  <- as.numeric(predict(fit_o, newx = if (uf) X_out_va_fe else X_out_va, s = en_grid$s_rule[bi], type = "response"))
    record_nested(ifelse(uf, "Elastic Net (Top-15 + FE)", "Elastic Net (Raw 15)"),
                  ifelse(uf, "Top-15 + FE (22)", "Raw Top-15"),
                  pr_o, sprintf("alpha=%.2f, s=%s", en_grid$alpha[bi], en_grid$s_rule[bi]))
  }

  rf_g <- expand.grid(mtry = c(2, 3, 4), min_n = c(1, 5, 10))
  sc_rf <- t(sapply(seq_len(nrow(rf_g)), function(g) {
    inner_eval_auc_ll(X_out_tr, y_out_tr, function(Xt, yt, Xv, sd) {
      fit <- ranger(dependent.variable.name = "y", data = data.frame(y = factor(yt, levels = c(0, 1)), Xt, check.names = FALSE),
                    num.trees = 500, mtry = rf_g$mtry[g], min.node.size = rf_g$min_n[g],
                    sample.fraction = 0.75, probability = TRUE, num.threads = 4, seed = sd)
      predict(fit, data = data.frame(Xv, check.names = FALSE))$predictions[, "1"]
    }, use_fe = FALSE, inner_fids = in_fids, seed_base = 63000 + f * 100 + g)
  }))
  bi <- order(-sc_rf[, "auroc"], sc_rf[, "logloss"])[1]
  fit_rf_o <- ranger(dependent.variable.name = "y", data = data.frame(y = factor(y_out_tr, levels = c(0, 1)), X_out_tr, check.names = FALSE),
                     num.trees = 800, mtry = rf_g$mtry[bi], min.node.size = rf_g$min_n[bi],
                     sample.fraction = 0.75, probability = TRUE, num.threads = 4, seed = 63500 + f)
  record_nested("Random Forest (Raw 15)", "Raw Top-15",
                predict(fit_rf_o, data = data.frame(X_out_va, check.names = FALSE))$predictions[, "1"],
                sprintf("mtry=%d, min_n=%d", rf_g$mtry[bi], rf_g$min_n[bi]))

  xgb_g <- expand.grid(max_depth = c(2, 3, 4), eta = c(0.03, 0.06), colsample = c(0.5, 0.8), reg_lambda = c(1, 5))
  sc_xgb <- t(sapply(seq_len(nrow(xgb_g)), function(g) {
    nr <- ifelse(xgb_g$eta[g] < 0.05, 250L, 150L)
    inner_eval_auc_ll(X_out_tr, y_out_tr, function(Xt, yt, Xv, sd) {
      set.seed(sd)
      fit <- xgb.train(params = list(objective = "binary:logistic", eval_metric = "logloss",
                                     max_depth = xgb_g$max_depth[g], eta = xgb_g$eta[g], subsample = 0.8,
                                     colsample_bytree = xgb_g$colsample[g], min_child_weight = 1,
                                     lambda = xgb_g$reg_lambda[g], alpha = 0.2, nthread = 4),
                       data = xgb.DMatrix(Xt, label = yt), nrounds = nr, verbose = 0)
      predict(fit, xgb.DMatrix(Xv))
    }, use_fe = FALSE, inner_fids = in_fids, seed_base = 64000 + f * 100 + g)
  }))
  bi <- order(-sc_xgb[, "auroc"], sc_xgb[, "logloss"])[1]
  set.seed(64500 + f)
  fit_xgb_o <- xgb.train(
    params = list(objective = "binary:logistic", eval_metric = "logloss",
                  max_depth = xgb_g$max_depth[bi], eta = xgb_g$eta[bi], subsample = 0.8,
                  colsample_bytree = xgb_g$colsample[bi], min_child_weight = 1,
                  lambda = xgb_g$reg_lambda[bi], alpha = 0.2, nthread = 4),
    data = xgb.DMatrix(X_out_tr, label = y_out_tr), nrounds = ifelse(xgb_g$eta[bi] < 0.05, 250L, 150L), verbose = 0
  )
  record_nested("XGBoost (Raw 15)", "Raw Top-15", predict(fit_xgb_o, xgb.DMatrix(X_out_va)),
                sprintf("depth=%d, eta=%.2f, col=%.1f, lam=%d", xgb_g$max_depth[bi], xgb_g$eta[bi], xgb_g$colsample[bi], xgb_g$reg_lambda[bi]))

  svm_g <- expand.grid(cost = c(0.5, 1, 2, 4), gamma = c(0.01, 0.03, 0.06))
  sc_svm <- t(sapply(seq_len(nrow(svm_g)), function(g) {
    inner_eval_auc_ll(X_out_tr, y_out_tr, function(Xt, yt, Xv, sd) {
      set.seed(sd); mu <- colMeans(Xt); sdv <- apply(Xt, 2, sd); sdv[sdv == 0] <- 1
      fit <- svm(x = scale(Xt, mu, sdv), y = factor(yt, levels = c(0, 1)),
                 kernel = "radial", cost = svm_g$cost[g], gamma = svm_g$gamma[g], probability = TRUE, scale = FALSE)
      as.numeric(attr(predict(fit, scale(Xv, mu, sdv), probability = TRUE), "probabilities")[, "1"])
    }, use_fe = FALSE, inner_fids = in_fids, seed_base = 65000 + f * 100 + g)
  }))
  bi <- order(-sc_svm[, "auroc"], sc_svm[, "logloss"])[1]
  set.seed(65500 + f); mu_o <- colMeans(X_out_tr); sd_o <- apply(X_out_tr, 2, sd); sd_o[sd_o == 0] <- 1
  fit_svm_o <- svm(x = scale(X_out_tr, mu_o, sd_o), y = factor(y_out_tr, levels = c(0, 1)),
                   kernel = "radial", cost = svm_g$cost[bi], gamma = svm_g$gamma[bi], probability = TRUE, scale = FALSE)
  record_nested("RBF SVM (Raw 15)", "Raw Top-15",
                as.numeric(attr(predict(fit_svm_o, scale(X_out_va, mu_o, sd_o), probability = TRUE), "probabilities")[, "1"]),
                sprintf("cost=%.1f, gamma=%.2f", svm_g$cost[bi], svm_g$gamma[bi]))

  mlp_g <- expand.grid(size = c(2, 4, 6), decay = c(0.5, 1.5))
  sc_mlp <- t(sapply(seq_len(nrow(mlp_g)), function(g) {
    inner_eval_auc_ll(X_out_tr, y_out_tr, function(Xt, yt, Xv, sd) {
      set.seed(sd); mu <- colMeans(Xt); sdv <- apply(Xt, 2, sd); sdv[sdv == 0] <- 1
      fit <- nnet(x = scale(Xt, mu, sdv), y = yt, size = mlp_g$size[g], decay = mlp_g$decay[g],
                  entropy = TRUE, maxit = 400, trace = FALSE)
      as.numeric(predict(fit, scale(Xv, mu, sdv), type = "raw"))
    }, use_fe = TRUE, inner_fids = in_fids, seed_base = 66000 + f * 100 + g)
  }))
  bi <- order(-sc_mlp[, "auroc"], sc_mlp[, "logloss"])[1]
  set.seed(66500 + f); mu_m <- colMeans(X_out_tr_fe); sd_m <- apply(X_out_tr_fe, 2, sd); sd_m[sd_m == 0] <- 1
  fit_mlp_o <- nnet(x = scale(X_out_tr_fe, mu_m, sd_m), y = y_out_tr,
                    size = mlp_g$size[bi], decay = mlp_g$decay[bi], entropy = TRUE, maxit = 400, trace = FALSE)
  record_nested("MLP Neural Net (Top-15 + FE)", "Top-15 + FE (22)",
                as.numeric(predict(fit_mlp_o, scale(X_out_va_fe, mu_m, sd_m), type = "raw")),
                sprintf("size=%d, decay=%.1f", mlp_g$size[bi], mlp_g$decay[bi]))

  fit_g3 <- suppressWarnings(glm(y ~ gata3, data = data.frame(y = y_out_tr, gata3 = X_out_tr[, "gata3"]), family = binomial()))
  record_nested("GATA3-only GLM", "1 gene (GATA3)",
                as.numeric(predict(fit_g3, newdata = data.frame(gata3 = X_out_va[, "gata3"]), type = "response")), "none")
  cat(sprintf("     Completed nested outer fold %d / 5\n", f))
}

nested_bench_df <- bind_rows(nested_rows)
nested_bench_summary <- nested_bench_df %>%
  group_by(model, feature_set) %>%
  summarise(auroc_mean = mean(auroc), auroc_sd = sd(auroc), auprc_mean = mean(auprc), auprc_sd = sd(auprc),
            brier_mean = mean(brier), brier_sd = sd(brier), logloss_mean = mean(logloss), logloss_sd = sd(logloss),
            acc_mean = mean(accuracy), bal_acc_mean = mean(bal_accuracy),
            macro_f1_mean = mean(macro_f1), mcc_mean = mean(mcc), .groups = "drop") %>%
  arrange(desc(auroc_mean), brier_mean)

fwrite(nested_bench_df,      file.path(OUT_S3_TAB, "table_nested_cv_model_benchmark_raw.csv"))
fwrite(nested_bench_summary, file.path(OUT_S3_TAB, "table_nested_cv_model_benchmark.csv"))

# PART B: DEVELOPMENT-STAGE 5x3 REPEATED CV BENCHMARK
cat("[10B] Running development-stage 5x3 repeated CV benchmark (12 configs x 15 folds)...\n")
model_specs <- list(
  "GATA3-only GLM" = list(use_fe = FALSE, feature_set = "1 gene (GATA3)", fn = function(Xtr, ytr, Xva, w, seed) {
    fit <- suppressWarnings(glm(y ~ gata3, data = data.frame(y = ytr, gata3 = Xtr[, "gata3"]), family = binomial(), weights = w))
    as.numeric(predict(fit, newdata = data.frame(gata3 = Xva[, "gata3"]), type = "response"))
  }),
  "Logistic Reg (Raw 15)" = list(use_fe = FALSE, feature_set = "Raw Top-15", fn = function(Xtr, ytr, Xva, w, seed) {
    fit <- suppressWarnings(glm(y ~ ., data = data.frame(y = ytr, Xtr, check.names = FALSE), family = binomial(), weights = w))
    as.numeric(predict(fit, newdata = data.frame(Xva, check.names = FALSE), type = "response"))
  }),
  "Elastic Net (Raw 15)" = list(use_fe = FALSE, feature_set = "Raw Top-15", fn = function(Xtr, ytr, Xva, w, seed) {
    set.seed(seed); fit <- cv.glmnet(Xtr, ytr, family = "binomial", alpha = bp$enet_raw$alpha, weights = w, type.measure = "deviance", nfolds = 5)
    as.numeric(predict(fit, newx = Xva, s = bp$enet_raw$s_rule, type = "response"))
  }),
  "Elastic Net (Top-15 + FE)" = list(use_fe = TRUE, feature_set = "Top-15 + FE (22)", fn = function(Xtr, ytr, Xva, w, seed) {
    set.seed(seed); fit <- cv.glmnet(Xtr, ytr, family = "binomial", alpha = bp$enet_fe$alpha, weights = w, type.measure = "deviance", nfolds = 5)
    as.numeric(predict(fit, newx = Xva, s = bp$enet_fe$s_rule, type = "response"))
  }),
  "Random Forest (Raw 15)" = list(use_fe = FALSE, feature_set = "Raw Top-15", fn = function(Xtr, ytr, Xva, w, seed) {
    fit <- ranger(dependent.variable.name = "y", data = data.frame(y = factor(ytr, levels = c(0, 1)), Xtr, check.names = FALSE),
                  num.trees = 800, mtry = bp$rf_raw$mtry, min.node.size = bp$rf_raw$min_node_size,
                  sample.fraction = bp$rf_raw$sample_fraction, case.weights = w, probability = TRUE, num.threads = 4, seed = seed)
    predict(fit, data = data.frame(Xva, check.names = FALSE))$predictions[, "1"]
  }),
  "Random Forest (Top-15 + FE)" = list(use_fe = TRUE, feature_set = "Top-15 + FE (22)", fn = function(Xtr, ytr, Xva, w, seed) {
    fit <- ranger(dependent.variable.name = "y", data = data.frame(y = factor(ytr, levels = c(0, 1)), Xtr, check.names = FALSE),
                  num.trees = 800, mtry = bp$rf_fe$mtry, min.node.size = bp$rf_fe$min_node_size,
                  sample.fraction = bp$rf_fe$sample_fraction, case.weights = w, probability = TRUE, num.threads = 4, seed = seed)
    predict(fit, data = data.frame(Xva, check.names = FALSE))$predictions[, "1"]
  }),
  "XGBoost (Raw 15)" = list(use_fe = FALSE, feature_set = "Raw Top-15", fn = function(Xtr, ytr, Xva, w, seed) {
    set.seed(seed)
    fit <- xgb.train(params = list(objective = "binary:logistic", eval_metric = "logloss", max_depth = bp$xgb_raw$max_depth,
                                   eta = bp$xgb_raw$eta, subsample = 0.8, colsample_bytree = bp$xgb_raw$colsample_bytree,
                                   min_child_weight = bp$xgb_raw$min_child_weight, lambda = bp$xgb_raw$reg_lambda, alpha = 0.2, nthread = 4),
                     data = xgb.DMatrix(Xtr, label = ytr, weight = w), nrounds = bp$xgb_raw$nrounds, verbose = 0)
    predict(fit, xgb.DMatrix(Xva))
  }),
  "XGBoost (Top-15 + FE)" = list(use_fe = TRUE, feature_set = "Top-15 + FE (22)", fn = function(Xtr, ytr, Xva, w, seed) {
    set.seed(seed)
    fit <- xgb.train(params = list(objective = "binary:logistic", eval_metric = "logloss", max_depth = bp$xgb_fe$max_depth,
                                   eta = bp$xgb_fe$eta, subsample = 0.8, colsample_bytree = bp$xgb_fe$colsample_bytree,
                                   min_child_weight = bp$xgb_fe$min_child_weight, lambda = bp$xgb_fe$reg_lambda, alpha = 0.2, nthread = 4),
                     data = xgb.DMatrix(Xtr, label = ytr, weight = w), nrounds = bp$xgb_fe$nrounds, verbose = 0)
    predict(fit, xgb.DMatrix(Xva))
  }),
  "RBF SVM (Raw 15)" = list(use_fe = FALSE, feature_set = "Raw Top-15", fn = function(Xtr, ytr, Xva, w, seed) {
    set.seed(seed); mu <- colMeans(Xtr); sdv <- apply(Xtr, 2, sd); sdv[sdv == 0] <- 1
    fit <- svm(x = scale(Xtr, mu, sdv), y = factor(ytr, levels = c(0, 1)), kernel = "radial",
               cost = bp$svm_raw$cost, gamma = bp$svm_raw$gamma, probability = TRUE, scale = FALSE)
    as.numeric(attr(predict(fit, scale(Xva, mu, sdv), probability = TRUE), "probabilities")[, "1"])
  }),
  "RBF SVM (Top-15 + FE)" = list(use_fe = TRUE, feature_set = "Top-15 + FE (22)", fn = function(Xtr, ytr, Xva, w, seed) {
    set.seed(seed); mu <- colMeans(Xtr); sdv <- apply(Xtr, 2, sd); sdv[sdv == 0] <- 1
    fit <- svm(x = scale(Xtr, mu, sdv), y = factor(ytr, levels = c(0, 1)), kernel = "radial",
               cost = bp$svm_fe$cost, gamma = bp$svm_fe$gamma, probability = TRUE, scale = FALSE)
    as.numeric(attr(predict(fit, scale(Xva, mu, sdv), probability = TRUE), "probabilities")[, "1"])
  }),
  "MLP Neural Net (Raw 15)" = list(use_fe = FALSE, feature_set = "Raw Top-15", fn = function(Xtr, ytr, Xva, w, seed) {
    set.seed(seed); mu <- colMeans(Xtr); sdv <- apply(Xtr, 2, sd); sdv[sdv == 0] <- 1
    fit <- nnet(x = scale(Xtr, mu, sdv), y = ytr, weights = w, size = bp$mlp_raw$size, decay = bp$mlp_raw$decay, entropy = TRUE, maxit = 400, trace = FALSE)
    as.numeric(predict(fit, scale(Xva, mu, sdv), type = "raw"))
  }),
  "MLP Neural Net (Top-15 + FE)" = list(use_fe = TRUE, feature_set = "Top-15 + FE (22)", fn = function(Xtr, ytr, Xva, w, seed) {
    set.seed(seed); mu <- colMeans(Xtr); sdv <- apply(Xtr, 2, sd); sdv[sdv == 0] <- 1
    fit <- nnet(x = scale(Xtr, mu, sdv), y = ytr, weights = w, size = bp$mlp_fe$size, decay = bp$mlp_fe$decay, entropy = TRUE, maxit = 400, trace = FALSE)
    as.numeric(predict(fit, scale(Xva, mu, sdv), type = "raw"))
  })
)

cv_all_folds <- list(); cv_all_oof <- list()
for (nm in names(model_specs)) {
  sp <- model_specs[[nm]]
  ev <- eval_cv_fn(X_tr_raw, y_tr, sp$fn, use_fe = sp$use_fe, imbalance = "none", resamp_subset = d3$resamples)
  cv_all_folds[[nm]] <- ev$folds %>% mutate(model = nm, feature_set = sp$feature_set, eval_role = "Development_5x3_CV_fixed_params")
  cv_all_oof[[nm]]   <- ev$oof   %>% mutate(model = nm, feature_set = sp$feature_set)
}
cv_folds_df <- bind_rows(cv_all_folds); cv_oof_df <- bind_rows(cv_all_oof)
cv_summary <- cv_folds_df %>%
  group_by(model, feature_set) %>%
  summarise(eval_role = "Development_5x3_CV (Rep1 overlaps tuning; see Nested CV & Test Set)",
            auroc_mean = mean(auroc), auroc_sd = sd(auroc), auprc_mean = mean(auprc), auprc_sd = sd(auprc),
            brier_mean = mean(brier), brier_sd = sd(brier), logloss_mean = mean(logloss), logloss_sd = sd(logloss),
            acc_mean = mean(accuracy), acc_sd = sd(accuracy), bal_acc_mean = mean(bal_accuracy), bal_acc_sd = sd(bal_accuracy),
            sens_mean = mean(sensitivity), spec_mean = mean(specificity), macro_f1_mean = mean(macro_f1), mcc_mean = mean(mcc),
            .groups = "drop") %>% arrange(desc(auroc_mean), brier_mean)

fwrite(cv_folds_df, file.path(OUT_S3_TAB, "table_cv_benchmark_raw15_folds.csv"))
fwrite(cv_summary,  file.path(OUT_S3_TAB, "table_cv_benchmark_summary.csv"))
saveRDS(list(cv_folds_df = cv_folds_df, cv_oof_df = cv_oof_df, cv_summary = cv_summary,
             nested_bench_df = nested_bench_df, nested_bench_summary = nested_bench_summary),
        file.path(OUT_S3_RDS, "10_cv_benchmark.rds"))

cat(sprintf("[10] #1 True Nested CV: %s (%.4f) | #1 Dev 5x3 CV: %s (%.4f)\n",
            nested_bench_summary$model[1], nested_bench_summary$auroc_mean[1],
            cv_summary$model[1], cv_summary$auroc_mean[1]))
