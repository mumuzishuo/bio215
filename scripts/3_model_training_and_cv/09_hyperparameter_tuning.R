#!/usr/bin/env Rscript
# ==============================================================================
# Stage 3 (Model Training & CV) — 09_hyperparameter_tuning.R
# Outputs -> outputs/3_model_training_and_cv/{tables/tune_*.csv, rds/09_tuned_params.rds}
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

cat("[09] Development hyperparameter tuning on Training Rep1 5-Fold CV (Raw 15 vs +FE)...\n")
d1 <- readRDS(file.path(OUT_S1_RDS, "01_clean_data.rds"))
d3 <- readRDS(file.path(OUT_S1_RDS, "03_split_and_folds.rds"))
d6 <- readRDS(file.path(OUT_S2_RDS, "06_consensus_fs.rds"))

top15_genes    <- d6$top15_genes
X_tr_raw       <- as.matrix(d1$df[d3$train_idx, top15_genes])
y_tr           <- d1$df$y_bin[d3$train_idx]
rep1_resamples <- d3$resamples[1:5]

cat("     (1/5) Elastic Net (glmnet)...\n")
enet_grid <- expand.grid(alpha = c(0, 0.1, 0.25, 0.5, 0.75, 1.0),
                         s_rule = c("lambda.min", "lambda.1se"),
                         use_fe = c(FALSE, TRUE), stringsAsFactors = FALSE)
enet_tune <- bind_rows(lapply(seq_len(nrow(enet_grid)), function(g) {
  a <- enet_grid$alpha[g]; sr <- enet_grid$s_rule[g]; uf <- enet_grid$use_fe[g]
  ev <- eval_cv_fn(X_tr_raw, y_tr, function(Xtr, ytr, Xva, w, seed) {
    set.seed(seed)
    fit <- cv.glmnet(Xtr, ytr, family = "binomial", alpha = a, weights = w, type.measure = "deviance", nfolds = 5)
    as.numeric(predict(fit, newx = Xva, s = sr, type = "response"))
  }, use_fe = uf, resamp_subset = rep1_resamples)
  tibble(alpha = a, s_rule = sr, use_fe = uf, auroc = mean(ev$folds$auroc), auprc = mean(ev$folds$auprc),
         logloss = mean(ev$folds$logloss), brier = mean(ev$folds$brier))
})) %>% arrange(desc(auroc), logloss)

cat("     (2/5) Random Forest (ranger)...\n")
rf_grid <- expand.grid(mtry = c(2, 3, 4, 6), min_node_size = c(1, 3, 5, 10),
                       sample_fraction = c(0.75, 0.9), use_fe = c(FALSE, TRUE), stringsAsFactors = FALSE)
rf_tune <- bind_rows(lapply(seq_len(nrow(rf_grid)), function(g) {
  mt <- rf_grid$mtry[g]; mn <- rf_grid$min_node_size[g]; sf <- rf_grid$sample_fraction[g]; uf <- rf_grid$use_fe[g]
  ev <- eval_cv_fn(X_tr_raw, y_tr, function(Xtr, ytr, Xva, w, seed) {
    fit <- ranger(dependent.variable.name = "y",
                  data = data.frame(y = factor(ytr, levels = c(0, 1)), Xtr, check.names = FALSE),
                  num.trees = 600, mtry = mt, min.node.size = mn, sample.fraction = sf,
                  case.weights = w, probability = TRUE, num.threads = 4, seed = seed)
    predict(fit, data = data.frame(Xva, check.names = FALSE))$predictions[, "1"]
  }, use_fe = uf, resamp_subset = rep1_resamples)
  tibble(mtry = mt, min_node_size = mn, sample_fraction = sf, use_fe = uf,
         auroc = mean(ev$folds$auroc), auprc = mean(ev$folds$auprc),
         logloss = mean(ev$folds$logloss), brier = mean(ev$folds$brier))
})) %>% arrange(desc(auroc), logloss)

cat("     (3/5) XGBoost (xgboost)...\n")
xgb_grid <- expand.grid(max_depth = c(2, 3, 4), eta = c(0.03, 0.06), colsample_bytree = c(0.5, 0.8),
                        min_child_weight = c(1, 3, 5), reg_lambda = c(1, 5), nrounds = c(150, 250),
                        use_fe = c(FALSE, TRUE), stringsAsFactors = FALSE)
xgb_tune <- bind_rows(lapply(seq_len(nrow(xgb_grid)), function(g) {
  md <- xgb_grid$max_depth[g]; et <- xgb_grid$eta[g]; cs <- xgb_grid$colsample_bytree[g]
  mcw <- xgb_grid$min_child_weight[g]; rl <- xgb_grid$reg_lambda[g]; nr <- xgb_grid$nrounds[g]; uf <- xgb_grid$use_fe[g]
  ev <- eval_cv_fn(X_tr_raw, y_tr, function(Xtr, ytr, Xva, w, seed) {
    set.seed(seed)
    fit <- xgb.train(params = list(objective = "binary:logistic", eval_metric = "logloss", max_depth = md,
                                   eta = et, subsample = 0.8, colsample_bytree = cs, min_child_weight = mcw,
                                   lambda = rl, alpha = 0.2, nthread = 4),
                     data = xgb.DMatrix(Xtr, label = ytr, weight = w), nrounds = nr, verbose = 0)
    predict(fit, xgb.DMatrix(Xva))
  }, use_fe = uf, resamp_subset = rep1_resamples)
  tibble(max_depth = md, eta = et, colsample_bytree = cs, min_child_weight = mcw, reg_lambda = rl,
         nrounds = nr, use_fe = uf, auroc = mean(ev$folds$auroc), auprc = mean(ev$folds$auprc),
         logloss = mean(ev$folds$logloss), brier = mean(ev$folds$brier))
})) %>% arrange(desc(auroc), logloss)

cat("     (4/5) RBF SVM (e1071)...\n")
svm_grid <- expand.grid(cost = c(0.25, 0.5, 1, 2, 4), gamma = c(0.01, 0.03, 0.06, 0.1),
                        use_fe = c(FALSE, TRUE), stringsAsFactors = FALSE)
svm_tune <- bind_rows(lapply(seq_len(nrow(svm_grid)), function(g) {
  cc <- svm_grid$cost[g]; gm <- svm_grid$gamma[g]; uf <- svm_grid$use_fe[g]
  ev <- eval_cv_fn(X_tr_raw, y_tr, function(Xtr, ytr, Xva, w, seed) {
    set.seed(seed); mu <- colMeans(Xtr); sdv <- apply(Xtr, 2, sd); sdv[sdv == 0] <- 1
    fit <- svm(x = scale(Xtr, mu, sdv), y = factor(ytr, levels = c(0, 1)),
               kernel = "radial", cost = cc, gamma = gm, probability = TRUE, scale = FALSE)
    as.numeric(attr(predict(fit, scale(Xva, mu, sdv), probability = TRUE), "probabilities")[, "1"])
  }, use_fe = uf, resamp_subset = rep1_resamples)
  tibble(cost = cc, gamma = gm, use_fe = uf, auroc = mean(ev$folds$auroc), auprc = mean(ev$folds$auprc),
         logloss = mean(ev$folds$logloss), brier = mean(ev$folds$brier))
})) %>% arrange(desc(auroc), logloss)

cat("     (5/5) MLP Neural Net (nnet)...\n")
mlp_grid <- expand.grid(size = c(2, 4, 6), decay = c(0.1, 0.5, 1.5, 3.0),
                        use_fe = c(FALSE, TRUE), stringsAsFactors = FALSE)
mlp_tune <- bind_rows(lapply(seq_len(nrow(mlp_grid)), function(g) {
  sz <- mlp_grid$size[g]; dc <- mlp_grid$decay[g]; uf <- mlp_grid$use_fe[g]
  ev <- eval_cv_fn(X_tr_raw, y_tr, function(Xtr, ytr, Xva, w, seed) {
    set.seed(seed); mu <- colMeans(Xtr); sdv <- apply(Xtr, 2, sd); sdv[sdv == 0] <- 1
    fit <- nnet(x = scale(Xtr, mu, sdv), y = ytr, weights = w, size = sz, decay = dc,
                entropy = TRUE, maxit = 400, trace = FALSE)
    as.numeric(predict(fit, scale(Xva, mu, sdv), type = "raw"))
  }, use_fe = uf, resamp_subset = rep1_resamples)
  tibble(size = sz, decay = dc, use_fe = uf, auroc = mean(ev$folds$auroc), auprc = mean(ev$folds$auprc),
         logloss = mean(ev$folds$logloss), brier = mean(ev$folds$brier))
})) %>% arrange(desc(auroc), logloss)

fwrite(enet_tune, file.path(OUT_S3_TAB, "tune_glmnet.csv"))
fwrite(rf_tune,   file.path(OUT_S3_TAB, "tune_ranger.csv"))
fwrite(xgb_tune,  file.path(OUT_S3_TAB, "tune_xgboost.csv"))
fwrite(svm_tune,  file.path(OUT_S3_TAB, "tune_svm.csv"))
fwrite(mlp_tune,  file.path(OUT_S3_TAB, "tune_mlp.csv"))

best_params <- list(
  enet_raw = enet_tune %>% filter(!use_fe) %>% dplyr::slice(1),
  enet_fe  = enet_tune %>% filter(use_fe)  %>% dplyr::slice(1),
  rf_raw   = rf_tune   %>% filter(!use_fe) %>% dplyr::slice(1),
  rf_fe    = rf_tune   %>% filter(use_fe)  %>% dplyr::slice(1),
  xgb_raw  = xgb_tune  %>% filter(!use_fe) %>% dplyr::slice(1),
  xgb_fe   = xgb_tune  %>% filter(use_fe)  %>% dplyr::slice(1),
  svm_raw  = svm_tune  %>% filter(!use_fe) %>% dplyr::slice(1),
  svm_fe   = svm_tune  %>% filter(use_fe)  %>% dplyr::slice(1),
  mlp_raw  = mlp_tune  %>% filter(!use_fe) %>% dplyr::slice(1),
  mlp_fe   = mlp_tune  %>% filter(use_fe)  %>% dplyr::slice(1)
)
saveRDS(list(best_params = best_params, fe_params_full_train = fit_fe_params(X_tr_raw, y_tr)),
        file.path(OUT_S3_RDS, "09_tuned_params.rds"))
cat("[09] Saved tune_*.csv & 09_tuned_params.rds -> outputs/3_model_training_and_cv/\n")
