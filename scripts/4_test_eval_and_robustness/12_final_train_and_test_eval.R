#!/usr/bin/env Rscript
# ==============================================================================
# Stage 4 (Test Evaluation & Robustness) — 12_final_train_and_test_eval.R
# Outputs -> outputs/4_test_eval_and_robustness/:
#   - tables/table3_test_evaluation_all_models.csv
#   - tables/table_champion_enet_coefficients.csv
#   - rds/12_final_models_eval.rds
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

cat("[12] Training final locked models on full 80% training set (n = 1,523)...\n")
d1  <- readRDS(file.path(OUT_S1_RDS, "01_clean_data.rds"))
d3  <- readRDS(file.path(OUT_S1_RDS, "03_split_and_folds.rds"))
d6  <- readRDS(file.path(OUT_S2_RDS, "06_consensus_fs.rds"))
d9  <- readRDS(file.path(OUT_S3_RDS, "09_tuned_params.rds"))
d10 <- readRDS(file.path(OUT_S3_RDS, "10_cv_benchmark.rds"))
d11 <- readRDS(file.path(OUT_S3_RDS, "11_threshold_opt.rds"))

top15_genes <- d6$top15_genes; bp <- d9$best_params
X_tr_15 <- as.matrix(d1$df[d3$train_idx, top15_genes]); X_te_15 <- as.matrix(d1$df[d3$test_idx, top15_genes])
y_tr    <- d1$df$y_bin[d3$train_idx];                   y_te    <- d1$df$y_bin[d3$test_idx]

fe_params <- fit_fe_params(X_tr_15, y_tr, diff_cutoff = 0.5)
X_tr_fe   <- apply_fe(X_tr_15, fe_params)
X_te_fe   <- apply_fe(X_te_15, fe_params)

set.seed(GLOBAL_SEED)
fit_champ  <- cv.glmnet(X_tr_fe, y_tr, family = "binomial", alpha = bp$enet_fe$alpha, type.measure = "deviance", nfolds = 10)
p_te_champ <- as.numeric(predict(fit_champ, newx = X_te_fe, s = "lambda.min", type = "response"))

coef_vec        <- coef(fit_champ, s = "lambda.min")
champ_intercept <- as.numeric(coef_vec[1, 1])
champ_betas     <- setNames(as.numeric(coef_vec[-1, 1]), rownames(coef_vec)[-1])
stopifnot(max(abs(plogis(champ_intercept + as.numeric(X_te_fe %*% champ_betas)) - p_te_champ)) < 1e-12)

coef_tbl <- tibble(
  feature = names(champ_betas), beta = champ_betas, odds_ratio = exp(champ_betas), abs_beta = abs(champ_betas),
  train_mean = colMeans(X_tr_fe)[names(champ_betas)], train_sd = apply(X_tr_fe, 2, sd)[names(champ_betas)],
  std_effect = champ_betas * apply(X_tr_fe, 2, sd)[names(champ_betas)],
  feature_type = ifelse(grepl("^fe_", names(champ_betas)), "Engineered", "Raw mRNA")
) %>% arrange(desc(abs(std_effect)))
fwrite(coef_tbl, file.path(OUT_S4_TAB, "table_champion_enet_coefficients.csv"))

fit_gata3  <- glm(y ~ gata3, data = data.frame(y = y_tr, gata3 = X_tr_15[, "gata3"]), family = binomial())
p_te_gata3 <- as.numeric(predict(fit_gata3, newdata = data.frame(gata3 = X_te_15[, "gata3"]), type = "response"))

fit_glm15  <- glm(y ~ ., data = data.frame(y = y_tr, X_tr_15, check.names = FALSE), family = binomial())
p_te_glm15 <- as.numeric(predict(fit_glm15, newdata = data.frame(X_te_15, check.names = FALSE), type = "response"))

set.seed(GLOBAL_SEED)
fit_enet_raw  <- cv.glmnet(X_tr_15, y_tr, family = "binomial", alpha = 0.1, type.measure = "deviance", nfolds = 10)
p_te_enet_raw <- as.numeric(predict(fit_enet_raw, newx = X_te_15, s = "lambda.min", type = "response"))

fit_rf_raw <- ranger(dependent.variable.name = "y", data = data.frame(y = factor(y_tr, levels = c(0, 1)), X_tr_15, check.names = FALSE),
                     num.trees = 1000, mtry = bp$rf_raw$mtry, min.node.size = bp$rf_raw$min_node_size,
                     sample.fraction = bp$rf_raw$sample_fraction, probability = TRUE, num.threads = 4, seed = GLOBAL_SEED)
p_te_rf_raw <- predict(fit_rf_raw, data = data.frame(X_te_15, check.names = FALSE))$predictions[, "1"]

set.seed(GLOBAL_SEED)
fit_xgb_raw <- xgb.train(
  params = list(objective = "binary:logistic", eval_metric = "logloss", max_depth = bp$xgb_raw$max_depth,
                eta = bp$xgb_raw$eta, subsample = 0.8, colsample_bytree = bp$xgb_raw$colsample_bytree,
                min_child_weight = bp$xgb_raw$min_child_weight, lambda = bp$xgb_raw$reg_lambda, alpha = 0.2, nthread = 4),
  data = xgb.DMatrix(X_tr_15, label = y_tr), nrounds = bp$xgb_raw$nrounds, verbose = 0
)
p_te_xgb_raw <- predict(fit_xgb_raw, xgb.DMatrix(X_te_15))

set.seed(GLOBAL_SEED)
fit_xgb_fe <- xgb.train(
  params = list(objective = "binary:logistic", eval_metric = "logloss", max_depth = bp$xgb_fe$max_depth,
                eta = bp$xgb_fe$eta, subsample = 0.8, colsample_bytree = bp$xgb_fe$colsample_bytree,
                min_child_weight = bp$xgb_fe$min_child_weight, lambda = bp$xgb_fe$reg_lambda, alpha = 0.2, nthread = 4),
  data = xgb.DMatrix(X_tr_fe, label = y_tr), nrounds = bp$xgb_fe$nrounds, verbose = 0
)
p_te_xgb_fe <- predict(fit_xgb_fe, xgb.DMatrix(X_te_fe))

set.seed(GLOBAL_SEED); mu15 <- colMeans(X_tr_15); sd15 <- apply(X_tr_15, 2, sd)
fit_svm_raw  <- svm(x = scale(X_tr_15, mu15, sd15), y = factor(y_tr, levels = c(0, 1)), kernel = "radial",
                    cost = bp$svm_raw$cost, gamma = bp$svm_raw$gamma, probability = TRUE, scale = FALSE)
p_te_svm_raw <- as.numeric(attr(predict(fit_svm_raw, scale(X_te_15, mu15, sd15), probability = TRUE), "probabilities")[, "1"])

set.seed(GLOBAL_SEED); mufe <- colMeans(X_tr_fe); sdfe <- apply(X_tr_fe, 2, sd)
fit_mlp_fe  <- nnet(x = scale(X_tr_fe, mufe, sdfe), y = y_tr, size = bp$mlp_fe$size, decay = bp$mlp_fe$decay,
                    entropy = TRUE, maxit = 500, trace = FALSE)
p_te_mlp_fe <- as.numeric(predict(fit_mlp_fe, scale(X_te_fe, mufe, sdfe), type = "raw"))

cat("[12] Evaluating held-out test set (n = 381) with 2,000 bootstrap 95% CIs...\n")
test_preds <- list(
  "Elastic Net (Top-15 + FE) [thr=0.545]" = list(p = p_te_champ,    thr = d11$thr_oof),
  "Elastic Net (Top-15 + FE) [thr=0.500]" = list(p = p_te_champ,    thr = 0.50),
  "Elastic Net (Top-15 + FE) [thr=0.755]" = list(p = p_te_champ,    thr = d11$thr_youden),
  "Elastic Net (Raw 15)"                  = list(p = p_te_enet_raw, thr = 0.50),
  "Logistic Reg (Raw 15)"                 = list(p = p_te_glm15,    thr = 0.50),
  "MLP Neural Net (Top-15 + FE)"          = list(p = p_te_mlp_fe,   thr = 0.50),
  "RBF SVM (Raw 15)"                      = list(p = p_te_svm_raw,  thr = 0.50),
  "Random Forest (Raw 15)"                = list(p = p_te_rf_raw,   thr = 0.50),
  "XGBoost (Raw 15)"                      = list(p = p_te_xgb_raw,  thr = 0.50),
  "XGBoost (Top-15 + FE)"                 = list(p = p_te_xgb_fe,   thr = 0.50),
  "GATA3-only GLM"                        = list(p = p_te_gata3,    thr = 0.50)
)
roc_champ <- pROC::roc(y_te, p_te_champ, quiet = TRUE, direction = "<")

test_rows <- bind_rows(lapply(names(test_preds), function(nm) {
  pr <- test_preds[[nm]]$p; th <- test_preds[[nm]]$thr
  ms <- calc_all_metrics(y_te, pr, th); ci <- bootstrap_ci(y_te, pr, th, B = 2000, seed = GLOBAL_SEED)
  dl <- if (max(abs(pr - p_te_champ)) < 1e-12) NA_real_ else
    pROC::roc.test(roc_champ, pROC::roc(y_te, pr, quiet = TRUE, direction = "<"), method = "delong")$p.value
  tibble(
    model = nm, threshold = th,
    auroc = ms["auroc"], auroc_lo = ci$lo["auroc"], auroc_hi = ci$hi["auroc"],
    auprc_pos = ms["auprc_pos"], auprc_pos_lo = ci$lo["auprc_pos"], auprc_pos_hi = ci$hi["auprc_pos"],
    auprc_neg = ms["auprc_neg"], auprc_neg_lo = ci$lo["auprc_neg"], auprc_neg_hi = ci$hi["auprc_neg"],
    brier = ms["brier"], brier_lo = ci$lo["brier"], brier_hi = ci$hi["brier"], logloss = ms["logloss"],
    accuracy = ms["accuracy"], acc_lo = ci$lo["accuracy"], acc_hi = ci$hi["accuracy"],
    bal_accuracy = ms["bal_accuracy"], bal_acc_lo = ci$lo["bal_accuracy"], bal_acc_hi = ci$hi["bal_accuracy"],
    sensitivity = ms["sensitivity"], sens_lo = ci$lo["sensitivity"], sens_hi = ci$hi["sensitivity"],
    specificity = ms["specificity"], spec_lo = ci$lo["specificity"], spec_hi = ci$hi["specificity"],
    ppv = ms["ppv"], npv = ms["npv"], f1_pos = ms["f1_pos"], f1_neg = ms["f1_neg"],
    macro_f1 = ms["macro_f1"], macro_f1_lo = ci$lo["macro_f1"], macro_f1_hi = ci$hi["macro_f1"],
    mcc = ms["mcc"], mcc_lo = ci$lo["mcc"], mcc_hi = ci$hi["mcc"], delong_p_vs_champ = dl
  )
}))
fwrite(test_rows, file.path(OUT_S4_TAB, "table3_test_evaluation_all_models.csv"))

logit_p      <- qlogis(pmin(pmax(p_te_champ, 1e-6), 1 - 1e-6))
cal_fit      <- glm(y_te ~ logit_p, family = binomial())
cal_int_only <- glm(y_te ~ offset(logit_p), family = binomial())

oof_champ <- d10$cv_oof_df %>% filter(model == "Elastic Net (Top-15 + FE)") %>%
  group_by(train_row, y_true) %>% summarise(p = mean(prob), .groups = "drop") %>% arrange(train_row)
oof_gata3 <- d10$cv_oof_df %>% filter(model == "GATA3-only GLM") %>%
  group_by(train_row, y_true) %>% summarise(p = mean(prob), .groups = "drop") %>% arrange(train_row)
dl_oof <- pROC::roc.test(pROC::roc(oof_champ$y_true, oof_champ$p, quiet = TRUE, direction = "<"),
                         pROC::roc(oof_gata3$y_true, oof_gata3$p, quiet = TRUE, direction = "<"), method = "delong")

saveRDS(list(
  champion_model_name = "Elastic Net (Top-15 + FE)", champion_glmnet = fit_champ,
  champion_intercept = champ_intercept, champion_betas = champ_betas, coef_tbl = coef_tbl,
  fe_params = fe_params, top15_genes = top15_genes, fe_feature_names = colnames(X_tr_fe),
  thr_oof = d11$thr_oof, thr_youden = d11$thr_youden,
  competitor_models = list(gata3 = fit_gata3, glm15 = fit_glm15, enet_raw = fit_enet_raw,
                           rf_raw = fit_rf_raw, xgb_raw = fit_xgb_raw, xgb_fe = fit_xgb_fe,
                           svm_raw = fit_svm_raw, mlp_fe = fit_mlp_fe),
  test_probs = list(champ = p_te_champ, enet_raw = p_te_enet_raw, glm15 = p_te_glm15,
                    mlp_fe = p_te_mlp_fe, svm_raw = p_te_svm_raw, rf_raw = p_te_rf_raw,
                    xgb_raw = p_te_xgb_raw, xgb_fe = p_te_xgb_fe, gata3 = p_te_gata3),
  X_tr_15 = X_tr_15, X_te_15 = X_te_15, X_tr_fe = X_tr_fe, X_te_fe = X_te_fe,
  y_tr = y_tr, y_te = y_te, test_rows = test_rows,
  cal_intercept = as.numeric(coef(cal_int_only)[1]), cal_slope = as.numeric(coef(cal_fit)[2]),
  oof_delong_vs_gata3 = list(auc_champ = as.numeric(dl_oof$estimate[1]), auc_gata3 = as.numeric(dl_oof$estimate[2]),
                             z = as.numeric(dl_oof$statistic), p_value = dl_oof$p.value)
), file.path(OUT_S4_RDS, "12_final_models_eval.rds"))

cat(sprintf("[12] Champion Test AUROC = %.4f (%.4f-%.4f) | Acc = %.2f%% | BalAcc = %.2f%% | OOF DeLong p = %.2e\n",
            test_rows$auroc[1], test_rows$auroc_lo[1], test_rows$auroc_hi[1],
            100 * test_rows$accuracy[1], 100 * test_rows$bal_accuracy[1], dl_oof$p.value))
