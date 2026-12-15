#!/usr/bin/env Rscript
# ==============================================================================
# Stage 4 (Test Evaluation & Robustness) — 13_plot_fig3_benchmark_and_test.R
# Output -> outputs/4_test_eval_and_robustness/figures/fig3_model_benchmark_evaluation.{png,pdf}
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(pROC)
  library(precrec)
})
source(file.path(Sys.getenv("BIO215_ROOT", "."), "scripts", "0_utils", "00_config_and_utils.R"))

cat("[13] Generating Figure 3 (Dev + Nested CV & Held-Out Test Evaluation)...\n")
d10 <- readRDS(file.path(OUT_S3_RDS, "10_cv_benchmark.rds"))
d12 <- readRDS(file.path(OUT_S4_RDS, "12_final_models_eval.rds"))

cv_ord <- d10$cv_summary %>% arrange(auroc_mean) %>% pull(model)
cv_folds_plot <- d10$cv_folds_df %>% mutate(model = factor(model, levels = cv_ord), is_champ = model == "Elastic Net (Top-15 + FE)")
nested_pts    <- d10$nested_bench_summary %>% filter(model %in% cv_ord) %>% mutate(model = factor(model, levels = cv_ord))

p3a <- ggplot(cv_folds_plot, aes(x = model, y = auroc, fill = is_champ)) +
  geom_boxplot(width = 0.62, outlier.shape = NA, alpha = 0.85, linewidth = 0.45) +
  geom_jitter(width = 0.14, size = 0.95, alpha = 0.50, color = "#212529") +
  geom_point(data = nested_pts, aes(x = model, y = auroc_mean), inherit.aes = FALSE, shape = 18, size = 3.0, color = PAL_NEG) +
  coord_flip(ylim = c(0.958, 1.000)) +
  scale_fill_manual(values = c("FALSE" = "#ADB5BD", "TRUE" = PAL_POS), guide = "none") +
  labs(title = "Dev 5×3 CV & Fixed-Panel Nested CV",
       subtitle = "Boxes = dev 5×3 CV (Rep1 overlap); red diamond = fixed-Top15 nested CV",
       x = NULL, y = "Cross-Validated AUROC") +
  theme_pub(9.3) + theme(axis.text.y = element_text(size = 7.9))

y_te <- d12$y_te; tp <- d12$test_probs; thr_oof <- d12$thr_oof
curve_models <- list("Elastic Net (Top-15+FE)" = tp$champ, "Random Forest (Raw 15)" = tp$rf_raw,
                     "XGBoost (Raw 15)" = tp$xgb_raw, "RBF SVM (Raw 15)" = tp$svm_raw,
                     "MLP (Top-15+FE)" = tp$mlp_fe,   "GATA3-only GLM" = tp$gata3)
curve_cols <- c("Elastic Net (Top-15+FE)" = PAL_POS, "Random Forest (Raw 15)" = PAL_ACC,
                "XGBoost (Raw 15)" = PAL_NEG, "RBF SVM (Raw 15)" = PAL_PUR,
                "MLP (Top-15+FE)" = PAL_AMB,  "GATA3-only GLM" = "#6C757D")

roc_df <- bind_rows(lapply(names(curve_models), function(nm) {
  r <- pROC::roc(y_te, curve_models[[nm]], quiet = TRUE, direction = "<")
  tibble(model = nm, lbl = sprintf("%s (%.4f)", nm, as.numeric(pROC::auc(r))),
         fpr = rev(1 - r$specificities), tpr = rev(r$sensitivities))
}))
roc_ord <- unique(roc_df$lbl); roc_df$lbl <- factor(roc_df$lbl, levels = roc_ord)

p3b <- ggplot(roc_df, aes(x = fpr, y = tpr, color = lbl, linetype = grepl("GATA3", model), linewidth = grepl("Elastic", model))) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "#ADB5BD") +
  geom_line(alpha = 0.92) + scale_color_manual(values = setNames(curve_cols[names(curve_models)], roc_ord), name = "Model (AUROC)") +
  scale_linetype_manual(values = c("FALSE" = "solid", "TRUE" = "dashed"), guide = "none") +
  scale_linewidth_manual(values = c("FALSE" = 0.7, "TRUE" = 1.15), guide = "none") +
  labs(title = "Test-Set ROC Curves (n = 381)", subtitle = "Primary final eval (DeLong p = 0.24–0.70 across multi-gene)",
       x = "False Positive Rate (1 − Specificity)", y = "True Positive Rate (Sensitivity)") +
  theme_pub(9.3) + theme(legend.position = "inside", legend.position.inside = c(0.60, 0.28),
                         legend.text = element_text(size = 7.2), legend.title = element_text(size = 7.6),
                         legend.key.height = unit(0.34, "cm"))

make_prc_df <- function(y_bin, prob_list, flip = FALSE) {
  bind_rows(lapply(names(prob_list), function(nm) {
    yv <- if (flip) 1L - y_bin else y_bin; pv <- if (flip) 1 - prob_list[[nm]] else prob_list[[nm]]
    mm <- evalmod(scores = pv, labels = yv, mode = "rocprc")
    av <- auc(mm)$aucs[auc(mm)$curvetypes == "PRC"]
    cdf <- as.data.frame(mm) %>% filter(type == "PRC")
    tibble(model = nm, lbl = sprintf("%s (%.4f)", nm, av), recall = cdf$x, precision = cdf$y)
  }))
}

prc_pos <- make_prc_df(y_te, curve_models, FALSE); p_ord <- unique(prc_pos$lbl); prc_pos$lbl <- factor(prc_pos$lbl, levels = p_ord)
p3c <- ggplot(prc_pos, aes(x = recall, y = precision, color = lbl, linetype = grepl("GATA3", model), linewidth = grepl("Elastic", model))) +
  geom_hline(yintercept = mean(y_te), linetype = "dotted", color = "#6C757D") +
  geom_line(alpha = 0.92) + scale_color_manual(values = setNames(curve_cols[names(curve_models)], p_ord), name = "Model (AUPRC)") +
  scale_linetype_manual(values = c("FALSE" = "solid", "TRUE" = "dashed"), guide = "none") +
  scale_linewidth_manual(values = c("FALSE" = 0.7, "TRUE" = 1.15), guide = "none") +
  coord_cartesian(ylim = c(0.70, 1.005)) +
  labs(title = "Test-Set PRC: ER+ Class", subtitle = sprintf("Prevalence baseline = %.3f (292 / 381)", mean(y_te)),
       x = "Recall (Sensitivity)", y = "Precision (PPV)") +
  theme_pub(9.3) + theme(legend.position = "inside", legend.position.inside = c(0.42, 0.28),
                         legend.text = element_text(size = 7.2), legend.title = element_text(size = 7.6),
                         legend.key.height = unit(0.34, "cm"))

prc_neg <- make_prc_df(y_te, curve_models, TRUE); n_ord <- unique(prc_neg$lbl); prc_neg$lbl <- factor(prc_neg$lbl, levels = n_ord)
p3d <- ggplot(prc_neg, aes(x = recall, y = precision, color = lbl, linetype = grepl("GATA3", model), linewidth = grepl("Elastic", model))) +
  geom_hline(yintercept = mean(1 - y_te), linetype = "dotted", color = "#6C757D") +
  geom_line(alpha = 0.92) + scale_color_manual(values = setNames(curve_cols[names(curve_models)], n_ord), name = "Model (AUPRC)") +
  scale_linetype_manual(values = c("FALSE" = "solid", "TRUE" = "dashed"), guide = "none") +
  scale_linewidth_manual(values = c("FALSE" = 0.7, "TRUE" = 1.15), guide = "none") +
  coord_cartesian(ylim = c(0.15, 1.01)) +
  labs(title = "Test-Set PRC: ER− Minority Class", subtitle = sprintf("Strict baseline = %.3f (89 / 381)", mean(1 - y_te)),
       x = "Recall (ER− Specificity)", y = "Precision (NPV)") +
  theme_pub(9.3) + theme(legend.position = "inside", legend.position.inside = c(0.42, 0.30),
                         legend.text = element_text(size = 7.2), legend.title = element_text(size = 7.6),
                         legend.key.height = unit(0.34, "cm"))

cm_df <- tibble(
  Actual = factor(ifelse(y_te == 1L, "Positive", "Negative"), levels = c("Negative", "Positive")),
  Predicted = factor(ifelse(tp$champ >= thr_oof, "Positive", "Negative"), levels = c("Positive", "Negative"))
) %>% count(Actual, Predicted, .drop = FALSE) %>% group_by(Actual) %>%
  mutate(pct = 100 * n / sum(n), lbl = sprintf("%d\n(%.1f%%)", n, pct)) %>% ungroup()

p3e <- ggplot(cm_df, aes(x = Actual, y = Predicted, fill = pct)) +
  geom_tile(color = "white", linewidth = 1.2) +
  geom_text(aes(label = lbl, color = pct > 50), size = 4.6, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = c("FALSE" = "#212529", "TRUE" = "white")) +
  scale_fill_gradient(low = "#F1F3F5", high = PAL_POS, limits = c(0, 100)) +
  labs(title = sprintf("Champion Confusion Matrix (thr = %.3f)", thr_oof),
       subtitle = "Acc = 96.85% | BalAcc = 97.16% | Macro-F1 = 0.957",
       x = "Actual ER Status", y = "Predicted ER Status") +
  theme_pub(9.3) + theme(panel.grid = element_blank(), legend.position = "none", axis.text = element_text(face = "bold", size = 10))

cal_bins <- tibble(y = y_te, p = tp$champ) %>%
  mutate(bin = cut(p, breaks = c(-0.001, 0.05, 0.25, 0.5, 0.75, 0.95, 1.001), include.lowest = TRUE)) %>%
  group_by(bin) %>% summarise(n = n(), mean_p = mean(p), obs_rate = mean(y),
                              se = sqrt(pmax(obs_rate * (1 - obs_rate), 1e-4) / n), .groups = "drop")

p3f <- ggplot(cal_bins, aes(x = mean_p, y = obs_rate)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#6C757D") +
  geom_errorbar(aes(ymin = pmax(0, obs_rate - 1.96 * se), ymax = pmin(1, obs_rate + 1.96 * se)), width = 0.025, color = PAL_POS, linewidth = 0.6) +
  geom_line(color = PAL_POS, linewidth = 0.85) + geom_point(aes(size = n), color = PAL_POS, alpha = 0.9) +
  scale_size_continuous(range = c(2.2, 6.5), name = "Bin n") + coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "Champion Probability Calibration",
       subtitle = sprintf("Brier = 0.0224 | Intercept = %.2f | Slope = %.2f", d12$cal_intercept, d12$cal_slope),
       x = "Mean Predicted P(ER+)", y = "Observed ER+ Proportion") +
  theme_pub(9.3) + theme(legend.position = "inside", legend.position.inside = c(0.82, 0.26), legend.key.size = unit(0.32, "cm"))

p_fig3 <- (p3a | p3b | p3c) / (p3d | p3e | p3f) +
  plot_annotation(tag_levels = "A", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold", size = 12))
save_fig(p_fig3, "fig3_model_benchmark_evaluation", width = 14.0, height = 8.8, out_dir = OUT_S4_FIG)
