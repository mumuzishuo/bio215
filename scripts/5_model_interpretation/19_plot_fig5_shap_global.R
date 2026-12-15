#!/usr/bin/env Rscript
# ==============================================================================
# Stage 5 (Model Interpretation) — 19_plot_fig5_shap_global.R
# Output -> outputs/5_model_interpretation/figures/fig5_shap_global_and_concordance.{png,pdf}
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(shapviz)
})
source(file.path(Sys.getenv("BIO215_ROOT", "."), "scripts", "0_utils", "00_config_and_utils.R"))

cat("[19] Generating Figure 5 (Permutation Importance, Dual SHAP & Concordance)...\n")
d12 <- readRDS(file.path(OUT_S4_RDS, "12_final_models_eval.rds"))
d18 <- readRDS(file.path(OUT_S5_RDS, "18_shap.rds"))

pretty_fe <- function(x) {
  dplyr::recode(x,
    fe_luminal_score = "FE: Luminal module", fe_basal_score = "FE: Basal module",
    fe_luminal_basal_diff = "FE: Luminal−Basal diff", fe_steroid_balance = "FE: Steroid balance",
    fe_cellcycle_rtk = "FE: Cell-cycle/RTK", fe_apocrine_interact = "FE: AR × ERBB2",
    fe_panel_sd = "FE: Panel SD", .default = toupper(x)
  )
}

perm_df <- d18$perm_raw %>%
  mutate(gene_lbl = factor(toupper(gene), levels = rev(toupper(gene))),
         hi_grp = ifelse(gene %in% c("ar", "erbb2"), "Apocrine interaction pair", "Other panel gene"))

p5a <- ggplot(perm_df, aes(x = gene_lbl, y = d_logloss_mean, fill = hi_grp)) +
  geom_col(width = 0.68, alpha = 0.9) +
  geom_errorbar(aes(ymin = d_logloss_mean - d_logloss_sd, ymax = d_logloss_mean + d_logloss_sd),
                width = 0.25, linewidth = 0.45, color = "#212529") +
  coord_flip() +
  scale_fill_manual(values = c("Other panel gene" = PAL_POS, "Apocrine interaction pair" = "#8E44AD"), name = NULL) +
  labs(title = "End-to-End Test Permutation Importance", subtitle = "100 permutations per raw gene before FE (mean ΔLogLoss ± SD)",
       x = NULL, y = "Log-Loss Increase (ΔLogLoss)") +
  theme_pub(9.8) + theme(legend.position = "inside", legend.position.inside = c(0.66, 0.16), axis.text.y = element_text(face = "bold"))

S_en <- d18$S_enet_te; X_en <- as.data.frame(d12$X_te_fe[, colnames(S_en)])
colnames(S_en) <- pretty_fe(colnames(S_en)); colnames(X_en) <- pretty_fe(colnames(X_en))
sv_en_pretty <- shapviz(S_en, X = X_en, baseline = d18$phi0_enet)

p5b <- sv_importance(sv_en_pretty, kind = "beeswarm", max_display = 16, size = 1.1, alpha = 0.65) +
  labs(title = "Champion Exact Linear SHAP (Top 16)", subtitle = "Elastic Net (22 features, test set n = 381, log-odds scale)",
       x = "SHAP value (impact on log-odds of ER+)") +
  theme_pub(9.5) + theme(axis.text.y = element_text(face = "bold", size = 8.2))

S_xg <- d18$S_xgb_te; X_xg <- as.data.frame(d12$X_te_15)
colnames(S_xg) <- toupper(colnames(S_xg)); colnames(X_xg) <- toupper(colnames(X_xg))
sv_xg_pretty <- shapviz(S_xg, X = X_xg, baseline = d18$phi0_xgb)

p5c <- sv_importance(sv_xg_pretty, kind = "beeswarm", max_display = 15, size = 1.1, alpha = 0.65) +
  labs(title = "XGBoost Native TreeSHAP Cross-Check", subtitle = "Exact TreeSHAP on Raw 15 genes (nonlinear reference)",
       x = "SHAP value (impact on log-odds of ER+)") +
  theme_pub(9.5) + theme(axis.text.y = element_text(face = "bold", size = 8.4))

ic <- d18$imp_compare %>% mutate(lbl = toupper(gene), hi = ifelse(gene %in% c("ar", "erbb2"), "Apocrine pair", "Panel gene"))
p5d <- ggplot(ic, aes(x = enet_collapsed_mean_abs_shap, y = xgb_mean_abs_shap, color = hi)) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, color = "#6C757D", fill = "#E9ECEF", linetype = "dashed", linewidth = 0.55) +
  geom_point(size = 2.8) +
  geom_text_repel(aes(label = lbl), size = 3.0, fontface = "bold", box.padding = 0.45, point.padding = 0.25, seed = GLOBAL_SEED, show.legend = FALSE) +
  scale_color_manual(values = c("Panel gene" = PAL_POS, "Apocrine pair" = "#8E44AD"), name = NULL) +
  annotate("label", x = 0.04, y = max(ic$xgb_mean_abs_shap) * 0.93, hjust = 0, size = 3.05, fill = "#FFFDF7",
           label = sprintf("Spearman rho = %.3f\np < 1e-7", d18$cor_stats$enet_vs_xgb["rho"])) +
  labs(title = "Cross-Model SHAP Concordance", subtitle = "Linear collapsed SHAP vs nonlinear XGBoost TreeSHAP",
       x = "Elastic Net Mean |SHAP| (collapsed, log-odds)", y = "XGBoost Mean |TreeSHAP| (log-odds)") +
  theme_pub(9.8) + theme(legend.position = "inside", legend.position.inside = c(0.76, 0.14))

p_fig5 <- (p5a | p5b) / (p5c | p5d) +
  plot_annotation(tag_levels = "A", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold", size = 12))
save_fig(p_fig5, "fig5_shap_global_and_concordance", width = 13.4, height = 10.0, out_dir = OUT_S5_FIG)
