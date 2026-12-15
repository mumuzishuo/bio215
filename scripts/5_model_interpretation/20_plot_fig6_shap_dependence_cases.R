#!/usr/bin/env Rscript
# ==============================================================================
# Stage 5 (Model Interpretation) — 20_plot_fig6_shap_dependence_cases.R
# Output -> outputs/5_model_interpretation/figures/fig6_shap_dependence_and_cases.{png,pdf}
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(shapviz)
})
source(file.path(Sys.getenv("BIO215_ROOT", "."), "scripts", "0_utils", "00_config_and_utils.R"))

cat("[20] Generating Figure 6 (Nonlinear TreeSHAP Dependence & 4 Waterfall Cases)...\n")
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

S_en <- d18$S_enet_te; X_en <- as.data.frame(d12$X_te_fe[, colnames(S_en)])
colnames(S_en) <- pretty_fe(colnames(S_en)); colnames(X_en) <- pretty_fe(colnames(X_en))
sv_en_pretty <- shapviz(S_en, X = X_en, baseline = d18$phi0_enet)

S_xg <- d18$S_xgb_te; X_xg <- as.data.frame(d12$X_te_15)
colnames(S_xg) <- toupper(colnames(S_xg)); colnames(X_xg) <- toupper(colnames(X_xg))
sv_xg_pretty <- shapviz(S_xg, X = X_xg, baseline = d18$phi0_xgb)

p6a <- sv_dependence(sv_xg_pretty, v = "GATA3", color_var = "IGF1R", size = 1.4, alpha = 0.78) +
  labs(title = "GATA3 Dependence (× IGF1R)", y = "TreeSHAP (GATA3)") + theme_pub(9.0)
p6b <- sv_dependence(sv_xg_pretty, v = "AR",    color_var = "ERBB2", size = 1.4, alpha = 0.78) +
  labs(title = "AR Dependence (× ERBB2 Apocrine)", y = "TreeSHAP (AR)") + theme_pub(9.0)
p6c <- sv_dependence(sv_xg_pretty, v = "ERBB2", color_var = "AR",    size = 1.4, alpha = 0.78) +
  labs(title = "ERBB2 Dependence (× AR)", y = "TreeSHAP (ERBB2)") + theme_pub(9.0)
p6d <- sv_dependence(sv_xg_pretty, v = "MAPT",  color_var = "CDK6",  size = 1.4, alpha = 0.78) +
  labs(title = "MAPT Dependence (× CDK6)", y = "TreeSHAP (MAPT)") + theme_pub(9.0)

cs <- d18$case_summary
make_wf <- function(row_i, title_txt, sub_txt) {
  suppressMessages(
    sv_waterfall(sv_en_pretty, row_id = row_i, max_display = 9,
                 fill_colors = c(PAL_POS, PAL_NEG), annotation_size = 2.4) +
      coord_cartesian(clip = "off") +
      labs(title = title_txt, subtitle = sub_txt) +
      theme_pub(8.6) + theme(axis.text.y = element_text(size = 7.6, face = "bold"),
                             plot.margin = margin(6, 16, 6, 8))
  )
}
p6e <- make_wf(cs$test_row_idx[1], sprintf("TP: Patient #%d (LumA)",  cs$patient_id[1]), sprintf("Cur: + | IHC: + | P(ER+) = %.4f", cs$prob_pos[1]))
p6f <- make_wf(cs$test_row_idx[2], sprintf("TN: Patient #%d (Basal)", cs$patient_id[2]), sprintf("Cur: − | IHC: − | P(ER+) = %.4f", cs$prob_pos[2]))
p6g <- make_wf(cs$test_row_idx[3], sprintf("FP: Patient #%d (Her2)",  cs$patient_id[3]), sprintf("Cur: − | IHC: + (matches!) | P = %.3f", cs$prob_pos[3]))
p6h <- make_wf(cs$test_row_idx[4], sprintf("FN: Patient #%d (Basal)", cs$patient_id[4]), sprintf("Cur: + | IHC: + | PR− | P = %.4f", cs$prob_pos[4]))

p_fig6 <- (p6a | p6b | p6c | p6d) / (p6e | p6f | p6g | p6h) +
  plot_layout(heights = c(1, 1.25)) +
  plot_annotation(tag_levels = "A", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold", size = 11.5))
save_fig(p_fig6, "fig6_shap_dependence_and_cases", width = 16.0, height = 8.8, out_dir = OUT_S5_FIG)
