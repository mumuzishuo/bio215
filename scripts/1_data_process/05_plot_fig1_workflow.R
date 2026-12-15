#!/usr/bin/env Rscript
# ==============================================================================
# Stage 1 (Data Process) — 05_plot_fig1_workflow.R
# Output -> outputs/1_data_process/figures/fig1_workflow_diagram.{png,pdf}
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(ggplot2)
})
source(file.path(Sys.getenv("BIO215_ROOT", "."), "scripts", "0_utils", "00_config_and_utils.R"))

cat("[05] Generating Figure 1 (Methodological Workflow Diagram)...\n")

boxes <- tibble(
  id = 1:10,
  xmin = c(0.4, 3.6, 7.0,   0.4, 3.6, 6.8, 10.0,   0.4, 4.1, 7.8),
  xmax = c(3.1, 6.4, 12.6,  3.1, 6.3, 9.5, 12.6,   3.5, 7.2, 12.6),
  ymin = c(6.7, 6.7, 6.7,   4.3, 4.3, 4.3, 4.3,    1.9, 1.9, 1.9),
  ymax = c(8.2, 8.2, 8.2,   5.8, 5.8, 5.8, 5.8,    3.4, 3.4, 3.4),
  fill = c("#E7F1FA", "#FDECE6", "#E6F4F1",
           "#E7F1FA", "#FFF4E0", "#FFF4E0", "#E7F1FA",
           "#E6F4F1", "#F3E8F3", "#E6F4F1"),
  border = c("#0072B2", "#D55E00", "#009E73",
             "#0072B2", "#E69F00", "#E69F00", "#0072B2",
             "#009E73", "#8E44AD", "#009E73"),
  title = c("1. Raw METABRIC Data", "2. Label-Leakage Audit", "3. Stratified 80/20 Split (seed = 2026)",
            "4. Consensus Selection", "5. Nested CV Elbow", "6. Feature Engineering", "7. CV & Threshold",
            "8. Held-Out Test (n=381)", "9. Exploratory & Cohort Checks", "10. Model Interpretation"),
  body = c(
    "n = 1,904 patients\n693 cols (31 clinical,\n489 mRNA, 173 *_mut)\nPre-std z-scores (SD=1.0003)",
    "Drop 30 clinical cols:\nIHC, PAM50, therapy,\nsurvival (label-leakage).\nKeep 489 mRNA z-scores",
    "Training Set: n = 1,523 (ER+: 1,167 [76.6%], ER-: 356)\nIndependent Test Set: n = 381 (ER+: 292 [76.6%], ER-: 89)\nNote: esr1, foxa1, pgr absent from 489-gene panel",
    "Train-only 5×3 CV:\nWilcoxon + LASSO +\nRF Perm + XGB Gain\n+ Boruta (85 confirmed)",
    "Outer 5-fold re-ranking\nK = 1 to 489 genes\nSelect Top-15 panel\n(96.9% dim. reduction)",
    "7 in-fold bio-features:\nluminal/basal scores,\nsteroid balance, ar×erbb2,\ncell-cycle, panel SD",
    "Fixed-Panel Nested CV +\n5×3 Dev CV (7 families)\nLock Elastic Net (α=0.1)\nDev OOF thr = 0.545",
    "Primary Final Evaluation:\nElastic Net (Top-15 + FE)\n2,000 bootstrap 95% CIs\nDeLong test & calibration",
    "Post-hoc ablations (BH/Holm)\nInternal cohort-held-out (1–5)\n(full-pipeline strict mode)\nClinical IHC concordance",
    "Permutation (B = 100)\nExact Linear SHAP (22)\nXGBoost TreeSHAP (ρ=0.95)\n4 Waterfall case studies"
  )
) %>% mutate(cx = (xmin + xmax) / 2, cy = (ymin + ymax) / 2)

arrows_df <- tibble(
  x    = c(3.1, 6.4, 3.1, 6.3, 9.5, 1.95, 5.65, 10.2),
  y    = c(7.45, 7.45, 5.05, 5.05, 5.05, 3.88, 3.88, 3.88),
  xend = c(3.6, 7.0, 3.6, 6.8, 10.0, 1.95, 5.65, 10.2),
  yend = c(7.45, 7.45, 5.05, 5.05, 5.05, 3.4, 3.4, 3.4)
)

p_fig1 <- ggplot() +
  annotate("rect", xmin = 0.15, xmax = 12.85, ymin = 6.48, ymax = 8.55, fill = "#F8F9FA", color = "#DEE2E6", linetype = "dashed") +
  annotate("rect", xmin = 0.15, xmax = 12.85, ymin = 4.08, ymax = 6.12, fill = "#FFFDF7", color = "#DEE2E6", linetype = "dashed") +
  annotate("rect", xmin = 0.15, xmax = 12.85, ymin = 1.68, ymax = 3.72, fill = "#F7FCF9", color = "#DEE2E6", linetype = "dashed") +
  annotate("text", x = 0.35, y = 8.40, label = "PHASE I — DATA AUDIT & STRICT SPLITTING", hjust = 0, fontface = "bold", size = 2.7, color = "#495057") +
  annotate("text", x = 2.05, y = 5.98, label = "PHASE II — SUPERVISED TRAINING STEPS RESTRICTED STRICTLY TO 80% TRAINING SET", hjust = 0, fontface = "bold", size = 2.65, color = "#8A6D1B") +
  annotate("text", x = 2.20, y = 3.58, label = "PHASE III — INDEPENDENT TEST EVALUATION, ROBUSTNESS & INTERPRETATION", hjust = 0, fontface = "bold", size = 2.65, color = "#0B6E4F") +
  annotate("segment", x = 1.95, xend = 11.3, y = 3.88, yend = 3.88, color = "#343A40", linewidth = 0.7) +
  annotate("segment", x = 11.3, xend = 11.3, y = 4.3,  yend = 3.88, color = "#343A40", linewidth = 0.7) +
  geom_segment(data = arrows_df, aes(x = x, y = y, xend = xend, yend = yend),
               color = "#343A40", linewidth = 0.7, arrow = arrow(length = unit(0.16, "cm"), type = "closed")) +
  annotate("segment", x = 9.0,  xend = 9.0,  y = 6.7,  yend = 6.28, color = "#343A40", linewidth = 0.7) +
  annotate("segment", x = 9.0,  xend = 1.75, y = 6.28, yend = 6.28, color = "#343A40", linewidth = 0.7) +
  annotate("segment", x = 1.75, xend = 1.75, y = 6.28, yend = 5.8,  color = "#343A40", linewidth = 0.7,
           arrow = arrow(length = unit(0.16, "cm"), type = "closed")) +
  annotate("segment", x = 12.6, xend = 13.02, y = 7.45, yend = 7.45, color = "#009E73", linewidth = 0.75, linetype = "dashed") +
  annotate("segment", x = 13.02, xend = 13.02, y = 7.45, yend = 2.65, color = "#009E73", linewidth = 0.75, linetype = "dashed") +
  annotate("segment", x = 13.02, xend = 12.6, y = 2.65, yend = 2.65, color = "#009E73", linewidth = 0.75, linetype = "dashed",
           arrow = arrow(length = unit(0.14, "cm"), type = "closed")) +
  annotate("text", x = 13.30, y = 5.05, label = "Locked Test Set (n = 381)", angle = 90, size = 2.65, fontface = "italic", color = "#0B6E4F") +
  geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill, color = border),
            linewidth = 0.85, show.legend = FALSE) +
  scale_fill_identity() + scale_color_identity() +
  geom_text(data = boxes, aes(x = cx, y = ymax - 0.25, label = title, color = border),
            fontface = "bold", size = 3.1, vjust = 1, show.legend = FALSE) +
  geom_text(data = boxes, aes(x = cx, y = (ymin + ymax - 0.34) / 2, label = body),
            size = 2.55, lineheight = 1.15, color = "#212529") +
  labs(title = "Methodological Workflow for METABRIC Transcriptomic ER Status Prediction",
       subtitle = "All supervised steps (DE, feature selection, FE fitting, tuning, OOF threshold) restricted to the 80% training set; raw CSV provides pre-standardized mRNA z-scores.") +
  coord_cartesian(xlim = c(0, 13.75), ylim = c(1.50, 8.70), expand = FALSE) +
  theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 13.5, hjust = 0.5, margin = margin(t = 8, b = 3)),
        plot.subtitle = element_text(size = 9.0, color = "#495057", hjust = 0.5, margin = margin(b = 8)),
        plot.background = element_rect(fill = "white", color = NA),
        plot.margin = margin(4, 10, 6, 4))

save_fig(p_fig1, "fig1_workflow_diagram", width = 12.6, height = 5.8, out_dir = OUT_S1_FIG)
