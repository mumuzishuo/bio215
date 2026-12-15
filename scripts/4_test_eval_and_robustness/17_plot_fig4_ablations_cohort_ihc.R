#!/usr/bin/env Rscript
# ==============================================================================
# Stage 4 (Test Evaluation & Robustness) — 17_plot_fig4_ablations_cohort_ihc.R
# Output -> outputs/4_test_eval_and_robustness/figures/fig4_ablations_loco_subgroups.{png,pdf}
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})
source(file.path(Sys.getenv("BIO215_ROOT", "."), "scripts", "0_utils", "00_config_and_utils.R"))

cat("[17] Generating Figure 4 (Exploratory Ablations, Internal Cohort-Held-Out, Subgroups & IHC)...\n")
d12 <- readRDS(file.path(OUT_S4_RDS, "12_final_models_eval.rds"))
d14 <- readRDS(file.path(OUT_S4_RDS, "14_ablation.rds"))
d15 <- readRDS(file.path(OUT_S4_RDS, "15_cohort_heldout.rds"))
d16 <- readRDS(file.path(OUT_S4_RDS, "16_ihc_subgroups.rds"))

thr_oof <- d12$thr_oof
abl <- d14$ablation_tbl %>% mutate(short_lbl = c(
  "GATA3 only (1)", "Top-5 raw (5)", "No-Top2: -GATA3/-MAPT (13)", "No-GATA3 raw (14)", "No-GATA3 + FE (21)",
  "Top-15 raw (15)", "Champion: Top-15 + FE (22)", "Top-15+FE + 15 mut (38)", "All mRNA genes (489)", "All mRNA + mut (662)"
))
abl$short_lbl <- factor(abl$short_lbl, levels = rev(abl$short_lbl))
abl_long <- bind_rows(
  abl %>% transmute(short_lbl, Split = "Test Set (95% CI)", auc = test_auroc, lo = test_auroc_lo, hi = test_auroc_hi),
  abl %>% transmute(short_lbl, Split = "Dev 5×3 CV (mean ± SD)", auc = cv_auroc_mean, lo = cv_auroc_mean - cv_auroc_sd, hi = pmin(1, cv_auroc_mean + cv_auroc_sd))
)

p4a <- ggplot(abl_long, aes(x = short_lbl, y = auc, color = Split, shape = Split)) +
  geom_hline(yintercept = abl$test_auroc[7], linetype = "dotted", color = PAL_POS, linewidth = 0.5) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.52), size = 0.48, linewidth = 0.6) +
  coord_flip(ylim = c(0.964, 1.001)) +
  scale_color_manual(values = c("Test Set (95% CI)" = PAL_POS, "Dev 5×3 CV (mean ± SD)" = PAL_NEG)) +
  labs(title = "Exploratory Post-Hoc Ablation Study",
       subtitle = "Post-hoc test contrasts (nominal & BH-adjusted DeLong in Table)",
       x = NULL, y = "AUROC") + theme_pub(9.5) + theme(legend.position = "top", axis.text.y = element_text(size = 8.4))

loco <- d15 %>% mutate(
  mode_short = factor(ifelse(grepl("Strict", mode), "Full-Pipeline Strict Holdout (Primary)", "Fixed-Panel Ref (Optimistic)"),
                      levels = c("Full-Pipeline Strict Holdout (Primary)", "Fixed-Panel Ref (Optimistic)")),
  cohort_lbl = paste0(cohort, "\n(n=", n_test, ")")
)
st_rng <- range(loco$auroc[loco$mode_short == "Full-Pipeline Strict Holdout (Primary)"])

p4b <- ggplot(loco, aes(x = cohort_lbl, y = auroc, fill = mode_short)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65, color = "white") +
  geom_text(aes(label = sprintf("%.3f", auroc)), position = position_dodge(width = 0.72), vjust = -0.35, size = 2.65, fontface = "bold") +
  coord_cartesian(ylim = c(0.95, 1.004)) +
  scale_fill_manual(values = c("Full-Pipeline Strict Holdout (Primary)" = PAL_POS, "Fixed-Panel Ref (Optimistic)" = "#ADB5BD"), name = NULL) +
  labs(title = "Internal Cohort-Held-Out Robustness (METABRIC 1–5)",
       subtitle = sprintf("Full-pipeline strict holdout AUROC: %.3f–%.3f (internal check; not external)", st_rng[1], st_rng[2]),
       x = NULL, y = "Held-Out METABRIC Cohort AUROC") + theme_pub(9.5) + theme(legend.position = "top")

sub_plot <- d16$sub_tbl %>% filter(Level != "Missing", Level != "NC") %>%
  mutate(lbl = paste0(Level, " (n=", n, ")"),
         Subgroup = factor(Subgroup, levels = c("PAM50 Subtype", "Histologic Grade", "Tumor Stage",
                                                "Age at Diagnosis", "HER2 Status", "PR Status")))
p4c <- ggplot(sub_plot, aes(x = reorder(lbl, accuracy), y = accuracy, color = Subgroup)) +
  geom_segment(aes(xend = reorder(lbl, accuracy), y = 0.85, yend = accuracy), linewidth = 0.7, alpha = 0.7) +
  geom_point(size = 2.8) + geom_text(aes(label = sprintf("%.1f%%", 100 * accuracy)), hjust = -0.22, size = 2.55, color = "#212529") +
  facet_grid(Subgroup ~ ., scales = "free_y", space = "free_y") + coord_flip(ylim = c(0.85, 1.06)) +
  scale_y_continuous(labels = percent_format(accuracy = 1), breaks = c(0.85, 0.90, 0.95, 1.00)) +
  scale_color_manual(values = c(PAL_POS, PAL_NEG, PAL_ACC, PAL_AMB, PAL_PUR, "#495057"), guide = "none") +
  labs(title = "Post-Hoc Clinical Subgroup Accuracy", subtitle = "100% accuracy in LumA (n=129), LumB (n=101), Grade 1 (n=32)",
       x = NULL, y = "Test-Set Accuracy (thr = 0.545)") + theme_pub(8.8) + theme(strip.text.y = element_text(angle = 0, size = 7.5))

ihc_plot <- d16$te_meta %>% filter(!is.na(er_ihc_clean)) %>%
  mutate(grp = factor(paste0("Cur: ", ifelse(er_status == "Positive", "+", "−"), "\nIHC: ", ifelse(er_ihc_clean == "Positive", "+", "−")),
                      levels = c("Cur: −\nIHC: −", "Cur: −\nIHC: +", "Cur: +\nIHC: −", "Cur: +\nIHC: +")))
gc <- ihc_plot %>% count(grp)
ihc_plot <- ihc_plot %>% left_join(gc, by = "grp") %>%
  mutate(grp_n = factor(paste0(grp, "\n(n=", n, ")"),
                        levels = paste0(levels(ihc_plot$grp), "\n(n=", gc$n[match(levels(ihc_plot$grp), gc$grp)], ")")))

p4d <- ggplot(ihc_plot, aes(x = grp_n, y = prob_pos, color = er_ihc_clean)) +
  geom_hline(yintercept = thr_oof, linetype = "dashed", color = "#343A40", linewidth = 0.6) +
  geom_boxplot(width = 0.45, outlier.shape = NA, fill = "#F8F9FA", color = "#495057", linewidth = 0.45) +
  geom_jitter(width = 0.16, size = 1.6, alpha = 0.72) +
  annotate("text", x = 2.5, y = thr_oof + 0.055, label = sprintf("Threshold = %.3f", thr_oof), size = 2.8, fontface = "italic") +
  scale_color_manual(values = c("Negative" = PAL_NEG, "Positive" = PAL_POS), name = "Clinical IHC") +
  labs(title = "Orthogonal Clinical IHC Concordance", subtitle = "vs IHC: AUROC = 0.9613, Acc = 94.16% (5/12 'errors' match IHC)",
       x = "Curated er_status vs Clinical IHC (n = 377)", y = "Champion Predicted P(ER+)") +
  theme_pub(9.5) + theme(legend.position = "top")

p_fig4 <- (p4a | p4b) / (p4c | p4d) +
  plot_annotation(tag_levels = "A", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold", size = 12))
save_fig(p_fig4, "fig4_ablations_loco_subgroups", width = 13.2, height = 9.8, out_dir = OUT_S4_FIG)
