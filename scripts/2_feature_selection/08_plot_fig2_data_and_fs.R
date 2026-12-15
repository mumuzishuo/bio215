#!/usr/bin/env Rscript
# ==============================================================================
# Stage 2 (Feature Selection) — 08_plot_fig2_data_and_fs.R
# Output -> outputs/2_feature_selection/figures/fig2_data_and_feature_selection.{png,pdf}
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})
source(file.path(Sys.getenv("BIO215_ROOT", "."), "scripts", "0_utils", "00_config_and_utils.R"))

cat("[08] Generating Figure 2 (Cohort Overview, Volcano, Rank Heatmap & Nested CV)...\n")
d1 <- readRDS(file.path(OUT_S1_RDS, "01_clean_data.rds"))
d4 <- readRDS(file.path(OUT_S1_RDS, "04_de_train.rds"))
d6 <- readRDS(file.path(OUT_S2_RDS, "06_consensus_fs.rds"))
d7 <- readRDS(file.path(OUT_S2_RDS, "07_nested_cv.rds"))

top15_genes <- d6$top15_genes
coh_df <- d1$df %>% count(cohort, er_status) %>% group_by(cohort) %>%
  mutate(total = sum(n), pct = n / total) %>% ungroup() %>%
  mutate(cohort_lbl = paste0("Cohort ", cohort, "\n(n=", total, ")"),
         er_status = factor(er_status, levels = c("Negative", "Positive")))

p2a <- ggplot(coh_df, aes(x = cohort_lbl, y = n, fill = er_status)) +
  geom_col(width = 0.68, color = "white", linewidth = 0.3) +
  geom_text(data = coh_df %>% filter(n >= 80), aes(label = sprintf("%d\n(%.0f%%)", n, 100 * pct)),
            position = position_stack(vjust = 0.5), color = "white", fontface = "bold", size = 2.75) +
  geom_text(data = coh_df %>% filter(n < 80), aes(y = total + 24, label = sprintf("%d (%.0f%%)", n, 100 * pct)),
            color = PAL_NEG, fontface = "bold", size = 2.55) +
  scale_fill_manual(values = c("Negative" = PAL_NEG, "Positive" = PAL_POS), name = "ER Status") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(title = "ER Status Across METABRIC Cohorts",
       subtitle = "Total n = 1,904 (ER+: 1,459 [76.6%], ER-: 445 [23.4%])", x = NULL, y = "Number of Patients") +
  theme_pub() + theme(legend.position = "top")

vol_df <- d4 %>% mutate(
  is_top15 = gene %in% top15_genes,
  status = case_when(
    gene == "erbb2" ~ "Top-15 (multivariate)",
    is_top15 & mean_diff > 0 ~ "Top-15 ER+ enriched",
    is_top15 & mean_diff < 0 ~ "Top-15 ER- enriched",
    fdr < 0.001 & mean_diff > 0 ~ "FDR<0.001 (ER+ up)",
    fdr < 0.001 & mean_diff < 0 ~ "FDR<0.001 (ER- up)",
    TRUE ~ "Not significant"
  ),
  lbl = ifelse(is_top15, toupper(gene), NA_character_)
)
p2b <- ggplot(vol_df, aes(x = mean_diff, y = neg_log10_fdr)) +
  geom_hline(yintercept = -log10(0.001), linetype = "dashed", color = "#6C757D", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "#6C757D", linewidth = 0.4) +
  geom_point(data = vol_df %>% filter(!is_top15), aes(color = status), size = 1.3, alpha = 0.55) +
  geom_point(data = vol_df %>% filter(is_top15),  aes(color = status), size = 2.6, stroke = 0.5) +
  geom_text_repel(data = vol_df %>% filter(is_top15), aes(label = lbl, color = status),
                  size = 2.7, fontface = "bold", max.overlaps = 30, box.padding = 0.3,
                  segment.size = 0.3, show.legend = FALSE) +
  scale_color_manual(values = c("Top-15 ER+ enriched" = PAL_POS, "Top-15 ER- enriched" = PAL_NEG,
                                "Top-15 (multivariate)" = "#8E44AD", "FDR<0.001 (ER+ up)" = "#9ECAE1",
                                "FDR<0.001 (ER- up)" = "#FDAE6B", "Not significant" = "#CED4DA"), name = NULL) +
  labs(title = "Training-Set Differential Expression", subtitle = "489 mRNA genes (283 significant at BH-FDR < 0.001)",
       x = "Mean z-score Difference (ER+ minus ER-)", y = expression(-log[10]("BH-FDR"))) +
  theme_pub() + theme(legend.position = "bottom", legend.key.size = unit(0.35, "cm")) + guides(color = guide_legend(nrow = 2))

hm_df <- d6$consensus_tbl %>% dplyr::slice(1:15) %>%
  select(gene, Wilcoxon = mean_rank_wilcox, LASSO = mean_rank_lasso, `RF Perm` = mean_rank_rf, `XGB Gain` = mean_rank_xgb) %>%
  pivot_longer(-gene, names_to = "method", values_to = "mean_rank") %>%
  mutate(gene_lbl = factor(toupper(gene), levels = rev(toupper(top15_genes))),
         method = factor(method, levels = c("Wilcoxon", "LASSO", "RF Perm", "XGB Gain")),
         log_rank = log10(mean_rank),
         txt = ifelse(mean_rank < 10, sprintf("%.1f", mean_rank), sprintf("%.0f", mean_rank)),
         txt_col = ifelse(mean_rank <= 25, "white", "#212529"))

p2c <- ggplot(hm_df, aes(x = method, y = gene_lbl, fill = log_rank)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = txt, color = txt_col), size = 2.85, fontface = "bold", show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_viridis_c(option = "mako", direction = 1, name = "Mean Rank\n(log10 scale)",
                       breaks = log10(c(1, 5, 20, 100, 400)), labels = c("1", "5", "20", "100", "400")) +
  labs(title = "4-Method Mean Ranks (15 CV Folds)", subtitle = "Lower rank = stronger; note ERBB2 (#393 univ. vs #6.3 LASSO)",
       x = NULL, y = "Top-15 Consensus Genes") +
  theme_pub() + theme(panel.grid = element_blank(), axis.text.y = element_text(face = "bold"))

nes <- d7$nested_summary %>% mutate(se = auroc_sd / sqrt(5),
                                    model = factor(model, levels = c("ElasticNet", "RandomForest", "XGBoost")))
p2d <- ggplot(nes, aes(x = K, y = auroc_mean, color = model, fill = model)) +
  geom_vline(xintercept = 15, linetype = "dashed", color = "#343A40", linewidth = 0.65) +
  geom_ribbon(aes(ymin = auroc_mean - se, ymax = auroc_mean + se), alpha = 0.14, color = NA) +
  geom_line(linewidth = 0.85) + geom_point(size = 2.0) +
  annotate("label", x = 22, y = 0.967, hjust = 0, size = 2.8, fill = "#FFFDF7",
           label = "Selected K = 15\nAUROC = 0.9908\n(-96.9% features)") +
  scale_x_log10(breaks = c(1, 2, 3, 5, 10, 15, 30, 50, 100, 489),
                labels = c("1", "2", "3", "5", "10", "15", "30", "50", "100", "489")) +
  scale_color_manual(values = c("ElasticNet" = PAL_POS, "RandomForest" = PAL_ACC, "XGBoost" = PAL_NEG), name = "Model") +
  scale_fill_manual(values  = c("ElasticNet" = PAL_POS, "RandomForest" = PAL_ACC, "XGBoost" = PAL_NEG), name = "Model") +
  coord_cartesian(ylim = c(0.95, 0.996)) +
  labs(title = "Nested 5-Fold CV Panel-Size Curve", subtitle = "Re-ranked inside each outer fold (mean AUROC ± SE)",
       x = "Number of Selected Genes K (log scale)", y = "Outer-Fold AUROC") +
  theme_pub() + theme(legend.position = "bottom")

p_fig2 <- (p2a | p2b) / (p2c | p2d) +
  plot_annotation(tag_levels = "A", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold", size = 12))
save_fig(p_fig2, "fig2_data_and_feature_selection", width = 12.2, height = 9.6, out_dir = OUT_S2_FIG)
