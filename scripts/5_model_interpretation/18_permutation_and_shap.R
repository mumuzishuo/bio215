#!/usr/bin/env Rscript
# ==============================================================================
# Stage 5 (Model Interpretation) — 18_permutation_and_shap.R
# Outputs -> outputs/5_model_interpretation/:
#   - tables/table2_top15_gene_annotations.csv
#   - tables/table_permutation_importance_raw15.csv
#   - tables/table_shap_champion_22features.csv
#   - tables/table_shap_xgboost_raw15.csv
#   - tables/table_shap_case_studies.csv
#   - rds/18_shap.rds
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tibble)
  library(xgboost)
  library(shapviz)
})
source(file.path(Sys.getenv("BIO215_ROOT", "."), "scripts", "0_utils", "00_config_and_utils.R"))

cat("[18] Computing permutation importance, exact linear SHAP, and XGBoost TreeSHAP...\n")
d6  <- readRDS(file.path(OUT_S2_RDS, "06_consensus_fs.rds"))
d12 <- readRDS(file.path(OUT_S4_RDS, "12_final_models_eval.rds"))
d16 <- readRDS(file.path(OUT_S4_RDS, "16_ihc_subgroups.rds"))

top15_genes <- d12$top15_genes; fe_params <- d12$fe_params
intercept   <- d12$champion_intercept; betas <- d12$champion_betas
X_tr_15 <- d12$X_tr_15; X_te_15 <- d12$X_te_15
X_tr_fe <- d12$X_tr_fe; X_te_fe <- d12$X_te_fe
y_te    <- d12$y_te;    te_meta <- d16$te_meta
fit_xgb_raw <- d12$competitor_models$xgb_raw

pred_champ_from_raw <- function(X15) {
  Xfe <- apply_fe(X15, fe_params)
  plogis(intercept + as.numeric(Xfe[, names(betas), drop = FALSE] %*% betas))
}

p_base <- pred_champ_from_raw(X_te_15); auc_base <- calc_auroc_fast(y_te, p_base)
ll_base <- calc_logloss(y_te, p_base);  br_base  <- mean((p_base - y_te)^2)

set.seed(GLOBAL_SEED); B_PERM <- 100L
perm_raw <- bind_rows(lapply(top15_genes, function(g) {
  d_auc <- numeric(B_PERM); d_ll <- numeric(B_PERM); d_br <- numeric(B_PERM)
  for (b in seq_len(B_PERM)) {
    Xp <- X_te_15; Xp[, g] <- sample(Xp[, g]); pp <- pred_champ_from_raw(Xp)
    d_auc[b] <- auc_base - calc_auroc_fast(y_te, pp); d_ll[b] <- calc_logloss(y_te, pp) - ll_base
    d_br[b]  <- mean((pp - y_te)^2) - br_base
  }
  tibble(gene = g, d_auroc_mean = mean(d_auc), d_auroc_sd = sd(d_auc),
         d_logloss_mean = mean(d_ll), d_logloss_sd = sd(d_ll),
         d_brier_mean = mean(d_br), d_brier_sd = sd(d_br))
})) %>% arrange(desc(d_logloss_mean))
fwrite(perm_raw, file.path(OUT_S5_TAB, "table_permutation_importance_raw15.csv"))

X_tr_ord  <- X_tr_fe[, names(betas), drop = FALSE]
X_te_ord  <- X_te_fe[, names(betas), drop = FALSE]
mu_tr     <- colMeans(X_tr_ord)
phi0_enet <- intercept + sum(betas * mu_tr)
S_enet_te <- sweep(sweep(X_te_ord, 2, mu_tr, "-"), 2, betas, "*")
colnames(S_enet_te) <- names(betas)
logit_te  <- intercept + as.numeric(X_te_ord %*% betas)
stopifnot(max(abs((phi0_enet + rowSums(S_enet_te)) - logit_te)) < 1e-11)
sv_enet   <- shapviz(S_enet_te, X = as.data.frame(X_te_ord), baseline = phi0_enet)

eff_beta <- setNames(betas[top15_genes], top15_genes)
eff_beta[fe_params$pos_genes] <- eff_beta[fe_params$pos_genes] + (betas["fe_luminal_score"] + betas["fe_luminal_basal_diff"]) / length(fe_params$pos_genes)
eff_beta[fe_params$neg_genes] <- eff_beta[fe_params$neg_genes] + (betas["fe_basal_score"]   - betas["fe_luminal_basal_diff"]) / length(fe_params$neg_genes)
eff_beta[c("hsd17b4", "hsd17b8")] <- eff_beta[c("hsd17b4", "hsd17b8")] + betas["fe_steroid_balance"] / 2
eff_beta["srd5a1"] <- eff_beta["srd5a1"] - betas["fe_steroid_balance"]
eff_beta[c("cdk6", "ccne1", "egfr")] <- eff_beta[c("cdk6", "ccne1", "egfr")] + betas["fe_cellcycle_rtk"] / 3

S_enet_collapsed <- cbind(
  sweep(sweep(X_te_15[, top15_genes], 2, colMeans(X_tr_15[, top15_genes]), "-"), 2, eff_beta, "*"),
  fe_apocrine_interact = S_enet_te[, "fe_apocrine_interact"],
  fe_panel_sd          = S_enet_te[, "fe_panel_sd"]
)
stopifnot(max(abs((phi0_enet + rowSums(S_enet_collapsed)) - logit_te)) < 1e-11)

shap_enet_22_tbl <- tibble(
  feature = colnames(S_enet_te), feature_type = ifelse(grepl("^fe_", colnames(S_enet_te)), "Engineered", "Raw mRNA"),
  beta = betas, mean_abs_shap = colMeans(abs(S_enet_te)), median_abs_shap = apply(abs(S_enet_te), 2, median),
  sd_shap = apply(S_enet_te, 2, sd),
  cor_with_value = mapply(function(s, x) ifelse(sd(s) > 0, cor(s, x), 0), as.data.frame(S_enet_te), as.data.frame(X_te_ord))
) %>% arrange(desc(mean_abs_shap))
fwrite(shap_enet_22_tbl, file.path(OUT_S5_TAB, "table_shap_champion_22features.csv"))

sv_xgb   <- shapviz(fit_xgb_raw, X_pred = X_te_15, X = as.data.frame(X_te_15))
S_xgb_te <- get_shap_values(sv_xgb); phi0_xgb <- get_baseline(sv_xgb)
shap_xgb_tbl <- tibble(gene = colnames(S_xgb_te), xgb_mean_abs_shap = colMeans(abs(S_xgb_te)),
                       xgb_sd_shap = apply(S_xgb_te, 2, sd)) %>% arrange(desc(xgb_mean_abs_shap))
fwrite(shap_xgb_tbl, file.path(OUT_S5_TAB, "table_shap_xgboost_raw15.csv"))

imp_compare <- tibble(
  gene = top15_genes, enet_eff_beta = eff_beta[top15_genes],
  enet_collapsed_mean_abs_shap = colMeans(abs(S_enet_collapsed[, top15_genes])),
  enet_direct_mean_abs_shap    = colMeans(abs(S_enet_te[, top15_genes]))
) %>% left_join(shap_xgb_tbl, by = "gene") %>% left_join(perm_raw, by = "gene") %>% arrange(desc(enet_collapsed_mean_abs_shap))

rho_enet_xgb  <- cor.test(imp_compare$enet_collapsed_mean_abs_shap, imp_compare$xgb_mean_abs_shap, method = "spearman")
rho_enet_perm <- cor.test(imp_compare$enet_collapsed_mean_abs_shap, imp_compare$d_logloss_mean,    method = "spearman")
rho_xgb_perm  <- cor.test(imp_compare$xgb_mean_abs_shap,            imp_compare$d_logloss_mean,    method = "spearman")

tp_rows <- which(te_meta$outcome_type == "TP" & te_meta$`pam50_+_claudin-low_subtype` == "LumA")
tn_rows <- which(te_meta$outcome_type == "TN" & te_meta$`pam50_+_claudin-low_subtype` == "Basal")
fp_rows <- which(te_meta$outcome_type == "FP"); fn_rows <- which(te_meta$outcome_type == "FN")

case_indices <- c(
  TP = tp_rows[which.min(abs(te_meta$prob_pos[tp_rows] - median(te_meta$prob_pos[tp_rows])))],
  TN = tn_rows[which.min(abs(te_meta$prob_pos[tn_rows] - median(te_meta$prob_pos[tn_rows])))],
  FP = fp_rows[which.max(te_meta$prob_pos[fp_rows])],
  FN = fn_rows[which.min(te_meta$prob_pos[fn_rows])]
)
case_summary <- te_meta[case_indices, ] %>% mutate(case_role = names(case_indices), test_row_idx = case_indices) %>%
  select(case_role, test_row_idx, patient_id, cohort, er_status, er_ihc_clean,
         `pam50_+_claudin-low_subtype`, pr_status, her2_status, neoplasm_histologic_grade, prob_pos, pred_oof)
fwrite(case_summary, file.path(OUT_S5_TAB, "table_shap_case_studies.csv"))

bio_annot <- tibble(
  gene = c("gata3", "mapt", "igf1r", "bcl2", "cdk6", "ccne1", "egfr", "srd5a1",
           "ttyh1", "hsd17b4", "ar", "erbb2", "hsd17b8", "aph1b", "bmpr1b"),
  HGNC_Symbol = c("GATA3", "MAPT", "IGF1R", "BCL2", "CDK6", "CCNE1", "EGFR", "SRD5A1",
                  "TTYH1", "HSD17B4", "AR", "ERBB2", "HSD17B8", "APH1B", "BMPR1B"),
  Protein_Name = c(
    "GATA binding protein 3", "Microtubule-associated protein tau",
    "Insulin-like growth factor 1 receptor", "BCL2 apoptosis regulator",
    "Cyclin-dependent kinase 6", "Cyclin E1",
    "Epidermal growth factor receptor", "Steroid 5-alpha-reductase 1",
    "Tweety family member 1", "17-beta-hydroxysteroid dehydrogenase 4",
    "Androgen receptor", "Erb-B2 receptor tyrosine kinase 2 (HER2)",
    "17-beta-hydroxysteroid dehydrogenase 8", "Aph-1 homolog B (gamma-secretase subunit)",
    "Bone morphogenetic protein receptor 1B"
  ),
  Biological_Axis = c(
    "Luminal pioneer TF / ER enhancer co-factor", "Direct ER-alpha target; cytoskeleton",
    "IGF/PI3K RTK; bidirectional ER crosstalk", "Direct ER-alpha target; anti-apoptosis",
    "G1/S cell cycle kinase (RB pathway)", "G1/S cyclin; endocrine resistance",
    "Basal-like / TNBC receptor tyrosine kinase", "Steroid/androgen metabolism",
    "Notch-linked stemness / ion channel", "Estradiol / peroxisomal lipid metabolism",
    "Nuclear steroid receptor (luminal & apocrine)", "HER2 RTK (apocrine ER-/AR+/HER2+ context)",
    "Estrogen inactivation metabolism", "Gamma-secretase / Notch processing",
    "TGF-beta/BMP luminal differentiation"
  )
)

table2 <- d6$consensus_tbl %>% dplyr::slice(1:15) %>%
  select(consensus_rank, gene, direction, mean_diff, cohens_d, univ_auc_sym, fdr,
         mean_rank_wilcox, mean_rank_lasso, mean_rank_rf, mean_rank_xgb, top20_freq_overall, boruta_decision) %>%
  left_join(bio_annot, by = "gene") %>%
  left_join(imp_compare %>% select(gene, enet_eff_beta, enet_collapsed_mean_abs_shap,
                                   xgb_mean_abs_shap, d_logloss_mean, d_auroc_mean), by = "gene") %>%
  select(consensus_rank, HGNC_Symbol, gene, Protein_Name, Biological_Axis, direction,
         mean_diff, cohens_d, univ_auc_sym, fdr, top20_freq_overall, boruta_decision,
         enet_eff_beta, enet_collapsed_mean_abs_shap, xgb_mean_abs_shap, d_logloss_mean, d_auroc_mean, everything())
fwrite(table2, file.path(OUT_S5_TAB, "table2_top15_gene_annotations.csv"))

saveRDS(list(
  sv_enet = sv_enet, S_enet_te = S_enet_te, S_enet_collapsed = S_enet_collapsed,
  phi0_enet = phi0_enet, mu_tr = mu_tr, eff_beta = eff_beta,
  sv_xgb = sv_xgb, S_xgb_te = S_xgb_te, phi0_xgb = phi0_xgb,
  perm_raw = perm_raw, shap_enet_22_tbl = shap_enet_22_tbl, shap_xgb_tbl = shap_xgb_tbl,
  imp_compare = imp_compare, case_indices = case_indices, case_summary = case_summary, table2 = table2,
  cor_stats = list(enet_vs_xgb = c(rho = unname(rho_enet_xgb$estimate), p = rho_enet_xgb$p.value),
                   enet_vs_perm = c(rho = unname(rho_enet_perm$estimate), p = rho_enet_perm$p.value),
                   xgb_vs_perm = c(rho = unname(rho_xgb_perm$estimate), p = rho_xgb_perm$p.value))
), file.path(OUT_S5_RDS, "18_shap.rds"))

cat(sprintf("[18] Saved 18_shap.rds & 5 interpretation tables (Spearman rho = %.3f)\n", rho_enet_xgb$estimate))
