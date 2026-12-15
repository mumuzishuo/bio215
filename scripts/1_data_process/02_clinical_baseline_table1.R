#!/usr/bin/env Rscript
# ==============================================================================
# Stage 1 (Data Process) — 02_clinical_baseline_table1.R
# Output -> outputs/1_data_process/tables/table1_clinical_baseline.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tibble)
})
source(file.path(Sys.getenv("BIO215_ROOT", "."), "scripts", "0_utils", "00_config_and_utils.R"))

cat("[02] Generating Table 1 (Clinical Baseline Summary)...\n")
d1 <- readRDS(file.path(OUT_S1_RDS, "01_clean_data.rds"))
df <- d1$df

fmt_cont <- function(x, grp, label) {
  ok <- !is.na(x)
  x_all <- x[ok]; x_pos <- x[ok & grp == "Positive"]; x_neg <- x[ok & grp == "Negative"]
  pval  <- suppressWarnings(wilcox.test(x_pos, x_neg)$p.value)
  tibble(
    Characteristic = label, Category = "Median [IQR] (n missing)",
    Overall = sprintf("%.1f [%.1f, %.1f] (%d)", median(x_all), quantile(x_all, 0.25), quantile(x_all, 0.75), sum(!ok)),
    ER_Positive = sprintf("%.1f [%.1f, %.1f]", median(x_pos), quantile(x_pos, 0.25), quantile(x_pos, 0.75)),
    ER_Negative = sprintf("%.1f [%.1f, %.1f]", median(x_neg), quantile(x_neg, 0.25), quantile(x_neg, 0.75)),
    p_value = ifelse(pval < 0.0001, "<0.0001", sprintf("%.4f", pval)), Test = "Wilcoxon"
  )
}

fmt_cat <- function(x, grp, label) {
  xc <- trimws(as.character(x)); xc[is.na(xc) | xc == ""] <- "Missing"
  tab <- table(xc, grp); tab_no_na <- tab[rownames(tab) != "Missing", , drop = FALSE]
  pval <- tryCatch(suppressWarnings(chisq.test(tab_no_na)$p.value), error = function(e) NA_real_)
  if (!is.na(pval) && any(suppressWarnings(chisq.test(tab_no_na)$expected) < 5)) {
    pval <- tryCatch(fisher.test(tab_no_na, simulate.p.value = TRUE, B = 5000)$p.value, error = function(e) pval)
    test_name <- "Fisher (sim)"
  } else {
    test_name <- "Chi-square"
  }
  cats <- rownames(tab); if ("Missing" %in% cats) cats <- c(setdiff(cats, "Missing"), "Missing")
  bind_rows(lapply(seq_along(cats), function(i) {
    ct <- cats[i]; n_pos <- tab[ct, "Positive"]; n_neg <- tab[ct, "Negative"]; n_all <- n_pos + n_neg
    tibble(
      Characteristic = ifelse(i == 1, label, ""), Category = ct,
      Overall = sprintf("%d (%.1f%%)", n_all, 100 * n_all / length(grp)),
      ER_Positive = sprintf("%d (%.1f%%)", n_pos, 100 * n_pos / sum(grp == "Positive")),
      ER_Negative = sprintf("%d (%.1f%%)", n_neg, 100 * n_neg / sum(grp == "Negative")),
      p_value = ifelse(i == 1, ifelse(is.na(pval), "NA", ifelse(pval < 0.0001, "<0.0001", sprintf("%.4f", pval))), ""),
      Test = ifelse(i == 1, test_name, "")
    )
  }))
}

table1 <- bind_rows(
  tibble(
    Characteristic = "Total patients, n (%)", Category = "All",
    Overall = sprintf("%d (100.0%%)", nrow(df)),
    ER_Positive = sprintf("%d (%.1f%%)", sum(df$er_status == "Positive"), 100 * mean(df$er_status == "Positive")),
    ER_Negative = sprintf("%d (%.1f%%)", sum(df$er_status == "Negative"), 100 * mean(df$er_status == "Negative")),
    p_value = "", Test = ""
  ),
  fmt_cont(df$age_at_diagnosis, df$er_status, "Age at diagnosis (years)"),
  fmt_cont(df$tumor_size, df$er_status, "Tumor size (mm)"),
  fmt_cont(df$lymph_nodes_examined_positive, df$er_status, "Positive lymph nodes"),
  fmt_cont(df$nottingham_prognostic_index, df$er_status, "Nottingham Prognostic Index"),
  fmt_cont(df$mutation_count, df$er_status, "Somatic mutation count"),
  fmt_cont(df$overall_survival_months, df$er_status, "Overall survival (months)"),
  fmt_cat(df$inferred_menopausal_state, df$er_status, "Menopausal state"),
  fmt_cat(df$tumor_stage, df$er_status, "Tumor stage"),
  fmt_cat(df$neoplasm_histologic_grade, df$er_status, "Histologic grade"),
  fmt_cat(df[["pam50_+_claudin-low_subtype"]], df$er_status, "PAM50 + claudin-low subtype"),
  fmt_cat(df$er_ihc_clean, df$er_status, "ER status by IHC (clinical)"),
  fmt_cat(df$pr_status, df$er_status, "PR status"),
  fmt_cat(df$her2_status, df$er_status, "HER2 status"),
  fmt_cat(ifelse(df$hormone_therapy == 1, "Yes", "No"), df$er_status, "Hormone therapy"),
  fmt_cat(ifelse(df$chemotherapy == 1, "Yes", "No"), df$er_status, "Chemotherapy"),
  fmt_cat(ifelse(df$radio_therapy == 1, "Yes", "No"), df$er_status, "Radiotherapy"),
  fmt_cat(ifelse(df$overall_survival == 1, "Living", "Deceased"), df$er_status, "Vital status"),
  fmt_cat(paste0("Cohort ", df$cohort), df$er_status, "Study cohort")
)

fwrite(table1, file.path(OUT_S1_TAB, "table1_clinical_baseline.csv"))
cat(sprintf("[02] Saved outputs/1_data_process/tables/table1_clinical_baseline.csv (%d rows)\n", nrow(table1)))
