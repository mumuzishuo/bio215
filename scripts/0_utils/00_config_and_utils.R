# ==============================================================================
# 00_config_and_utils.R
# Shared Configuration, 5-Stage Mirrored Output Paths, Metrics, Feature
# Engineering, 4-Method Gene Ranker & Publication Plotting Utilities
# Directory: /Users/xuran/XJTLU/BIO215/215_project/project/
# ==============================================================================

PROJ_DIR   <- "/Users/xuran/XJTLU/BIO215/215_project"
DATA_PATH  <- file.path(PROJ_DIR, "data", "METABRIC_RNA_Mutation.csv")
WORK_DIR   <- file.path(PROJ_DIR, "project")
SCRIPT_DIR <- file.path(WORK_DIR, "scripts")
OUT_DIR    <- file.path(WORK_DIR, "outputs")

# ------------------------------------------------------------------------------
# 5-Stage Mirrored Output Directory Tree (GitHub-Friendly Structure)
# ------------------------------------------------------------------------------
OUT_S1_TAB <- file.path(OUT_DIR, "1_data_process",              "tables")
OUT_S1_FIG <- file.path(OUT_DIR, "1_data_process",              "figures")
OUT_S1_RDS <- file.path(OUT_DIR, "1_data_process",              "rds")

OUT_S2_TAB <- file.path(OUT_DIR, "2_feature_selection",         "tables")
OUT_S2_FIG <- file.path(OUT_DIR, "2_feature_selection",         "figures")
OUT_S2_RDS <- file.path(OUT_DIR, "2_feature_selection",         "rds")

OUT_S3_TAB <- file.path(OUT_DIR, "3_model_training_and_cv",     "tables")
OUT_S3_RDS <- file.path(OUT_DIR, "3_model_training_and_cv",     "rds")

OUT_S4_TAB <- file.path(OUT_DIR, "4_test_eval_and_robustness",  "tables")
OUT_S4_FIG <- file.path(OUT_DIR, "4_test_eval_and_robustness",  "figures")
OUT_S4_RDS <- file.path(OUT_DIR, "4_test_eval_and_robustness",  "rds")

OUT_S5_TAB <- file.path(OUT_DIR, "5_model_interpretation",      "tables")
OUT_S5_FIG <- file.path(OUT_DIR, "5_model_interpretation",      "figures")
OUT_S5_RDS <- file.path(OUT_DIR, "5_model_interpretation",      "rds")

for (d in c(OUT_S1_TAB, OUT_S1_FIG, OUT_S1_RDS,
            OUT_S2_TAB, OUT_S2_FIG, OUT_S2_RDS,
            OUT_S3_TAB, OUT_S3_RDS,
            OUT_S4_TAB, OUT_S4_FIG, OUT_S4_RDS,
            OUT_S5_TAB, OUT_S5_FIG, OUT_S5_RDS)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

GLOBAL_SEED <- 2026L
K_FINAL     <- 15L

# ------------------------------------------------------------------------------
# 1. Evaluation Metric Helpers
# ------------------------------------------------------------------------------
calc_auroc <- function(y, p) {
  as.numeric(pROC::auc(pROC::roc(y, p, quiet = TRUE, direction = "<")))
}

calc_auroc_fast <- function(y, p) {
  r  <- rank(p, ties.method = "average")
  n1 <- sum(y == 1L)
  n0 <- length(y) - n1
  (sum(r[y == 1L]) - n1 * (n1 + 1) / 2) / (as.numeric(n1) * n0)
}

calc_auprc <- function(y, p) {
  mm <- precrec::evalmod(scores = p, labels = y, mode = "rocprc")
  a  <- precrec::auc(mm)
  a$aucs[a$curvetypes == "PRC"]
}

calc_logloss <- function(y, p) {
  pc <- pmin(pmax(p, 1e-15), 1 - 1e-15)
  -mean(y * log(pc) + (1 - y) * log(1 - pc))
}

calc_metrics_at_thr <- function(y, p, thr = 0.5) {
  pred <- as.integer(p >= thr)
  tp <- sum(pred == 1L & y == 1L)
  tn <- sum(pred == 0L & y == 0L)
  fp <- sum(pred == 1L & y == 0L)
  fn <- sum(pred == 0L & y == 1L)
  acc  <- (tp + tn) / length(y)
  sens <- ifelse(tp + fn > 0, tp / (tp + fn), NA_real_)
  spec <- ifelse(tn + fp > 0, tn / (tn + fp), NA_real_)
  ppv  <- ifelse(tp + fp > 0, tp / (tp + fp), NA_real_)
  npv  <- ifelse(tn + fn > 0, tn / (tn + fn), NA_real_)
  bal_acc  <- (sens + spec) / 2
  f1_pos   <- ifelse(2 * tp + fp + fn > 0, 2 * tp / (2 * tp + fp + fn), 0)
  f1_neg   <- ifelse(2 * tn + fn + fp > 0, 2 * tn / (2 * tn + fn + fp), 0)
  macro_f1 <- (f1_pos + f1_neg) / 2
  denom    <- sqrt(as.numeric(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  mcc      <- ifelse(denom > 0, (as.numeric(tp) * tn - as.numeric(fp) * fn) / denom, 0)
  list(
    accuracy = acc, bal_accuracy = bal_acc,
    sensitivity = sens, specificity = spec,
    ppv = ppv, npv = npv,
    f1_pos = f1_pos, f1_neg = f1_neg, macro_f1 = macro_f1, mcc = mcc,
    tp = tp, tn = tn, fp = fp, fn = fn
  )
}

calc_all_metrics <- function(y, p, thr = 0.5) {
  m <- calc_metrics_at_thr(y, p, thr)
  c(
    auroc = calc_auroc(y, p),
    auprc_pos = calc_auprc(y, p),
    auprc_neg = calc_auprc(1L - y, 1 - p),
    brier = mean((p - y)^2),
    logloss = calc_logloss(y, p),
    accuracy = m$accuracy, bal_accuracy = m$bal_accuracy,
    sensitivity = m$sensitivity, specificity = m$specificity,
    ppv = m$ppv, npv = m$npv,
    f1_pos = m$f1_pos, f1_neg = m$f1_neg, macro_f1 = m$macro_f1, mcc = m$mcc
  )
}

bootstrap_ci <- function(y, p, thr = 0.5, B = 2000, seed = 2026) {
  set.seed(seed)
  i1 <- which(y == 1L); i0 <- which(y == 0L)
  n1 <- length(i1); n0 <- length(i0)
  mat <- matrix(NA_real_, nrow = B, ncol = 11)
  colnames(mat) <- c("auroc", "auprc_pos", "auprc_neg", "brier", "accuracy",
                     "bal_accuracy", "sensitivity", "specificity", "f1_pos", "macro_f1", "mcc")
  fast_pr <- function(yb, pb) {
    ord <- order(pb, decreasing = TRUE)
    yo <- yb[ord]
    tp <- cumsum(yo)
    prec <- tp / seq_along(yo)
    rec  <- tp / sum(yo)
    rec0 <- c(0, rec); prec0 <- c(prec[1], prec)
    sum((rec0[-1] - rec0[-length(rec0)]) * (prec0[-1] + prec0[-length(prec0)]) / 2)
  }
  for (b in seq_len(B)) {
    idx <- c(sample(i1, n1, replace = TRUE), sample(i0, n0, replace = TRUE))
    yb <- y[idx]; pb <- p[idx]
    pr <- as.integer(pb >= thr)
    tp <- sum(pr == 1L & yb == 1L); tn <- sum(pr == 0L & yb == 0L)
    fp <- sum(pr == 1L & yb == 0L); fn <- sum(pr == 0L & yb == 1L)
    sens <- tp / n1; spec <- tn / n0
    f1p <- ifelse(2 * tp + fp + fn > 0, 2 * tp / (2 * tp + fp + fn), 0)
    f1n <- ifelse(2 * tn + fn + fp > 0, 2 * tn / (2 * tn + fn + fp), 0)
    den <- sqrt(as.numeric(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    mat[b, ] <- c(
      calc_auroc_fast(yb, pb),
      fast_pr(yb, pb),
      fast_pr(1L - yb, 1 - pb),
      mean((pb - yb)^2),
      (tp + tn) / (n1 + n0),
      (sens + spec) / 2,
      sens, spec, f1p, (f1p + f1n) / 2,
      ifelse(den > 0, (as.numeric(tp) * tn - as.numeric(fp) * fn) / den, 0)
    )
  }
  list(
    lo = apply(mat, 2, quantile, probs = 0.025, na.rm = TRUE),
    hi = apply(mat, 2, quantile, probs = 0.975, na.rm = TRUE)
  )
}

# ------------------------------------------------------------------------------
# 2. Shared 4-Method Consensus Gene Ranker (Used in Scripts 06 & 15)
# ------------------------------------------------------------------------------
fast_univ_auc <- function(X, y) {
  pos <- y == 1L; n1 <- sum(pos); n0 <- sum(!pos)
  apply(X, 2, function(col) {
    r <- rank(col, ties.method = "average")
    a <- (sum(r[pos]) - n1 * (n1 + 1) / 2) / (as.numeric(n1) * as.numeric(n0))
    max(a, 1 - a)
  })
}

rank_genes_4methods_shared <- function(X, y, seed = 100, rf_trees = 400L, xgb_rounds = 120L) {
  p <- ncol(X); gnames <- colnames(X)
  w_auc    <- fast_univ_auc(X, y)
  r_wilcox <- rank(-w_auc, ties.method = "average")

  set.seed(seed)
  cv_las   <- glmnet::cv.glmnet(X, y, family = "binomial", alpha = 1, type.measure = "auc", nfolds = 5)
  coef_min <- setNames(abs(as.numeric(coef(cv_las, s = "lambda.min"))[-1]), gnames)
  coef_1se <- setNames(abs(as.numeric(coef(cv_las, s = "lambda.1se"))[-1]), gnames)
  r_lasso  <- rank(-coef_min, ties.method = "average")

  df_rf <- data.frame(y = factor(y, levels = c(0, 1)), X, check.names = FALSE)
  set.seed(seed)
  rf_fit <- ranger::ranger(dependent.variable.name = "y", data = df_rf, num.trees = rf_trees,
                           probability = TRUE, importance = "permutation", num.threads = 4, seed = seed)
  rf_imp <- rf_fit$variable.importance[gnames]
  r_rf   <- rank(-rf_imp, ties.method = "average")

  set.seed(seed)
  xgb_fit <- xgboost::xgb.train(
    params = list(objective = "binary:logistic", eval_metric = "auc",
                  max_depth = 3, eta = 0.05, subsample = 0.8,
                  colsample_bytree = 0.25, min_child_weight = 3, nthread = 4),
    data = xgboost::xgb.DMatrix(data = X, label = y), nrounds = xgb_rounds, verbose = 0
  )
  imp_tbl  <- xgboost::xgb.importance(feature_names = gnames, model = xgb_fit)
  xgb_gain <- setNames(rep(0, p), gnames)
  if (nrow(imp_tbl) > 0) xgb_gain[imp_tbl$Feature] <- imp_tbl$Gain
  r_xgb <- rank(-xgb_gain, ties.method = "average")

  mrr <- (1 / (r_wilcox + 5) + 1 / (r_lasso + 5) + 1 / (r_rf + 5) + 1 / (r_xgb + 5)) / 4
  list(gene = gnames, w_auc = w_auc, coef_min = coef_min, coef_1se = coef_1se,
       rf_imp = rf_imp, xgb_gain = xgb_gain,
       r_wilcox = r_wilcox, r_lasso = r_lasso, r_rf = r_rf, r_xgb = r_xgb, mrr = mrr)
}

# ------------------------------------------------------------------------------
# 3. Domain-Informed Feature Engineering Helpers (Strictly Fit Inside Train Fold)
# ------------------------------------------------------------------------------
fit_fe_params <- function(X_train, y_train, diff_cutoff = 0.5) {
  pos_m <- colMeans(X_train[y_train == 1L, , drop = FALSE], na.rm = TRUE)
  neg_m <- colMeans(X_train[y_train == 0L, , drop = FALSE], na.rm = TRUE)
  diffs <- pos_m - neg_m
  list(
    pos_genes = names(diffs)[diffs >= diff_cutoff],
    neg_genes = names(diffs)[diffs <= -diff_cutoff],
    medians   = apply(X_train, 2, median, na.rm = TRUE)
  )
}

apply_fe <- function(X, params) {
  Xm <- as.matrix(X)
  for (j in seq_len(ncol(Xm))) {
    na_i <- is.na(Xm[, j])
    if (any(na_i)) Xm[na_i, j] <- params$medians[colnames(Xm)[j]]
  }
  pos_g <- intersect(params$pos_genes, colnames(Xm))
  neg_g <- intersect(params$neg_genes, colnames(Xm))
  fe_luminal <- rowMeans(Xm[, pos_g, drop = FALSE])
  fe_basal   <- rowMeans(Xm[, neg_g, drop = FALSE])
  out <- cbind(
    Xm,
    fe_luminal_score      = fe_luminal,
    fe_basal_score        = fe_basal,
    fe_luminal_basal_diff = fe_luminal - fe_basal
  )
  if (all(c("hsd17b4", "hsd17b8", "srd5a1") %in% colnames(Xm))) {
    out <- cbind(out, fe_steroid_balance = rowMeans(Xm[, c("hsd17b4", "hsd17b8"), drop = FALSE]) - Xm[, "srd5a1"])
  }
  if (all(c("cdk6", "ccne1", "egfr") %in% colnames(Xm))) {
    out <- cbind(out, fe_cellcycle_rtk = rowMeans(Xm[, c("cdk6", "ccne1", "egfr"), drop = FALSE]))
  }
  if (all(c("ar", "erbb2") %in% colnames(Xm))) {
    out <- cbind(out, fe_apocrine_interact = Xm[, "ar"] * Xm[, "erbb2"])
  }
  cbind(out, fe_panel_sd = apply(Xm, 1, stats::sd))
}

# ------------------------------------------------------------------------------
# 4. Cross-Validation Helpers
# ------------------------------------------------------------------------------
make_stratified_folds_vec <- function(y, v = 5L, seed = 2026L) {
  set.seed(seed)
  fold_id <- integer(length(y))
  for (lvl in unique(y)) {
    idx <- sample(which(y == lvl))
    fold_id[idx] <- rep(seq_len(v), length.out = length(idx))
  }
  fold_id
}

build_resample_list <- function(cv_repeats) {
  resamples <- list()
  idx_r <- 0L
  for (rn in names(cv_repeats)) {
    fids <- cv_repeats[[rn]]
    for (f in 1:5) {
      idx_r <- idx_r + 1L
      resamples[[idx_r]] <- list(
        id = paste0(rn, "_Fold", f),
        rep = rn, fold = f,
        tr = which(fids != f),
        va = which(fids == f)
      )
    }
  }
  resamples
}

eval_cv_fn <- function(X_tr_raw, y_tr, fit_predict_fn, use_fe = FALSE,
                       imbalance = "none", resamp_subset) {
  n_r <- length(resamp_subset)
  fold_tbl <- vector("list", n_r)
  oof_list <- vector("list", n_r)
  for (i in seq_len(n_r)) {
    rs   <- resamp_subset[[i]]
    Xtr0 <- X_tr_raw[rs$tr, , drop = FALSE]
    ytr0 <- y_tr[rs$tr]
    Xva0 <- X_tr_raw[rs$va, , drop = FALSE]
    yva0 <- y_tr[rs$va]

    if (use_fe) {
      fep <- fit_fe_params(Xtr0, ytr0)
      Xtr <- apply_fe(Xtr0, fep)
      Xva <- apply_fe(Xva0, fep)
    } else {
      Xtr <- Xtr0
      Xva <- Xva0
    }

    w_tr <- rep(1, length(ytr0))
    if (imbalance == "weights") {
      n_pos <- sum(ytr0 == 1L); n_neg <- sum(ytr0 == 0L)
      w_tr <- ifelse(ytr0 == 1L, length(ytr0) / (2 * n_pos), length(ytr0) / (2 * n_neg))
    } else if (imbalance == "oversample") {
      set.seed(9000 + i)
      i_pos <- which(ytr0 == 1L); i_neg <- which(ytr0 == 0L)
      i_neg_up <- sample(i_neg, size = length(i_pos), replace = TRUE)
      keep <- sample(c(i_pos, i_neg_up))
      Xtr  <- Xtr[keep, , drop = FALSE]
      ytr0 <- ytr0[keep]
      w_tr <- rep(1, length(ytr0))
    }

    prob <- fit_predict_fn(Xtr, ytr0, Xva, w_tr, seed = 7000 + i)
    m50  <- calc_metrics_at_thr(yva0, prob, 0.5)
    fold_tbl[[i]] <- tibble::tibble(
      resample = rs$id, rep = rs$rep, fold = rs$fold,
      auroc = calc_auroc(yva0, prob),
      auprc = calc_auprc(yva0, prob),
      logloss = calc_logloss(yva0, prob),
      brier = mean((prob - yva0)^2),
      accuracy = m50$accuracy,
      bal_accuracy = m50$bal_accuracy,
      sensitivity = m50$sensitivity,
      specificity = m50$specificity,
      macro_f1 = m50$macro_f1,
      mcc = m50$mcc
    )
    oof_list[[i]] <- tibble::tibble(
      resample = rs$id, rep = rs$rep, fold = rs$fold,
      train_row = rs$va, y_true = yva0, prob = prob
    )
  }
  list(folds = dplyr::bind_rows(fold_tbl), oof = dplyr::bind_rows(oof_list))
}

# ------------------------------------------------------------------------------
# 5. Shared Publication Plotting Theme & Stage-Aware Figure Exporter
# ------------------------------------------------------------------------------
PAL_POS <- "#0072B2"
PAL_NEG <- "#D55E00"
PAL_ACC <- "#009E73"
PAL_PUR <- "#CC79A7"
PAL_AMB <- "#E69F00"
PAL_SKY <- "#56B4E9"
PAL_GRY <- "#6C757D"

theme_pub <- function(base_size = 10.5) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(color = "#E9ECEF", linewidth = 0.35),
      panel.border = ggplot2::element_rect(color = "#343A40", linewidth = 0.6),
      strip.background = ggplot2::element_rect(fill = "#F1F3F5", color = "#343A40", linewidth = 0.5),
      strip.text = ggplot2::element_text(face = "bold", size = base_size - 0.5),
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1, hjust = 0, margin = ggplot2::margin(b = 4)),
      plot.subtitle = ggplot2::element_text(color = "#495057", size = base_size - 1.2, hjust = 0, margin = ggplot2::margin(b = 6)),
      axis.title = ggplot2::element_text(face = "bold", size = base_size),
      axis.text = ggplot2::element_text(color = "#212529", size = base_size - 1),
      legend.title = ggplot2::element_text(face = "bold", size = base_size - 1),
      legend.text = ggplot2::element_text(size = base_size - 1.3),
      legend.background = ggplot2::element_rect(fill = scales::alpha("white", 0.9), color = NA),
      plot.margin = ggplot2::margin(6, 8, 6, 8)
    )
}

save_fig <- function(p, name, width, height, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file.path(out_dir, paste0(name, ".png")), p,
                  width = width, height = height, dpi = 300, bg = "white")
  pdf_path <- file.path(out_dir, paste0(name, ".pdf"))
  if (capabilities("aqua")) {
    grDevices::quartz(type = "pdf", file = pdf_path, width = width, height = height, bg = "white")
    print(p)
    grDevices::dev.off()
  } else {
    ggplot2::ggsave(pdf_path, p, width = width, height = height, bg = "white")
  }
  cat(sprintf("Saved %s (.png & .pdf, %.1f x %.1f in) -> %s\n", name, width, height, out_dir))
}
