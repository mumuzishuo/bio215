# From the repository root, with precrec 0.14.4. No training or model selection.
stopifnot(packageVersion("precrec") == "0.14.4")
source("scripts/0_utils/00_config_and_utils.R")
fit <- readRDS(file.path(OUT_S4_RDS, "12_final_models_eval.rds"))
stopifnot(length(fit$y_te) == 381L, sum(fit$y_te) == 292L)
compare <- function(k) {
  y <- fit$y_te
  p <- fit$test_probs[[k]]
  i <- if (k == "champ") 1L else match(k, names(fit$test_probs)) + 2L
  row <- fit$test_rows[i, ]
  pr <- c(calc_auprc(y, p), calc_auprc(1L - y, 1 - p))
  stopifnot(length(pr) == 2L, max(abs(pr - c(row$auprc_pos, row$auprc_neg))) < 1e-12,
            abs(calc_auroc_fast(y, p) - row$auroc) < 1e-12)
  ci <- bootstrap_ci(y, p, thr = row$threshold, B = 2000L, seed = GLOBAL_SEED)
  stopifnot(abs(ci$lo["auroc"] - row$auroc_lo) < 1e-12,
            abs(ci$hi["auroc"] - row$auroc_hi) < 1e-12)
  fields <- c("auprc_pos", "auprc_neg")
  data.frame(model = sub(" \\[thr=.*", "", row$model),
             positive_label = c("Positive", "Negative"), auprc = pr,
             lower95 = unname(ci$lo[fields]), upper95 = unname(ci$hi[fields]),
             bootstrap_replicates = 2000L, seed = GLOBAL_SEED)
}
# The three threshold variants share one score vector and one PR curve.
results <- do.call(rbind, lapply(names(fit$test_probs), compare))
stopifnot(nrow(results) == 18L, all(is.finite(results$lower95)),
          all(is.finite(results$upper95)))
write.csv(results, "validation/pr_intervals.csv", row.names = FALSE)
print(results[1:2, ])
