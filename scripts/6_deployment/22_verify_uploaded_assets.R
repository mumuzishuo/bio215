# Check that the supplied source CSV and split belong to the evaluated model.
# source("scripts/6_deployment/22_verify_uploaded_assets.R")
# verify_uploaded_assets(".")
verify_uploaded_assets <- function(project_dir = ".") {
  project_dir <- normalizePath(project_dir, winslash = "/", mustWork = TRUE)
  raw <- utils::read.csv(file.path(project_dir, "data", "METABRIC_RNA_Mutation.csv"),
                         check.names = FALSE, stringsAsFactors = FALSE)
  split <- readRDS(file.path(project_dir, "outputs", "1_data_process", "rds",
                             "03_split_and_folds.rds"))
  model <- readRDS(file.path(project_dir, "outputs", "4_test_eval_and_robustness",
                             "rds", "12_final_models_eval.rds"))
  reference <- utils::read.csv(file.path(project_dir, "outputs",
                                        "4_test_eval_and_robustness", "tables",
                                        "test_set_predictions_detailed.csv"),
                                check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(nrow(raw) == 1904L, ncol(raw) == 693L, !anyDuplicated(raw$patient_id),
            length(split$train_idx) == 1523L, length(split$test_idx) == 381L,
            length(intersect(split$train_idx, split$test_idx)) == 0L,
            setequal(c(split$train_idx, split$test_idx), seq_len(nrow(raw))),
            identical(raw$patient_id[split$test_idx], reference$patient_id),
            all(raw$er_status[split$test_idx] == reference$er_status))
  tr <- as.matrix(raw[split$train_idx, model$top15_genes, drop = FALSE])
  te <- as.matrix(raw[split$test_idx, model$top15_genes, drop = FALSE])
  train_error <- max(abs(tr - model$X_tr_15))
  test_error <- max(abs(te - model$X_te_15))
  stopifnot(is.finite(train_error), is.finite(test_error),
            train_error <= 1e-12, test_error <= 1e-12,
            identical(as.numeric(raw$er_status[split$train_idx] == "Positive"),
                      as.numeric(model$y_tr)),
            identical(as.numeric(raw$er_status[split$test_idx] == "Positive"),
                      as.numeric(model$y_te)))
  result <- data.frame(
    check = c("source_rows", "source_columns", "train_rows", "test_rows",
              "patient_overlap", "train_matrix_max_error", "test_matrix_max_error"),
    result = c(nrow(raw), ncol(raw), nrow(tr), nrow(te),
               length(intersect(raw$patient_id[split$train_idx],
                                raw$patient_id[split$test_idx])),
               train_error, test_error)
  )
  print(result, row.names = FALSE)
  cat("[PASS] Source data, patient IDs, split, labels and saved matrices agree.\n")
  invisible(result)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  verify_uploaded_assets(if (length(args)) args[1L] else ".")
}
