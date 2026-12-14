# Export the evaluated model for a shared R-package / Shiny prediction backend.
# This step reads saved artifacts; it does not train or select a new model.
# In RStudio, from the repository root:
#   source("scripts/6_deployment/21_export_model_bundle.R")
#   export_model_bundle(project_dir = ".")
# If the model RDS was received separately:
#   export_model_bundle(project_dir = ".", model_path = file.choose())

export_model_bundle <- function(project_dir = ".", model_path = NULL,
                                export_dir = NULL, model_version = "1.0.0") {
  project_dir <- normalizePath(project_dir, winslash = "/", mustWork = TRUE)
  if (is.null(model_path)) {
    model_path <- file.path(project_dir, "outputs", "4_test_eval_and_robustness",
                            "rds", "12_final_models_eval.rds")
  }
  utils_path <- file.path(project_dir, "scripts", "0_utils", "00_config_and_utils.R")
  table_dir <- file.path(project_dir, "outputs", "4_test_eval_and_robustness", "tables")
  coefficient_path <- file.path(table_dir, "table_champion_enet_coefficients.csv")
  reference_path <- file.path(table_dir, "test_set_predictions_detailed.csv")
  input_files <- c(model_rds = model_path, original_preprocessing = utils_path,
                   published_coefficients = coefficient_path,
                   published_test_predictions = reference_path)
  missing <- input_files[!file.exists(input_files)]
  if (length(missing)) {
    stop(paste0("Required handoff files are missing:\n",
                paste(names(missing), missing, sep = ": ", collapse = "\n"),
                "\nRequest the original saved model from the modeler. ",
                "Coefficient CSVs alone cannot reconstruct its intercept and preprocessing."),
         call. = FALSE)
  }
  if (!requireNamespace("glmnet", quietly = TRUE)) {
    stop("Install glmnet to verify against the original fitted model before export.",
         call. = FALSE)
  }
  if (!is.character(model_version) || length(model_version) != 1L ||
      is.na(model_version) || !grepl("^[0-9]+\\.[0-9]+\\.[0-9]+$", model_version)) {
    stop("model_version must have the form 1.0.0.", call. = FALSE)
  }
  model_id <- paste0("metabric-er-enet-", model_version)
  if (is.null(export_dir)) export_dir <- file.path(project_dir, "deployment", model_id)
  if (file.exists(export_dir) || dir.exists(export_dir)) {
    stop("Export destination already exists; choose a new directory to preserve it.",
         call. = FALSE)
  }

  d <- readRDS(model_path)
  required <- c("champion_glmnet", "champion_intercept", "champion_betas",
                "top15_genes", "fe_params", "fe_feature_names", "thr_oof",
                "X_tr_15", "X_te_15", "X_te_fe", "y_tr", "test_probs")
  if (!is.list(d) || !all(required %in% names(d))) {
    stop("The RDS is not the expected script-12 final-model artifact.", call. = FALSE)
  }
  genes <- d$top15_genes
  betas <- d$champion_betas
  stopifnot(is.character(genes), length(genes) == 15L, !anyNA(genes),
            !anyDuplicated(genes), is.numeric(betas), length(betas) == 22L,
            !is.null(names(betas)), !anyDuplicated(names(betas)),
            !anyNA(names(betas)), all(is.finite(betas)),
            is.numeric(d$champion_intercept), length(d$champion_intercept) == 1L,
            is.finite(d$champion_intercept), is.numeric(d$thr_oof),
            length(d$thr_oof) == 1L, is.finite(d$thr_oof),
            abs(d$thr_oof - 0.545) < 1e-12,
            setequal(d$fe_feature_names, names(betas)),
            is.numeric(d$fe_params$medians),
            all(genes %in% names(d$fe_params$medians)),
            all(is.finite(d$fe_params$medians[genes])),
            length(d$fe_params$pos_genes) > 0L,
            length(d$fe_params$neg_genes) > 0L,
            all(c(d$fe_params$pos_genes, d$fe_params$neg_genes) %in% genes))

  # Evaluate only the recorded apply_fe function. Sourcing the configuration
  # would execute its machine-specific paths and directory creation code.
  expressions <- parse(utils_path, keep.source = FALSE)
  is_apply_fe <- vapply(expressions, function(x) {
    is.call(x) && identical(x[[1L]], as.name("<-")) &&
      length(x) == 3L && identical(x[[2L]], as.name("apply_fe"))
  }, logical(1))
  if (sum(is_apply_fe) != 1L) stop("Cannot identify a unique apply_fe definition.")
  fe_env <- new.env(parent = baseenv())
  eval(expressions[[which(is_apply_fe)]], envir = fe_env)
  preprocess <- fe_env$apply_fe
  if (!is.function(preprocess)) stop("apply_fe is not a function.")
  environment(preprocess) <- baseenv()

  train_x <- as.matrix(d$X_tr_15[, genes, drop = FALSE])
  test_x <- as.matrix(d$X_te_15[, genes, drop = FALSE])
  stopifnot(is.numeric(train_x), is.numeric(test_x), nrow(train_x) == 1523L,
            nrow(test_x) == 381L, all(is.finite(train_x)), all(is.finite(test_x)))
  test_fe <- preprocess(test_x, d$fe_params)
  stopifnot(identical(colnames(test_fe), d$fe_feature_names),
            all(is.finite(test_fe)), identical(dim(test_fe), dim(d$X_te_fe)))
  fe_error <- max(abs(test_fe - d$X_te_fe[, colnames(test_fe), drop = FALSE]))
  if (!is.finite(fe_error) || fe_error > 1e-12) {
    stop("Current preprocessing differs from the evaluated model. Recover the original apply_fe.")
  }
  p_formula <- stats::plogis(d$champion_intercept +
                            as.numeric(test_fe[, names(betas), drop = FALSE] %*% betas))
  p_glmnet <- as.numeric(stats::predict(d$champion_glmnet, newx = test_fe,
                                       s = "lambda.min", type = "response"))
  p_saved <- as.numeric(d$test_probs$champ)
  published <- utils::read.csv(reference_path, stringsAsFactors = FALSE,
                               check.names = FALSE)
  published_coef <- utils::read.csv(coefficient_path, stringsAsFactors = FALSE,
                                    check.names = FALSE)
  stopifnot(all(c("prob_pos", "pred_oof") %in% names(published)),
            all(c("feature", "beta") %in% names(published_coef)),
            length(p_saved) == nrow(test_x), nrow(published) == nrow(test_x),
            !anyDuplicated(published_coef$feature),
            setequal(published_coef$feature, names(betas)),
            all(is.finite(p_saved)), all(is.finite(p_glmnet)),
            all(is.finite(published$prob_pos)))
  beta_error <- max(abs(betas - published_coef$beta[
    match(names(betas), published_coef$feature)]))
  probability_error <- max(abs(p_formula - p_glmnet), abs(p_formula - p_saved),
                            abs(p_formula - published$prob_pos))
  classes <- ifelse(p_formula >= d$thr_oof, "Positive", "Negative")
  class_match <- identical(unname(classes), unname(published$pred_oof))
  if (!is.finite(beta_error) || beta_error > 1e-12 ||
      !is.finite(probability_error) || probability_error > 1e-12 || !class_match) {
    stop("Export does not reproduce the published model. No bundle has been written.")
  }

  # Exercise each gene's saved training-median imputation on a separate probe.
  probes <- train_x[rep(1L, length(genes)), , drop = FALSE]
  imputed <- probes
  for (j in seq_along(genes)) {
    probes[j, j] <- NA_real_
    imputed[j, j] <- d$fe_params$medians[genes[j]]
  }
  imputation_error <- max(abs(preprocess(probes, d$fe_params) -
                              preprocess(imputed, d$fe_params)))
  stopifnot(is.finite(imputation_error), imputation_error <= 1e-12)

  bundle <- list(
    schema_version = "1.0", model_version = model_version, model_id = model_id,
    algorithm = "Elastic Net logistic regression; frozen script-12 coefficients",
    target = "er_status", negative_class = "Negative", positive_class = "Positive",
    threshold = d$thr_oof, threshold_operator = ">=",
    genes = genes, feature_names = names(betas),
    intercept = d$champion_intercept, betas = betas,
    fe_params = d$fe_params, preprocess = preprocess,
    input_scale = "Provided METABRIC cohort-level mRNA z-scores; no new scaling",
    input_policy = "Required numeric gene columns; reorder by genes; use saved medians for NA",
    train_min = apply(train_x, 2L, min), train_max = apply(train_x, 2L, max),
    source_files_md5 = tools::md5sum(input_files),
    reference_revision = "8e1e4a57580fb32ae7e343a5ace9e61ea1bc67df"
  )
  parent_dir <- dirname(export_dir)
  if (!dir.exists(parent_dir)) dir.create(parent_dir, recursive = TRUE)
  staging <- tempfile(pattern = ".model-handoff-", tmpdir = parent_dir)
  if (!dir.create(staging)) stop("Cannot create temporary export directory.")
  on.exit(if (dir.exists(staging)) unlink(staging, recursive = TRUE), add = TRUE)
  write_csv <- function(x, name) {
    utils::write.csv(x, file.path(staging, name), row.names = FALSE, na = "")
  }
  saveRDS(bundle, file.path(staging, "er_model_bundle.rds"), version = 2L)
  write_csv(data.frame(feature = c("(Intercept)", names(betas)),
                        coefficient = c(d$champion_intercept, unname(betas))),
            "model_coefficients.csv")
  write_csv(data.frame(feature = genes, type = "numeric", units = "provided mRNA z-score",
                        missing_value_replacement = unname(d$fe_params$medians[genes]),
                        train_min = unname(bundle$train_min),
                        train_max = unname(bundle$train_max)), "input_schema.csv")
  example_rows <- c(utils::head(which(d$y_tr == 1L), 5L),
                    utils::head(which(d$y_tr == 0L), 5L))
  stopifnot(length(example_rows) == 10L)
  write_csv(as.data.frame(train_x[example_rows, , drop = FALSE], check.names = FALSE),
            "example_input.csv")
  write_csv(as.data.frame(test_x, check.names = FALSE), "parity_input.csv")
  write_csv(data.frame(row_id = seq_len(nrow(test_x)), probability_positive = p_formula,
                        predicted_class = classes), "parity_expected.csv")
  validation <- data.frame(
    check = c("heldout_rows", "raw_features", "engineered_total_features",
              "feature_matrix_max_error", "coefficient_max_error",
              "probability_max_error", "all_classes_match", "imputation_max_error"),
    result = c(nrow(test_x), length(genes), length(betas), fe_error, beta_error,
               probability_error, class_match, imputation_error)
  )
  write_csv(validation, "export_validation.csv")
  manifest <- data.frame(
    ModelID = model_id, Threshold = format(d$thr_oof, digits = 16L),
    InputScale = bundle$input_scale, TrainingRows = nrow(train_x), TestRows = nrow(test_x),
    ExportedAtUTC = format(Sys.time(), tz = "UTC", usetz = TRUE),
    ExportRuntimeR = paste(R.version$major, R.version$minor, sep = "."),
    VerificationGlmnet = as.character(utils::packageVersion("glmnet")),
    ModelArtifactMD5 = unname(tools::md5sum(model_path)),
    ReferenceRevision = bundle$reference_revision
  )
  write.dcf(manifest, file.path(staging, "model_manifest.dcf"))
  writeLines(capture.output(sessionInfo()), file.path(staging, "export_session.txt"))
  files <- list.files(staging, full.names = TRUE)
  write_csv(data.frame(file = basename(files), md5 = unname(tools::md5sum(files))),
            "MD5SUMS.csv")
  if (!file.rename(staging, export_dir)) stop("Could not finalize export directory.")
  cat(sprintf("[PASS] %d held-out predictions reproduced; maximum probability error %.3g\n",
              nrow(test_x), probability_error))
  cat(sprintf("[PASS] All classes match at threshold %.3f; training-median imputation verified.\n",
              d$thr_oof))
  cat("Export directory:", normalizePath(export_dir, winslash = "/"), "\n")
  invisible(export_dir)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L) stop("Usage: Rscript 21_export_model_bundle.R [project_dir] [model_rds]")
  export_model_bundle(project_dir = if (length(args) >= 1L) args[1L] else ".",
                      model_path = if (length(args) >= 2L) args[2L] else NULL)
}
