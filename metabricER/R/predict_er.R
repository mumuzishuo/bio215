.er_path <- function(name) {
  system.file("extdata", name, package = "metabricER", mustWork = TRUE)
}

.er_bundle <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) cached <<- readRDS(.er_path("er_model_bundle.rds"))
    cached
  }
})

.er_input <- function(newdata, bundle) {
  if (!is.data.frame(newdata)) stop("newdata must be a data.frame.", call. = FALSE)
  if (nrow(newdata) == 0L) stop("newdata must contain at least one sample.", call. = FALSE)
  if (anyDuplicated(names(newdata))) stop("Column names must be unique.", call. = FALSE)
  missing <- setdiff(bundle$genes, names(newdata))
  if (length(missing)) {
    stop("Missing required gene columns: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  selected <- newdata[, bundle$genes, drop = FALSE]
  numeric_column <- vapply(selected, function(x) {
    is.numeric(x) && !is.complex(x) && !is.object(x) && is.null(dim(x))
  }, logical(1))
  if (!all(numeric_column)) {
    stop("Gene columns must contain ordinary numeric values: ",
         paste(names(selected)[!numeric_column], collapse = ", "), call. = FALSE)
  }
  x <- as.matrix(selected)
  if (any(is.infinite(x)) || any(is.nan(x))) {
    stop("Gene columns contain Inf or NaN; use NA for a missing value.", call. = FALSE)
  }
  empty <- which(rowSums(!is.na(x)) == 0L)
  if (length(empty)) {
    stop("Samples with all 15 genes missing cannot be predicted; rows: ",
         paste(empty, collapse = ", "), call. = FALSE)
  }
  x
}

#' Predict METABRIC ER status from the frozen 15-gene model
#'
#' Required inputs are the provided METABRIC mRNA z-scores. No scaling is
#' learned from newdata. Extra columns are ignored and gene columns are reordered.
#' Missing individual measurements use saved training medians. Entirely missing
#' samples, missing columns and invalid numeric values produce an error.
#'
#' @param newdata A data.frame with the 15 required numeric gene columns.
#' @param type One of "class" (default), "prob", or "both".
#' @return A character vector of ER status classes, a numeric vector of ER-positive
#'   scores, or a data.frame containing classes, scores and imputation counts.
#' @export
predict_er <- function(newdata, type = c("class", "prob", "both")) {
  type <- match.arg(type)
  bundle <- .er_bundle()
  x <- .er_input(newdata, bundle)
  features <- bundle$preprocess(x, bundle$fe_params)
  if (!all(is.finite(features))) {
    stop("Engineered features are not finite; check the input values and scale.", call. = FALSE)
  }
  eta <- bundle$intercept +
    as.numeric(features[, names(bundle$betas), drop = FALSE] %*% bundle$betas)
  if (!all(is.finite(eta))) stop("The input values exceed the numeric scoring range.", call. = FALSE)
  probabilities <- stats::plogis(eta)
  classes <- ifelse(probabilities >= bundle$threshold, bundle$positive_class,
                    bundle$negative_class)
  if (type == "class") return(unname(classes))
  if (type == "prob") return(unname(probabilities))
  data.frame(predicted_class = unname(classes),
             probability_positive = unname(probabilities),
             n_imputed = unname(rowSums(is.na(x))),
             stringsAsFactors = FALSE)
}

#' Example input from the original training split
#' @return A data.frame with ten samples and 15 numeric gene columns.
#' @export
example_er <- function() {
  utils::read.csv(.er_path("example_input.csv"), check.names = FALSE)
}

#' Retrieve the frozen model's input schema
#' @return A data.frame giving gene columns, units, training medians and ranges.
#' @export
er_gene_schema <- function() {
  utils::read.csv(.er_path("input_schema.csv"), stringsAsFactors = FALSE,
                  check.names = FALSE)
}

#' Describe the frozen prediction model
#' @return A named list of model identity, target, features, threshold and units.
#' @export
er_model_info <- function() {
  b <- .er_bundle()
  list(model_id = b$model_id, model_version = b$model_version,
       algorithm = b$algorithm, target = b$target,
       genes = b$genes, n_model_features = length(b$feature_names),
       threshold = b$threshold, threshold_operator = b$threshold_operator,
       positive_class = b$positive_class, negative_class = b$negative_class,
       input_scale = b$input_scale,
       source_model_md5 = unname(b$source_files_md5[1L]))
}
