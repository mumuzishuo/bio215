library(metabricER)

assert_error <- function(expression, pattern) {
  message <- tryCatch({ force(expression); NULL }, error = conditionMessage)
  stopifnot(is.character(message), length(message) == 1L,
            grepl(pattern, message, fixed = TRUE))
}

x <- example_er()
stopifnot(is.data.frame(x), nrow(x) == 10L, ncol(x) == 15L,
          all(vapply(x, is.numeric, logical(1))))
info <- er_model_info()
schema <- er_gene_schema()
stopifnot(info$threshold == 0.545, info$n_model_features == 22L,
          identical(names(x), info$genes), identical(schema$feature, info$genes))

reference_x <- read.csv(system.file("extdata", "parity_input.csv",
                                    package = "metabricER", mustWork = TRUE),
                         check.names = FALSE)
reference_y <- read.csv(system.file("extdata", "parity_expected.csv",
                                    package = "metabricER", mustWork = TRUE),
                         stringsAsFactors = FALSE)
scores <- predict_er(reference_x, type = "prob")
stopifnot(length(scores) == 381L,
          max(abs(scores - reference_y$probability_positive)) < 1e-12,
          identical(predict_er(reference_x), reference_y$predicted_class))

pred <- predict_er(x, type = "both")
stopifnot(setequal(pred$predicted_class, c("Negative", "Positive")),
          identical(predict_er(x), pred$predicted_class), all(pred$n_imputed == 0L),
          identical(predict_er(x[, rev(names(x))]), pred$predicted_class),
          identical(predict_er(cbind(sample_id = seq_len(nrow(x)), x)),
                    pred$predicted_class))
single <- vapply(seq_len(nrow(x)), function(i) predict_er(x[i, , drop = FALSE], "prob"),
                  numeric(1))
stopifnot(max(abs(single - pred$probability_positive)) < 1e-12)

partial <- x
partial[1L, 1L] <- NA_real_
filled <- partial
filled[1L, 1L] <- schema$missing_value_replacement[1L]
stopifnot(max(abs(predict_er(partial, "prob") - predict_er(filled, "prob"))) < 1e-12,
          predict_er(partial, "both")$n_imputed[1L] == 1L)

assert_error(predict_er(as.matrix(x)), "data.frame")
assert_error(predict_er(x[FALSE, , drop = FALSE]), "at least one sample")
assert_error(predict_er(x[, -1L]), "Missing required gene columns")
bad <- x; bad[[1L]] <- as.character(bad[[1L]])
assert_error(predict_er(bad), "ordinary numeric")
bad <- x; bad[[1L]] <- factor(bad[[1L]])
assert_error(predict_er(bad), "ordinary numeric")
bad <- x; bad[1L, 1L] <- Inf
assert_error(predict_er(bad), "Inf or NaN")
bad <- x; bad[1L, 1L] <- NaN
assert_error(predict_er(bad), "Inf or NaN")
bad <- x; bad[1L, ] <- NA_real_
assert_error(predict_er(bad), "all 15 genes missing")
bad <- x; names(bad)[2L] <- names(bad)[1L]
assert_error(predict_er(bad), "Column names must be unique")

cat("PASS: 381 reference predictions, column order, extra columns, batch invariance,\n",
    "training-median imputation and invalid-input checks.\n")
