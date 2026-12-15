# Run from the repository root after installing the app dependencies and metabricER.
project_dir <- normalizePath(if (dir.exists("shiny")) "." else "bio215")
old_dir <- setwd(file.path(project_dir, "shiny"))
app_env <- new.env(parent = globalenv())
sys.source("app.R", envir = app_env)
setwd(old_dir)
with(app_env, {
  stopifnot(nrow(dataset) == 1904L, ncol(dataset) == 693L,
            nrow(dictionary) == 693L, !anyDuplicated(dictionary$field),
            all(nzchar(dictionary$description)), sum(dictionary$model_input == "Required gene") == 15L,
            sum(dictionary$block == "Clinical") == 31L,
            sum(dictionary$block == "mRNA") == 489L, sum(dictionary$block == "Mutation") == 173L)
  # Check numerical chart data against source columns, independently of Plotly.
  for (mode in c("age", "cohort", "subtype")) {
    m <- composition_counts(mode)
    stopifnot(sum(m) == 1904, all(colSums(m) == c(1459, 445)), all(rowSums(m) > 0))
  }
  full_panel <- panel_matrices(dataset, subtype_field)
  stopifnot(identical(dim(full_panel$profile), c(15L, 7L)),
            all(abs(diag(full_panel$corr) - 1) < 1e-12),
            abs(full_panel$corr["GATA3", "MAPT"] - cor(rank(dataset$gata3), rank(dataset$mapt))) < 1e-12,
            full_panel$profile["GATA3", "LumA (n=679)"] == median(dataset$gata3[dataset[[subtype_field]] == "LumA"]))
  neg <- dataset[dataset$er_status == "Negative", ]
  neg_mut <- mutation_summary(neg)
  stopifnot(nrow(full_mut) == 173, full_mut$gene[1] == "PIK3CA", full_mut$annotated[1] == 795,
            all(is.na(neg_mut$ER_positive)), all(neg_mut$ER_negative == neg_mut$frequency),
            neg_mut$annotated[neg_mut$gene == "TP53"] == sum(neg$tp53_mut != "0"),
            all(is.na(panel_matrices(neg[1:2, ], "er_status")$corr)))
  full <- filter_metabric(dataset, c("Positive", "Negative"), as.character(1:5), age_limits)
  stopifnot(identical(full, dataset))
  stopifnot(nrow(filter_metabric(dataset, "Positive", 1:5, age_limits)) == 1459L,
            nrow(filter_metabric(dataset, "Negative", 1:5, age_limits)) == 445L,
            nrow(filter_metabric(dataset, character(0), 1:5, age_limits)) == 0L,
            nrow(filter_metabric(dataset, c("Positive", "Negative"), character(0), age_limits)) == 0L)
  expected_cohorts <- c(481L, 286L, 734L, 236L, 167L)
  for (i in 1:5) stopifnot(nrow(filter_metabric(dataset, c("Positive", "Negative"), i, age_limits)) == expected_cohorts[i])
  stopifnot(identical(filter_metabric(dataset, c("Positive", "Negative"), 1:5, age_limits,
                                     ids = "0,2")$patient_id, c(0L, 2L)))
  basal <- filter_metabric(dataset, c("Positive", "Negative"), 1:5, age_limits, query = "Basal")
  stopifnot(nrow(basal) > 0L, all(basal[[subtype_field]] == "Basal"))
  copy <- tempfile(fileext = ".csv"); stopifnot(file.copy(data_path, copy))
  stopifnot(unname(tools::md5sum(copy)) == "c619471beb87af0f9fd4e4a40058654d")
  matching <- filter_metabric(dataset, "Negative", 3, age_limits)
  utils::write.csv(matching, copy, row.names = FALSE, na = "")
  downloaded <- utils::read.csv(copy, check.names = FALSE)
  stopifnot(ncol(downloaded) == 693L, identical(downloaded$patient_id, matching$patient_id))
})

fixture <- utils::read.csv(system.file("extdata", "parity_input.csv", package = "metabricER"), check.names = FALSE)
expected <- utils::read.csv(system.file("extdata", "parity_expected.csv", package = "metabricER"), stringsAsFactors = FALSE)
upload_path <- tempfile(fileext = ".csv")
utils::write.csv(fixture, upload_path, row.names = FALSE)
shiny::testServer(app_env$server, {
  session$setInputs(er_filter = c("Positive", "Negative"), cohort_filter = as.character(1:5),
                    age_filter = app_env$age_limits, subtype_filter = "All", clinical_search = "", patient_ids = "",
                    display_columns = app_env$default_columns, plot_x = "gata3", plot_y = "mapt", plot_group = "er_status")
  stopifnot(nrow(cohort()) == 1904L, grepl("1,904", output$cohort_count, fixed = TRUE))
  session$setInputs(er_filter = "Negative")
  stopifnot(nrow(cohort()) == 445L)
  session$setInputs(er_filter = character(0))
  stopifnot(nrow(cohort()) == 0L)
  session$setInputs(er_filter = c("Positive", "Negative"))
  for (plot in c("overview_er", "overview_cohorts", "distribution_plot", "relation_plot", "roc_plot", "confusion_plot")) {
    value <- output[[plot]]
    stopifnot(!is.null(value))
  }
  session$setInputs(overview_gene = "gata3", receptor = "her2_status", composition = "age",
                    dist_kind = "histogram", pair_kind = "density", mut_n = "12",
                    matrix_group = app_env$subtype_field, importance_metric = "logloss")
  stopifnot(receptor()$n[["Positive"]] == 236L, nrow(top_genes()) == 12L)
  for (plot in c("overview_density", "overview_mut", "profile_plot", "correlation_plot",
                 "mutation_rank", "mutation_er", "importance_plot", "test_scores")) {
    stopifnot(!is.null(output[[plot]]))
  }
  session$setInputs(load_example = 1)
  session$setInputs(csv_predict = 1)
  stopifnot(sum(csv_state$result$predicted_class == "Positive") == 5L, !is.null(output$batch_scores))
  values <- as.list(app_env$examples[1L, , drop = FALSE])
  names(values) <- paste0("gene_", names(values))
  do.call(session$setInputs, values)
  session$setInputs(manual_predict = 1)
  stopifnot(manual_state$result$predicted_class == "Positive",
            abs(manual_state$result$probability_positive - metabricER::predict_er(app_env$examples[1L, , drop = FALSE], "prob")) < 1e-12)
  session$setInputs(cohort_filter = "1")
  stopifnot(!is.null(manual_state$result))
  session$setInputs(gene_gata3 = NA_real_)
  stopifnot(is.null(manual_state$result))
  session$setInputs(manual_predict = 2)
  stopifnot(manual_state$result$n_imputed == 1L)
  session$setInputs(csv_file = data.frame(name = "reference.csv", size = file.info(upload_path)$size,
                                         type = "text/csv", datapath = upload_path))
  session$setInputs(csv_predict = 2)
  stopifnot(nrow(csv_state$result) == 381L,
            max(abs(csv_state$result$probability_positive - expected$probability_positive)) < 1e-12,
            identical(csv_state$result$predicted_class, expected$predicted_class))
  invalid <- tempfile(fileext = ".csv")
  utils::write.csv(fixture[, -1L], invalid, row.names = FALSE)
  session$setInputs(csv_file = data.frame(name = "missing_gene.csv", size = file.info(invalid)$size,
                                         type = "text/csv", datapath = invalid))
  stopifnot(is.null(csv_state$result))
  session$setInputs(csv_predict = 3)
  stopifnot(is.null(csv_state$result), grepl("Missing required gene columns", csv_state$error, fixed = TRUE))
  utils::write.csv(fixture[FALSE, ], invalid, row.names = FALSE)
  session$setInputs(csv_file = data.frame(name = "empty.csv", size = file.info(invalid)$size,
                                         type = "text/csv", datapath = invalid))
  stopifnot(is.null(csv_state$result), is.null(csv_state$frame), grepl("no sample rows", csv_state$error, fixed = TRUE))
})
cat("PASS: complete data and 693-field dictionary; cohort/search filters; full/filtered CSV identity;\n")
cat("PASS: reactive plots, manual scoring, saved-median imputation and stale-result clearing;\n")
cat("PASS: 381 uploaded predictions match the R package; invalid uploads clear previous results.\n")
cat("PASS: subgroup medians, ranks, missing groups, 173 mutation fields, built-in example and new plots.\n")
