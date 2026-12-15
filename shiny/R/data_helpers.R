read_metabric <- function(path) {
  if (!file.exists(path)) stop("The complete METABRIC CSV is missing from the app data folder.")
  expected <- "c619471beb87af0f9fd4e4a40058654d"
  if (unname(tools::md5sum(path)) != expected) {
    stop("This data file differs from the version verified with the model. Restore the supplied CSV.")
  }
  d <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(nrow(d) == 1904L, ncol(d) == 693L, !anyDuplicated(d$patient_id))
  d
}

clinical_descriptions <- c(
  patient_id = "Patient identifier supplied in the public source table.",
  age_at_diagnosis = "Age at breast cancer diagnosis, in years.",
  type_of_breast_surgery = "Reported breast surgery category; blank values are unrecorded.",
  cancer_type = "Broad cancer classification supplied by the source.",
  cancer_type_detailed = "Detailed cancer classification supplied by the source.",
  cellularity = "Reported tumour cellularity category: Low, Moderate or High.",
  chemotherapy = "Recorded chemotherapy indicator: 1 = yes, 0 = no.",
  `pam50_+_claudin-low_subtype` = "PAM50 / claudin-low subtype annotation; retained for exploration, excluded from prediction inputs.",
  cohort = "Internal METABRIC cohort index (1-5); not an independent external validation dataset.",
  er_status_measured_by_ihc = "IHC ER annotation. The source spelling 'Positve' is preserved; this field is not a prediction input.",
  er_status = "Curated ER status, Positive or Negative; this is the classifier's target label.",
  neoplasm_histologic_grade = "Reported histological tumour grade (1-3); missing values remain missing.",
  her2_status_measured_by_snp6 = "HER2 copy-number category measured by SNP6: NEUTRAL, LOSS, GAIN or UNDEF.",
  her2_status = "Reported HER2 receptor status; exploratory metadata, not a prediction input.",
  tumor_other_histologic_subtype = "Reported histological subtype, including Ductal/NST and Lobular categories.",
  hormone_therapy = "Recorded hormone-therapy indicator: 1 = yes, 0 = no; excluded from prediction inputs.",
  inferred_menopausal_state = "Inferred menopausal category: Pre or Post.",
  integrative_cluster = "METABRIC integrative cluster label, including separate 4ER+ and 4ER- categories.",
  primary_tumor_laterality = "Reported left or right breast laterality.",
  lymph_nodes_examined_positive = "Reported number of positive examined lymph nodes.",
  mutation_count = "Source-provided aggregate mutation count; not necessarily the count of nonzero fields in this panel.",
  nottingham_prognostic_index = "Source-provided Nottingham Prognostic Index, a composite clinical score.",
  oncotree_code = "OncoTree classification code supplied by the source.",
  overall_survival_months = "Recorded overall-survival follow-up duration in months.",
  overall_survival = "Source survival indicator: 1 = Living, 0 = deceased in this CSV, verified against death_from_cancer.",
  pr_status = "Reported progesterone-receptor status; exploratory metadata, not a prediction input.",
  radio_therapy = "Recorded radiotherapy indicator: 1 = yes, 0 = no.",
  `3-gene_classifier_subtype` = "Source three-gene classifier subtype; excluded from prediction inputs.",
  tumor_size = "Reported tumour size in millimetres.",
  tumor_stage = "Reported tumour stage (0-4); this field has substantial missingness.",
  death_from_cancer = "Source vital-status category: Living, Died of Disease or Died of Other Causes."
)

make_dictionary <- function(data, genes) {
  fields <- names(data)
  mutation <- grepl("_mut$", fields)
  clinical <- fields %in% names(clinical_descriptions)
  block <- ifelse(clinical, "Clinical", ifelse(mutation, "Mutation", "mRNA"))
  description <- vapply(seq_along(fields), function(i) {
    f <- fields[i]
    if (clinical[i]) return(unname(clinical_descriptions[f]))
    gene <- toupper(sub("_mut$", "", f))
    if (mutation[i]) paste0("Reported mutation annotation for ", gene,
      "; source '0' means no mutation recorded in this field. Other values are annotation strings.")
    else paste0("Provided cohort-standardised mRNA expression z-score for ", gene,
      ". Do not interpret as counts or TPM.")
  }, character(1))
  missing <- vapply(data, function(x) sum(is.na(x) | trimws(as.character(x)) == ""), integer(1))
  data.frame(field = fields, block = block, description = description,
             storage_type = vapply(data, function(x) class(x)[1L], character(1)),
             missing_n = unname(missing), missing_percent = round(100 * missing / nrow(data), 2),
             model_input = ifelse(fields %in% genes, "Required gene", "No"),
             stringsAsFactors = FALSE, row.names = NULL)
}

filter_metabric <- function(data, er, cohorts, age, subtype = "All", query = "", ids = "") {
  keep <- data$er_status %in% er & as.character(data$cohort) %in% as.character(cohorts)
  if (length(age) == 2L && all(is.finite(age))) {
    keep <- keep & (is.na(data$age_at_diagnosis) |
                    (data$age_at_diagnosis >= age[1L] & data$age_at_diagnosis <= age[2L]))
  }
  if (length(subtype) && subtype != "All") {
    keep <- keep & data[["pam50_+_claudin-low_subtype"]] == subtype
  }
  if (length(query) && nzchar(trimws(query))) {
    needle <- tolower(trimws(query))
    hits <- rep(FALSE, nrow(data))
    for (f in names(clinical_descriptions)) {
      hits <- hits | (!is.na(data[[f]]) & grepl(needle, tolower(as.character(data[[f]])), fixed = TRUE))
    }
    keep <- keep & hits
  }
  if (length(ids) && nzchar(trimws(ids))) {
    tokens <- trimws(strsplit(ids, "[,;[:space:]]+")[[1L]])
    keep <- keep & as.character(data$patient_id) %in% tokens[nzchar(tokens)]
  }
  data[which(keep), , drop = FALSE]
}

read_prediction_csv <- function(path, max_rows = 10000L) {
  d <- tryCatch(utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                                fileEncoding = "UTF-8-BOM", nrows = max_rows + 1L),
                error = function(e) stop("Could not read the CSV. Use the downloaded comma-separated template.", call. = FALSE))
  if (nrow(d) == 0L) stop("The CSV contains no sample rows.", call. = FALSE)
  if (nrow(d) > max_rows) stop("Upload at most 10,000 samples per CSV.", call. = FALSE)
  if (anyDuplicated(names(d))) stop("The CSV contains duplicate column names.", call. = FALSE)
  d
}

score_frame <- function(data) {
  predictions <- metabricER::predict_er(data, type = "both")
  id_column <- intersect(c("sample_id", "patient_id"), names(data))
  ids <- sprintf("Sample_%04d", seq_len(nrow(data)))
  if (length(id_column)) {
    supplied <- as.character(data[[id_column[1L]]])
    valid <- !is.na(supplied) & nzchar(trimws(supplied))
    ids[valid] <- supplied[valid]
  }
  data.frame(sample_id = ids, predictions,
             model_version = metabricER::er_model_info()$model_version,
             check.names = FALSE, stringsAsFactors = FALSE)
}

manual_frame <- function(input, genes) {
  vals <- lapply(genes, function(g) {
    v <- input[[paste0("gene_", g)]]
    if (is.null(v) || !length(v)) NA_real_ else as.numeric(v)
  })
  names(vals) <- genes
  as.data.frame(vals, check.names = FALSE)
}

gene_label <- function(name) {
  if (name %in% names(clinical_descriptions)) gsub("_", " ", name, fixed = TRUE) else toupper(name)
}

roc_coordinates <- function(y, p) {
  ord <- order(p, decreasing = TRUE)
  y <- y[ord]; p <- p[ord]
  last <- c(which(diff(p) != 0), length(p))
  data.frame(fpr = c(0, cumsum(1 - y)[last] / sum(1 - y)),
             tpr = c(0, cumsum(y)[last] / sum(y)))
}
