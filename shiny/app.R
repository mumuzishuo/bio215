required_packages <- c("shiny", "bslib", "DT", "plotly", "metabricER")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace,
                                             quietly = TRUE, FUN.VALUE = logical(1))]
if (length(missing_packages)) stop("Install these packages before opening the app: ",
                                   paste(missing_packages, collapse = ", "))
suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(DT)
  library(plotly)
})
options(shiny.maxRequestSize = 20 * 1024^2)
app_dir <- normalizePath(getwd(), winslash = "/")
source(file.path(app_dir, "R", "data_helpers.R"), local = TRUE)
data_path <- file.path(app_dir, "data", "METABRIC_RNA_Mutation.csv")
if (!file.exists(data_path)) data_path <- file.path(app_dir, "..", "data", "METABRIC_RNA_Mutation.csv")
dataset <- read_metabric(data_path)
model_info <- metabricER::er_model_info()
if (model_info$model_id != "metabric-er-enet-1.0.0") stop("This app requires the evaluated model metabric-er-enet-1.0.0.")
examples <- metabricER::example_er()
dictionary <- make_dictionary(dataset, model_info$genes)
performance <- read.csv(file.path(app_dir, "data", "test_performance.csv"), check.names = FALSE)
test_predictions <- read.csv(file.path(app_dir, "data", "test_predictions.csv"), stringsAsFactors = FALSE)
champion <- performance[1L, , drop = FALSE]
stopifnot(abs(champion$threshold - model_info$threshold) < 1e-12)
teal <- "#087f8c"; rose <- "#b95e73"; navy <- "#183446"
status_colours <- c(Negative = rose, Positive = teal)
default_columns <- c("patient_id", "age_at_diagnosis", "er_status", "her2_status", "pr_status",
                     "pam50_+_claudin-low_subtype", "cohort", "tumor_size", "tumor_stage")
numeric_fields <- names(dataset)[vapply(dataset, is.numeric, logical(1))]
numeric_fields <- setdiff(numeric_fields, "patient_id")
numeric_fields <- intersect(numeric_fields, dictionary$field[dictionary$block != "Mutation"])
chart_choices <- stats::setNames(numeric_fields, vapply(numeric_fields, gene_label, character(1)))
subtype_field <- "pam50_+_claudin-low_subtype"
age_limits <- c(floor(min(dataset$age_at_diagnosis)), ceiling(max(dataset$age_at_diagnosis)))
plot_style <- function(p, x = NULL, y = NULL) {
  plotly::layout(p, font = list(family = "Segoe UI, sans-serif", color = navy, size = 12),
                 paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
                 margin = list(l = 55, r = 20, t = 45, b = 55),
                 xaxis = list(title = x, zeroline = FALSE, gridcolor = "#edf1f4"),
                 yaxis = list(title = y, zeroline = FALSE, gridcolor = "#edf1f4"),
                 legend = list(orientation = "h", y = 1.03, yanchor = "bottom", x = 0))
}
page_intro <- function(kicker, title, subtitle) {
  tagList(div(class = "eyebrow", kicker), h1(class = "page-title", title),
           p(class = "page-subtitle", subtitle))
}
stat_card <- function(number, label) {
  div(class = "stat-card", div(class = "stat-accent"),
      div(class = "stat-number", number), div(class = "stat-label", label))
}
source_footer <- div(class = "source-footer",
  "METABRIC Explorer · BIO215 project · ",
  a("Source dataset", href = "https://www.kaggle.com/datasets/raghadalharbi/breast-cancer-gene-expression-profiles-metabric", target = "_blank"),
  " · ", a("Version / attribution", href = "https://doi.org/10.5281/zenodo.4768794", target = "_blank"),
  " · ", a("Code and R package", href = "https://github.com/mumuzishuo/bio215", target = "_blank"))

ui <- page_navbar(
  title = tags$span(tags$span(class = "brand-mark", "ER"), "METABRIC", tags$span(style = "font-weight:400", "Explorer")),
  id = "main_nav", selected = "overview", fillable = FALSE,
  window_title = "METABRIC Explorer | Cohort and ER prediction",
  theme = bs_theme(version = 5, bg = "#f5f7f9", fg = navy, primary = teal,
                    base_font = "Segoe UI, system-ui, sans-serif"),
  header = tags$head(tags$link(rel = "stylesheet", type = "text/css", href = "style.css")),
  nav_panel("Overview", value = "overview",
    div(class = "hero",
      div(div(class = "eyebrow", "BREAST CANCER · TRANSCRIPTOMICS"),
          h1("Explore METABRIC.", tags$br(), tags$span("Predict ER status.")),
          p(class = "lead", "Browse 1,904 tumours, inspect molecular patterns and run the evaluated 15-gene classifier."),
          div(class = "hero-actions", actionButton("go_database", "Explore the dataset", class = "btn-primary"),
              actionButton("go_predict", "Try a prediction", class = "btn-light")),
          p(class = "hero-note", "A research and teaching resource using the supplied METABRIC expression scale.")),
      card(card_header("THE COHORT AT A GLANCE"),
           plotlyOutput("overview_er", height = "255px"),
           p(class = "small-note", "Curated ER labels in the complete source table. ER status is the prediction target."))),
    div(class = "stat-grid", stat_card("1,904", "Patients in the source dataset"),
        stat_card("693", "Clinical, mRNA and mutation fields"),
        stat_card("15", "Gene measurements per prediction"),
        stat_card("0.9942", "AUROC in the 381-patient test set")),
    layout_columns(col_widths = c(7, 5),
      card(card_header("ER STATUS ACROSS INTERNAL COHORTS"), plotlyOutput("overview_cohorts", height = "300px")),
      card(card_header("FROM DATA TO A COMPACT CLASSIFIER"),
           p("METABRIC combines molecular and clinical measurements to study breast cancer heterogeneity. This explorer presents the complete public processed table."),
           p("The classifier uses mRNA expression only. Clinical receptor annotations, treatments, subtype labels and survival fields remain available for exploration."),
           div(class = "model-metric", "Held-out accuracy", tags$strong("96.85%")),
           div(class = "model-metric", "Brier score", tags$strong("0.02241")),
           div(class = "model-metric", "Fixed decision threshold", tags$strong("0.545")),
           p(class = "small-note", "Evaluation is within METABRIC. IHC concordance concerns the same patients; it is not external-patient validation."))),
    source_footer),
  nav_panel("Database", value = "database",
    page_intro("COHORT EXPLORER", "Find the patients behind the patterns.",
               "Filter the source cohort, choose fields and export matching patients. All 693 original columns remain available."),
    layout_sidebar(
      sidebar = sidebar(width = 285, title = "Cohort filters",
        checkboxGroupInput("er_filter", "Curated ER status", choices = c("Positive", "Negative"),
                            selected = c("Positive", "Negative"), inline = TRUE),
        checkboxGroupInput("cohort_filter", "Internal cohort", choices = as.character(1:5),
                            selected = as.character(1:5), inline = TRUE),
        sliderInput("age_filter", "Age at diagnosis (years)", min = age_limits[1L],
                     max = age_limits[2L], value = age_limits, step = 1),
        selectInput("subtype_filter", "PAM50 / claudin-low subtype",
                     choices = c("All subtypes" = "All", sort(unique(dataset[[subtype_field]])))),
        textInput("clinical_search", "Search clinical fields", placeholder = "e.g. Basal or MASTECTOMY"),
        textInput("patient_ids", "Patient IDs (optional)", placeholder = "e.g. 0, 2, 5"),
        actionButton("reset_filters", "Reset cohort filters", class = "btn-light"),
        p(class = "small-note", "These filters also define the cohort in Visualise. Predictions use only the inputs supplied on the Predict page.")),
      div(class = "filter-count", textOutput("cohort_count")),
      navset_card_tab(
        nav_panel("Patients",
          div(class = "download-row", downloadButton("download_full", "Full source CSV", class = "btn-primary"),
              downloadButton("download_filtered", "Filtered cohort CSV", class = "btn-light")),
          layout_columns(col_widths = c(4, 8),
            selectInput("field_group", "Field group", choices = c("Clinical" = "Clinical", "15-gene model panel" = "Panel", "All mRNA" = "mRNA", "Mutation annotations" = "Mutation", "All fields" = "All")),
            selectizeInput("display_columns", "Displayed columns (up to 30)", choices = names(dataset),
                            selected = default_columns, multiple = TRUE,
                            options = list(maxItems = 30, plugins = list("remove_button")))),
          p(class = "small-note", "Select any source field. Both CSV downloads include all 693 columns; table sorting changes the display order."),
          DTOutput("patient_table", fill = FALSE)),
        nav_panel("Field guide",
          p(class = "small-note", "Every source field is documented, including units, missingness and whether it is a model input. The original source coding and spellings are preserved."),
          downloadButton("download_dictionary", "Download field guide", class = "btn-light"),
          DTOutput("dictionary_table", fill = FALSE)))),
    source_footer),
  nav_panel("Visualise", value = "visualise",
    page_intro("INTERACTIVE VISUALISATION", "Inspect expression and clinical patterns.",
               "Charts use the current Database cohort. Hover for values, drag to zoom and use the chart toolbar to save an image."),
    div(class = "filter-count", textOutput("visual_count")),
    layout_columns(col_widths = c(4, 4, 4),
      selectInput("plot_x", "X / distribution variable", choices = chart_choices, selected = "gata3"),
      selectInput("plot_y", "Y variable", choices = chart_choices, selected = "mapt"),
      selectInput("plot_group", "Colour / grouping", choices = c("Curated ER status" = "er_status", "Internal cohort" = "cohort", "PAM50 / claudin-low" = subtype_field), selected = "er_status")),
    layout_columns(col_widths = c(6, 6),
      card(full_screen = TRUE, card_header("EXPRESSION / VALUE DISTRIBUTION"), plotlyOutput("distribution_plot", height = "390px")),
      card(full_screen = TRUE, card_header("PAIRED MEASUREMENTS"), plotlyOutput("relation_plot", height = "390px"), textOutput("correlation_note"))),
    p(class = "small-note", "mRNA values are the supplied cohort-level z-scores. Patterns and correlations are descriptive and do not establish a biological mechanism."),
    source_footer),
  nav_panel("Predict", value = "predict",
    page_intro("15-GENE ER CLASSIFIER", "One model. Two ways to enter your data.",
               "Upload a CSV or enter one sample. Both routes use the same evaluated model as the metabricER R package."),
    div(class = "input-notice", tags$strong("Input scale matters. "),
        "Supply the existing METABRIC mRNA z-score scale, rather than counts or TPM. Do not standardise each uploaded batch. Individual missing measurements use the saved training medians; a completely missing sample cannot be predicted."),
    navset_card_tab(
      nav_panel("Upload CSV",
        layout_columns(col_widths = c(4, 8),
          div(downloadButton("download_template", "Download example / template", class = "btn-light"),
              p(class = "small-note", "The example includes five ER+ and five ER- training samples and all 15 required gene columns."),
              fileInput("csv_file", "Choose a comma-separated CSV", accept = c(".csv", "text/csv")),
              p(class = "small-note", "Up to 20 MB and 10,000 samples. An optional sample_id or patient_id column is retained as the output identifier. Extra columns are ignored by the model."),
              actionButton("csv_predict", "Run batch prediction", class = "btn-primary")),
          div(uiOutput("csv_status"), DTOutput("upload_preview", fill = FALSE))),
        card(style = "margin-top:22px", card_header("BATCH RESULTS"),
             uiOutput("csv_result_status"), DTOutput("csv_results", fill = FALSE), uiOutput("csv_download_ui"))),
      nav_panel("Manual entry",
        layout_columns(col_widths = c(7, 5),
          div(div(class = "download-row", actionButton("manual_positive", "Load ER+ example", class = "btn-light"),
                  actionButton("manual_negative", "Load ER- example", class = "btn-light")),
              div(class = "gene-grid", lapply(model_info$genes, function(g) {
                numericInput(paste0("gene_", g), toupper(g), value = examples[1L, g], step = 0.01)
              })),
              actionButton("manual_predict", "Predict this sample", class = "btn-primary")),
          div(p(class = "small-note", "All inputs are mRNA z-scores. A blank measurement is treated as NA. Results clear when an input changes."),
              uiOutput("manual_result"), uiOutput("manual_download_ui"))))),
    p(class = "small-note", "ER-positive scores refer to the curated ER-status task. The fixed cutoff is 0.545. Model v1.0.0; no additional probability calibration is applied here."),
    source_footer),
  nav_panel("Model", value = "model",
    page_intro("EVALUATION & REPRODUCIBILITY", "Know what the model was tested on.",
               "The elastic net classifier was evaluated in 381 held-out METABRIC patients. The model and threshold remain fixed."),
    div(class = "stat-grid", stat_card("0.9942", "Held-out AUROC"), stat_card("96.85%", "Held-out accuracy"),
        stat_card("0.9677", "PR-AUC for the minority ER- class"), stat_card("0.02241", "Brier score")),
    layout_columns(col_widths = c(6, 6),
      card(card_header("HELD-OUT ROC CURVE"), plotlyOutput("roc_plot", height = "340px")),
      card(card_header("CLASSIFICATIONS AT THE FIXED CUTOFF"), plotlyOutput("confusion_plot", height = "340px"))),
    card(card_header("MODEL DETAILS"),
         p("Input: 15 mRNA gene columns. The package derives seven additional features and applies the frozen elastic net coefficients. Positive scores at or above 0.545 receive the Positive class."),
         p("The 80/20 split contains 1,523 training patients and 381 test patients, with no patient overlap. The supplied expression table was standardised upstream across the cohort. Fixed-panel development CV therefore has a narrower interpretation than a completely independent gene-selection pipeline."),
         p("The clinical IHC comparison uses the same patients. Internal cohort-held-out analyses remain within METABRIC. Neither is an independent external-patient validation."),
         p("Linear model contributions describe the 22-feature representation on the log-odds scale. The interaction and panel-SD terms are not complete original-gene SHAP attributions; model associations do not prove mechanisms."),
         downloadButton("download_performance", "Download evaluated model metrics", class = "btn-light"),
         p(class = "small-note", "Reported PR-AUC point estimates use precrec in the original pipeline. The existing bootstrap PR-AUC implementation uses a different formula; its intervals should be harmonised before final reporting. This app shows the original point estimates.")),
    source_footer),
  nav_panel("Guide", value = "guide",
    page_intro("START HERE", "A short guide to the explorer.", "From a cohort question to a reproducible prediction."),
    layout_columns(col_widths = c(7, 5),
      card(card_header("HOW TO USE THE WEBSITE"),
        div(class = "guide-step", h4("01  Define a cohort"), p("Open Database. Select ER status, internal cohorts, age and subtype. Use clinical search or enter exact patient IDs. The count and table update together.")),
        div(class = "guide-step", h4("02  Inspect fields and download data"), p("Choose a field group and displayed columns. Field guide describes every source column. Full source CSV preserves the original file; Filtered cohort CSV contains all columns for matching patients.")),
        div(class = "guide-step", h4("03  Explore relationships"), p("Open Visualise to inspect distributions and paired measurements in the same filtered cohort. Choose variables and grouping, then hover or zoom.")),
        div(class = "guide-step", h4("04  Run the model"), p("On Predict, download the example CSV and upload it, or use Manual entry. Click the prediction button. Check class, ER-positive score and how many measurements were imputed.")),
        div(class = "guide-step", h4("05  Export and reproduce"), p("Download prediction results as CSV. The same inputs can be scored with metabricER::predict_er(newdata, type = 'both'). Inspect Model for evaluation context."))),
      card(card_header("SOURCE & CONTACT"),
        p("Processed data: Raghad Alharbi's METABRIC CSV distribution, with 1,904 patients and 693 fields. This app uses the file matching Zenodo v1, MD5 c619471beb87af0f9fd4e4a40058654d."),
        tags$ul(tags$li(a("Kaggle dataset", href = "https://www.kaggle.com/datasets/raghadalharbi/breast-cancer-gene-expression-profiles-metabric", target = "_blank")),
                tags$li(a("Zenodo v1 / CC BY 4.0 attribution", href = "https://doi.org/10.5281/zenodo.4768794", target = "_blank")),
                tags$li(a("Curtis et al., Nature (2012)", href = "https://doi.org/10.1038/nature10983", target = "_blank")),
                tags$li(a("Pereira et al., Nature Communications (2016)", href = "https://doi.org/10.1038/ncomms11479", target = "_blank"))),
        p("Website and R-package maintainer: Shengjie Sun"),
        a("sunshengjie383@163.com", href = "mailto:sunshengjie383@163.com"),
        p(class = "small-note", "BIO215 coursework project. The website deployment URL will be recorded after online testing."))),
    source_footer),
  nav_spacer(), nav_item(tags$span(class = "navbar-text", "MODEL 1.0.0"))
)

source(file.path(app_dir, "R", "server.R"), local = TRUE)
app <- shinyApp(ui, server)
app
