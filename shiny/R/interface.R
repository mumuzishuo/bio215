# Shared line icons and form controls, rendered locally.
glyph <- function(name, size = 19) {
  paths <- c(
    patients = '<circle cx="9" cy="8" r="3.3"/><path d="M2.5 20v-2a5 5 0 0 1 5-5h3a5 5 0 0 1 5 5v2M16 5a3.2 3.2 0 0 1 0 6m2 3a5 5 0 0 1 3.5 4.8V20"/>',
    data = '<ellipse cx="12" cy="5" rx="8" ry="3"/><path d="M4 5v14c0 4 16 4 16 0V5M4 12c0 4 16 4 16 0"/>',
    dna = '<path d="M4 3c0 8 5 9 8 9s8 1 8 9M20 3c0 8-5 9-8 9s-8 1-8 9M5 5h14M7.5 9h9M7.5 15h9M5 19h14"/>',
    roc = '<path d="M3 3v18h18M6 17C6 6 9 5 20 5M10 17l1-1m3-3 1-1m3-3 1-1"/>',
    arrow = '<path d="M4 12h16m-6-6 6 6-6 6"/>',
    book = '<path d="M12 6Q8 3 2 5v14q5-2 10 1 5-3 10-1V5q-6-2-10 1v14"/>',
    plot = '<path d="M4 20V9m5 11V4m6 16V12m5 8V7"/>',
    pulse = '<path d="M2 12h5l3-8 4 16 3-8h5"/>',
    preset = '<rect x="3" y="3" width="18" height="18" rx="3"/><path d="M3 9h18M3 15h18M10 3v18"/>',
    download = '<path d="M12 3v12m-5-5 5 5 5-5M4 16v4h16v-4"/>'
  )
  HTML(sprintf('<svg class="glyph" aria-hidden="true" width="%d" height="%d" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round">%s</svg>', size, size, paths[[name]]))
}

brand <- HTML('<span class="wordmark"><svg width="39" height="39" viewBox="0 0 42 42" aria-hidden="true"><g fill="none" stroke-width="3.8"><path stroke="#008b86" d="M5 17Q4 13 9 10L18 5Q21 3 25 5L34 10Q37 12 37 16V26Q37 30 34 32L25 37Q21 39 18 37L9 32Q5 30 5 25"/><path stroke="#213f66" d="m6 23 10-6 10 7 10-6"/></g><circle fill="#12c4aa" cx="5.5" cy="23" r="4.4"/><circle fill="#213f66" cx="16" cy="17" r="3.6"/><circle fill="#008b86" cx="26" cy="24" r="3.6"/><circle fill="#12c4aa" cx="36.5" cy="18" r="4.4"/></svg><b>METABRIC</b><span>Explorer</span></span>')

segments <- function(id, label, choices) {
  div(class = "segmented", radioButtons(id, label, choices, inline = TRUE, width = "100%"))
}
stat_card <- function(number, label, icon = "roc") {
  div(class = "stat-card", div(class = paste("metric-icon", icon), glyph(icon, 24)),
      div(div(class = "stat-number", number), div(class = "stat-label", label)))
}
page_intro <- function(kicker, title, subtitle) {
  div(class = "page-intro", div(class = "eyebrow", kicker), h1(class = "page-title", title),
      p(class = "page-subtitle", subtitle))
}
chart_panel <- function(title, ..., control = NULL) {
  card(full_screen = TRUE, class = "viz-card",
       card_header(div(class = "chart-head", h3(title),
         div(class = "chart-toolbar", control,
           tags$button(type = "button", class = "export-chart", title = "Save chart as PNG",
                       `aria-label` = paste("Save", title, "as PNG"), glyph("download", 17))))), ...)
}
source_footer <- tags$footer(class = "source-footer",
  div("METABRIC Explorer", span("For research and teaching")),
  div(a("Dataset", href = "https://www.kaggle.com/datasets/raghadalharbi/breast-cancer-gene-expression-profiles-metabric", target = "_blank"),
      a("Attribution", href = "https://doi.org/10.5281/zenodo.4768794", target = "_blank"),
      a("Code and R package", href = "https://github.com/mumuzishuo/bio215/tree/codex/deployment-handoff-v1", target = "_blank")))

overview_page <- nav_panel("Overview", value = "overview",
  div(class = "home-hero",
    div(class = "hero-copy",
        div(class = "hero-kicker", span(), "METABRIC  /  Molecular atlas"),
        h1("Breast cancer", tags$br(), "transcriptomics"),
        p("Explore gene expression across 1,904 tumours and predict oestrogen receptor (ER) status from 15 genes."),
        div(class = "hero-actions",
            actionButton("go_database", tagList("Explore database", glyph("arrow")), class = "btn-primary"),
            actionButton("go_predict", tagList(glyph("pulse"), "Predict ER status"), class = "hero-outline")))),
  div(class = "stat-grid home-stats",
      stat_card(format_n(nrow(dataset)), "Patients", "patients"),
      stat_card(format_n(ncol(dataset)), "Data fields", "data"),
      stat_card(length(model_info$genes), "Genes in the model", "dna"),
      stat_card(sprintf("%.4f", champion$auroc), "Test AUROC · 381 patients", "roc")),
  div(class = "section-head", div(h2("Cohort overview"), p("Full dataset across five METABRIC cohorts.")),
      actionButton("go_visual", tagList("Explore charts", glyph("arrow", 17)), class = "link-action")),
  div(class = "overview-pair",
      chart_panel("Receptor status",
        control = segments("receptor", "Choose receptor", c("ER" = "er_status", "PR" = "pr_status", "HER2" = "her2_status")),
        div(class = "donut-wrap", plotlyOutput("overview_er", height = "228px"), uiOutput("receptor_legend")),
        textOutput("receptor_note", container = function(...) p(class = "chart-note", ...))),
      chart_panel("ER status by group",
        control = segments("composition", "Choose groups", c("Subtype" = "subtype", "Cohort" = "cohort", "Age" = "age")),
        plotlyOutput("overview_cohorts", height = "261px"),
        div(class = "comp-key", span(class = "swatch pos"), "ER positive", span(class = "swatch neg"), "ER negative",
            checkboxInput("as_share", "Show %", FALSE)))),
  div(class = "section-head", div(h2("Molecular profiles"), p("Compare expression patterns and mutation annotations in the full dataset."))),
  div(class = "atlas-pair",
      chart_panel("Expression by ER status",
        control = selectInput("overview_gene", "Panel gene", setNames(model_info$genes, toupper(model_info$genes)), width = "125px"),
        plotlyOutput("overview_density", height = "285px"), textOutput("overview_expression_note")),
      chart_panel("Most frequently altered genes",
        plotlyOutput("overview_mut", height = "285px"), textOutput("overview_mutation_note"))),
  source_footer)

visual_page <- nav_panel("Visualise", value = "visualise",
  page_intro("Data exploration", "Visualise the cohort", "Each view uses the patients selected in Database. Hover for values or use the download button beside a chart to save a PNG."),
  div(class = "cohort-line", glyph("patients"), textOutput("visual_count", inline = TRUE),
      actionButton("edit_filters", tagList("Edit filters", glyph("arrow", 16)), class = "link-action")),
  navset_tab(id = "viz_view",
    nav_panel("Distributions", value = "distributions",
      div(class = "controls",
        selectInput("plot_x", "X / distribution", choices = chart_choices, selected = "gata3", width = "100%"),
        selectInput("plot_y", "Y measurement", choices = chart_choices, selected = "mapt", width = "100%"),
        selectInput("plot_group", "Group by", choices = group_choices, selected = "er_status", width = "100%")),
      div(class = "atlas-pair",
        chart_panel("Distribution", control = segments("dist_kind", "Distribution type", c("Violin" = "violin", "Box" = "box", "Histogram" = "histogram")),
          plotlyOutput("distribution_plot", height = "385px"), textOutput("distribution_note")),
        chart_panel("Paired values", control = segments("pair_kind", "Pair plot", c("Scatter" = "scatter", "Density" = "density")),
          plotlyOutput("relation_plot", height = "385px"), textOutput("correlation_note"))),
      p(class = "small-note", "Expression values use the supplied mRNA z-scores. Density shows pooled counts in two-dimensional bins. Histograms use the same bin edges across groups.")),
    nav_panel("Gene panel", value = "panel",
      div(class = "controls two",
        selectInput("matrix_group", "Compare median expression by", group_choices, selected = subtype_field, width = "100%"),
        downloadButton("download_matrix", "Download both matrices", class = "btn-light")),
      div(class = "atlas-pair",
        chart_panel("Median expression", plotlyOutput("profile_plot", height = "500px"),
          p(class = "chart-note", "Each column represents one group. Hover for sample size and median mRNA z-score.")),
        chart_panel("Gene correlations",
          div(class = "matrix-scroll", tabindex = "0", role = "region", `aria-label` = "Gene correlation heatmap",
              plotlyOutput("correlation_plot", height = "500px")),
          p(class = "chart-note", "Spearman correlation across the selected patients. Blank cells indicate constant measurements.")))),
    nav_panel("Mutations", value = "mutations",
      div(class = "controls two",
          selectInput("mut_n", "Number of genes", c(8, 12, 20), selected = 12, width = "100%"),
          downloadButton("download_mutations", "Download all 173 genes", class = "btn-light")),
      div(class = "atlas-pair",
        chart_panel("Mutation frequency", plotlyOutput("mutation_rank", height = "470px"), textOutput("mutation_insight")),
        chart_panel("Frequency by ER status", plotlyOutput("mutation_er", height = "470px"), textOutput("mutation_groups"))),
      p(class = "small-note", "A nonzero annotation counts once per patient and gene. Genes are ranked across the selected patients. Each ER group uses its own denominator."))),
  source_footer)

