server <- function(input, output, session) {
  csv_state <- reactiveValues(frame = NULL, result = NULL, error = NULL)
  manual_state <- reactiveValues(result = NULL, error = NULL)
  cohort <- reactive({
    age <- input$age_filter
    if (is.null(age)) age <- age_limits
    subtype <- input$subtype_filter
    if (is.null(subtype)) subtype <- "All"
    filter_metabric(dataset, input$er_filter, input$cohort_filter, age, subtype,
                     input$clinical_search, input$patient_ids)
  })
  observeEvent(input$go_database, nav_select("main_nav", "database", session = session))
  observeEvent(input$go_predict, nav_select("main_nav", "predict", session = session))
  observeEvent(input$reset_filters, {
    updateCheckboxGroupInput(session, "er_filter", selected = c("Positive", "Negative"))
    updateCheckboxGroupInput(session, "cohort_filter", selected = as.character(1:5))
    updateSliderInput(session, "age_filter", value = age_limits)
    updateSelectInput(session, "subtype_filter", selected = "All")
    updateTextInput(session, "clinical_search", value = "")
    updateTextInput(session, "patient_ids", value = "")
  })
  observeEvent(input$field_group, {
    group <- input$field_group
    fields <- switch(group, Clinical = names(clinical_descriptions),
                      Panel = c("patient_id", "er_status", model_info$genes),
                      mRNA = c("patient_id", dictionary$field[dictionary$block == "mRNA"]),
                      Mutation = c("patient_id", dictionary$field[dictionary$block == "Mutation"]),
                      All = names(dataset))
    selected <- if (group == "Clinical") default_columns else head(fields, 18L)
    updateSelectizeInput(session, "display_columns", choices = fields, selected = selected, server = TRUE)
  }, ignoreInit = TRUE)
  output$cohort_count <- renderText(sprintf("%s of 1,904 patients · %s ER+ · %s ER-",
    format(nrow(cohort()), big.mark = ","), sum(cohort()$er_status == "Positive"), sum(cohort()$er_status == "Negative")))
  output$visual_count <- renderText(paste("Current Database cohort:", format(nrow(cohort()), big.mark = ","), "patients"))
  output$patient_table <- renderDT({
    columns <- intersect(input$display_columns, names(dataset))
    validate(need(length(columns) > 0L, "Choose at least one displayed column."))
    datatable(cohort()[, columns, drop = FALSE], rownames = FALSE, selection = "none",
               options = list(pageLength = 15, lengthMenu = c(15, 30, 60), scrollX = TRUE,
                              searching = FALSE, dom = "ltip"), class = "stripe hover compact")
  }, server = TRUE)
  output$dictionary_table <- renderDT(datatable(dictionary, rownames = FALSE, filter = "top",
    options = list(pageLength = 15, scrollX = TRUE), class = "stripe hover compact"), server = TRUE)
  output$download_full <- downloadHandler("METABRIC_RNA_Mutation.csv", function(file) {
    if (!file.copy(data_path, file, overwrite = TRUE)) stop("Could not prepare the source download.")
  }, contentType = "text/csv")
  output$download_filtered <- downloadHandler(function() paste0("METABRIC_filtered_", nrow(cohort()), ".csv"),
    function(file) write.csv(cohort(), file, row.names = FALSE, na = ""), contentType = "text/csv")
  output$download_dictionary <- downloadHandler("METABRIC_field_guide.csv",
    function(file) write.csv(dictionary, file, row.names = FALSE), contentType = "text/csv")
  output$overview_er <- renderPlotly({
    counts <- table(factor(dataset$er_status, levels = c("Positive", "Negative")))
    p <- plot_ly(labels = names(counts), values = as.numeric(counts), type = "pie", hole = 0.7,
                  sort = FALSE, marker = list(colors = c(teal, rose)),
                  textinfo = "none", hovertemplate = "%{label}<br>%{value} patients (%{percent})<extra></extra>")
    config(layout(p, showlegend = TRUE, legend = list(orientation = "h", x = 0.18, y = -0.05),
                   margin = list(l = 10, r = 10, b = 30, t = 5),
                   annotations = list(list(x = 0.5, y = 0.5, text = "<b>1,904</b><br>patients", showarrow = FALSE,
                                           font = list(size = 19, color = navy)))), displayModeBar = FALSE)
  })
  output$overview_cohorts <- renderPlotly({
    counts <- as.data.frame(table(cohort = factor(dataset$cohort, levels = 1:5),
                                  er = factor(dataset$er_status, levels = c("Positive", "Negative"))))
    p <- plot_ly(counts, x = ~cohort, y = ~Freq, color = ~er, colors = c(teal, rose), type = "bar",
                  hovertemplate = "Cohort %{x}<br>%{y} patients<extra>%{fullData.name}</extra>")
    config(layout(plot_style(p, "Internal cohort", "Patients"), barmode = "stack"), displayModeBar = FALSE)
  })
  chart_data <- reactive({
    req(input$plot_x, input$plot_y, input$plot_group)
    d <- cohort()
    validate(need(nrow(d) > 0L, "No patients match the Database filters. Reset or broaden the filters."))
    d$.chart_group <- as.character(d[[input$plot_group]])
    d$.chart_group[is.na(d$.chart_group) | !nzchar(d$.chart_group)] <- "Not recorded"
    d
  })
  output$distribution_plot <- renderPlotly({
    d <- chart_data(); f <- input$plot_x
    d <- d[is.finite(d[[f]]), , drop = FALSE]
    validate(need(nrow(d) > 0L, "No finite values for this variable in the current cohort."))
    p <- plot_ly(d, x = ~.chart_group, y = d[[f]], color = ~.chart_group,
                  colors = if (input$plot_group == "er_status") unname(status_colours[sort(unique(d$.chart_group))]) else "Set2",
                  type = "box", boxpoints = "outliers", text = ~paste("Patient", patient_id),
                  hovertemplate = "%{text}<br>%{x}<br>%{y:.4f}<extra></extra>")
    config(layout(plot_style(p, gene_label(input$plot_group), gene_label(f)), showlegend = FALSE), displaylogo = FALSE)
  })
  relation_data <- reactive({
    d <- chart_data()
    d[is.finite(d[[input$plot_x]]) & is.finite(d[[input$plot_y]]), , drop = FALSE]
  })
  output$relation_plot <- renderPlotly({
    d <- relation_data()
    validate(need(nrow(d) >= 2L, "At least two patients with paired measurements are needed."))
    p <- plot_ly(d, x = d[[input$plot_x]], y = d[[input$plot_y]], color = ~.chart_group,
                  colors = if (input$plot_group == "er_status") unname(status_colours[sort(unique(d$.chart_group))]) else "Set2",
                  type = "scatter", mode = "markers", marker = list(size = 7, opacity = 0.65),
                  text = ~paste("Patient", patient_id),
                  hovertemplate = "%{text}<br>X: %{x:.4f}<br>Y: %{y:.4f}<extra>%{fullData.name}</extra>")
    config(plot_style(p, gene_label(input$plot_x), gene_label(input$plot_y)), displaylogo = FALSE)
  })
  output$correlation_note <- renderText({
    d <- relation_data(); x <- d[[input$plot_x]]; y <- d[[input$plot_y]]
    if (nrow(d) < 3L || sd(x) == 0 || sd(y) == 0) return("Correlation requires variable paired measurements.")
    sprintf("Paired samples: %s · Spearman rho: %.3f", nrow(d), cor(x, y, method = "spearman"))
  })
  output$download_template <- downloadHandler("METABRIC_15gene_example.csv",
    function(file) write.csv(examples, file, row.names = FALSE), contentType = "text/csv")
  observeEvent(input$csv_file, {
    csv_state$frame <- NULL; csv_state$result <- NULL; csv_state$error <- NULL
    tryCatch({
      if (!grepl("\\.csv$", input$csv_file$name, ignore.case = TRUE)) stop("Select a CSV file.")
      csv_state$frame <- read_prediction_csv(input$csv_file$datapath)
    }, error = function(e) csv_state$error <- conditionMessage(e))
  }, ignoreNULL = TRUE)
  observeEvent(input$csv_predict, {
    csv_state$result <- NULL
    csv_state$error <- NULL
    tryCatch({
      if (is.null(csv_state$frame)) stop("Choose a CSV file before running the prediction.")
      csv_state$result <- score_frame(csv_state$frame)
    }, error = function(e) csv_state$error <- conditionMessage(e))
  })
  output$csv_status <- renderUI({
    if (!is.null(csv_state$error)) return(div(class = "error-state", csv_state$error))
    if (is.null(csv_state$frame)) return(div(class = "empty-state", "Upload a CSV to preview your samples."))
    div(class = "filter-count", sprintf("%s samples · %s columns · Required genes: %s/15",
      nrow(csv_state$frame), ncol(csv_state$frame), length(intersect(model_info$genes, names(csv_state$frame)))))
  })
  output$upload_preview <- renderDT({
    req(csv_state$frame)
    columns <- intersect(c("sample_id", "patient_id", model_info$genes), names(csv_state$frame))
    if (!length(columns)) columns <- head(names(csv_state$frame), 8L)
    datatable(head(csv_state$frame[, columns, drop = FALSE], 10L), rownames = FALSE,
               options = list(scrollX = TRUE, dom = "t"), selection = "none")
  }, server = FALSE)
  output$csv_results <- renderDT({
    req(csv_state$result)
    formatRound(datatable(csv_state$result, rownames = FALSE, selection = "none",
      options = list(pageLength = 10, scrollX = TRUE)), "probability_positive", 6L)
  }, server = TRUE)
  output$csv_result_status <- renderUI({
    if (is.null(csv_state$result)) return(div(class = "small-note", "Run a batch prediction to populate this table."))
    div(class = "filter-count", sprintf("%s samples scored · %s Positive · %s Negative · %s samples with imputation",
      nrow(csv_state$result), sum(csv_state$result$predicted_class == "Positive"),
      sum(csv_state$result$predicted_class == "Negative"), sum(csv_state$result$n_imputed > 0L)))
  })
  output$csv_download_ui <- renderUI({
    if (!is.null(csv_state$result)) downloadButton("download_predictions", "Download prediction results", class = "btn-primary")
  })
  output$download_predictions <- downloadHandler("METABRIC_predictions.csv", function(file) {
    req(csv_state$result); write.csv(csv_state$result, file, row.names = FALSE)
  }, contentType = "text/csv")
  observeEvent(lapply(model_info$genes, function(g) input[[paste0("gene_", g)]]), {
    manual_state$result <- NULL; manual_state$error <- NULL
  }, ignoreInit = TRUE)
  load_manual <- function(row) {
    manual_state$result <- NULL; manual_state$error <- NULL
    for (g in model_info$genes) updateNumericInput(session, paste0("gene_", g), value = examples[row, g])
  }
  observeEvent(input$manual_positive, load_manual(1L))
  observeEvent(input$manual_negative, load_manual(6L))
  observeEvent(input$manual_predict, {
    manual_state$result <- NULL; manual_state$error <- NULL
    tryCatch({ manual_state$result <- score_frame(manual_frame(input, model_info$genes)) },
             error = function(e) manual_state$error <- conditionMessage(e))
  })
  output$manual_result <- renderUI({
    if (!is.null(manual_state$error)) return(div(class = "error-state", manual_state$error))
    if (is.null(manual_state$result)) return(div(class = "empty-state", "Enter values or load an example, then click Predict this sample."))
    r <- manual_state$result
    div(class = paste("prediction-result", if (r$predicted_class == "Negative") "negative" else ""),
        div(class = "eyebrow", "PREDICTED ER STATUS"),
        div(class = "prediction-class", r$predicted_class),
        div(class = "prediction-meta", div("ER-positive score", tags$strong(sprintf("%.2f%%", 100 * r$probability_positive))),
            div("Imputed measurements", tags$strong(r$n_imputed))),
        p(class = "small-note", "Cutoff: 0.545 · Model: 1.0.0"))
  })
  output$manual_download_ui <- renderUI({
    if (!is.null(manual_state$result)) downloadButton("download_manual", "Download this prediction", class = "btn-light")
  })
  output$download_manual <- downloadHandler("METABRIC_single_prediction.csv", function(file) {
    req(manual_state$result); write.csv(manual_state$result, file, row.names = FALSE)
  }, contentType = "text/csv")
  output$roc_plot <- renderPlotly({
    r <- roc_coordinates(as.integer(test_predictions$er_status == "Positive"), test_predictions$prob_pos)
    p <- plot_ly(r, x = ~fpr, y = ~tpr, type = "scatter", mode = "lines", line = list(color = teal, width = 3),
                  name = "Held-out model", hovertemplate = "False positive rate: %{x:.3f}<br>Sensitivity: %{y:.3f}<extra></extra>")
    p <- add_trace(p, x = c(0, 1), y = c(0, 1), line = list(color = "#b6c5ce", dash = "dash"),
                    name = "Chance", inherit = FALSE, type = "scatter", mode = "lines", hoverinfo = "skip")
    config(plot_style(p, "False positive rate", "Sensitivity"), displaylogo = FALSE)
  })
  output$confusion_plot <- renderPlotly({
    y <- test_predictions$er_status; p <- test_predictions$pred_oof
    labels <- c("Negative", "Positive")
    m <- as.matrix(table(True = factor(y, levels = labels), Predicted = factor(p, levels = labels)))
    ann <- do.call(c, lapply(seq_len(2L), function(i) lapply(seq_len(2L), function(j) {
      list(x = labels[j], y = labels[i], text = as.character(m[i, j]), showarrow = FALSE,
           font = list(size = 25, color = if (m[i, j] > 100) "white" else navy))
    })))
    p <- plot_ly(x = labels, y = labels, z = m, type = "heatmap", showscale = FALSE,
                  colors = c("#edf7f7", teal), hovertemplate = "True: %{y}<br>Predicted: %{x}<br>%{z} patients<extra></extra>")
    config(layout(plot_style(p, "Predicted class", "True class"), annotations = ann), displayModeBar = FALSE)
  })
  output$download_performance <- downloadHandler("METABRIC_model_performance.csv",
    function(file) write.csv(performance, file, row.names = FALSE), contentType = "text/csv")
}
