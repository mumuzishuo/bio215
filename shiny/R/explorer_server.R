# Sourced within each server session. Reactive values are private to that session.
observeEvent(input$go_visual, nav_select("main_nav", "visualise", session = session))
observeEvent(input$edit_filters, nav_select("main_nav", "database", session = session))
choice <- function(value, default) if (is.null(value)) default else value
receptor <- reactive({
  field <- choice(input$receptor, "er_status")
  list(label = toupper(sub("_status$", "", field)),
       n = table(factor(dataset[[field]], levels = c("Positive", "Negative"))))
})
output$overview_er <- renderPlotly({
  r <- receptor()
  p <- plot_ly(labels = names(r$n), values = as.numeric(r$n), type = "pie",
    hole = .75, rotation = -30, sort = FALSE, direction = "clockwise",
    marker = list(colors = c(teal, rose), line = list(color = "white", width = 3)),
    textinfo = "none", hovertemplate = "%{label}<br>%{value} patients (%{percent})<extra></extra>")
  config(layout(p, font = chart_font, paper_bgcolor = "rgba(0,0,0,0)", showlegend = FALSE,
    margin = list(l = 3, r = 3, b = 8, t = 8),
    annotations = list(list(x = .5, y = .5, text = paste0("<b>", r$label, "</b><br><span style='font-size:14px'>status</span>"),
    showarrow = FALSE, font = list(size = 24, color = navy)))), displayModeBar = FALSE)
})
output$receptor_legend <- renderUI({
  n <- receptor()$n
  lapply(names(n), function(s) {
    div(class = "legend-data",
        div(span(class = paste("swatch", if (s == "Positive") "pos" else "neg")), s),
        strong(format_n(n[[s]])), span(sprintf("%.1f%%", 100 * n[[s]] / sum(n))))
  })
})
output$receptor_note <- renderText({
  r <- receptor()
  sprintf("%s status is recorded for all %s patients.", r$label, format_n(sum(r$n)))
})
output$overview_cohorts <- renderPlotly(composition_plot(choice(input$composition, "subtype"), isTRUE(input$as_share)))
output$overview_mut <- renderPlotly(mutation_plot(head(full_mut, 8L), compact = TRUE))
output$overview_mutation_note <- renderText(sprintf("%s has a recorded alteration in %s patients (%.1f%%).",
  full_mut$gene[1], full_mut$annotated[1], 100 * full_mut$frequency[1]))
output$overview_density <- renderPlotly({
  g <- req(input$overview_gene)
  d <- dataset
  d$.chart_group <- d$er_status
  distribution_chart(d, g, "density", paste(toupper(g), "mRNA z-score"))
})
output$overview_expression_note <- renderText({
  g <- req(input$overview_gene)
  m <- tapply(dataset[[g]], dataset$er_status, median)
  sprintf("Median %s z-score is %.2f in ER+ and %.2f in ER− tumours.", toupper(g), m["Positive"], m["Negative"])
})
selected <- reactive({
  d <- cohort()
  validate(need(nrow(d) > 0L, "No patients match. Use Edit filters to broaden the cohort."))
  d
})
chart_data <- reactive({
  req(input$plot_x, input$plot_y, input$plot_group)
  d <- selected()
  d$.chart_group <- as.character(d[[input$plot_group]])
  d
})
distribution_data <- reactive({
  d <- chart_data()
  d <- d[is.finite(d[[input$plot_x]]), , drop = FALSE]
  validate(need(nrow(d) > 0L, "No recorded values in this selection."))
  d
})
output$distribution_plot <- renderPlotly({
  distribution_chart(distribution_data(), input$plot_x, choice(input$dist_kind, "violin"), gene_label(input$plot_x))
})
output$distribution_note <- renderText({
  x <- distribution_data()[[input$plot_x]]
  sprintf("%s values · Median %.2f · Middle 50%% from %.2f to %.2f", format_n(length(x)), median(x), quantile(x, .25), quantile(x, .75))
})
relation_data <- reactive({
  d <- chart_data()
  d[is.finite(d[[input$plot_x]]) & is.finite(d[[input$plot_y]]), , drop = FALSE]
})
output$relation_plot <- renderPlotly({
  d <- relation_data()
  validate(need(nrow(d) >= 2L, "Select at least two patients with paired measurements."))
  pair_chart(d, input$plot_x, input$plot_y, choice(input$pair_kind, "scatter"))
})
output$correlation_note <- renderText({
  d <- relation_data()
  x <- d[[input$plot_x]]
  y <- d[[input$plot_y]]
  if (nrow(d) < 3L || sd(x) == 0 || sd(y) == 0) return("Correlation needs at least three pairs and variation on both axes.")
  sprintf("%s pairs · Spearman ρ = %.3f across all displayed groups", format_n(nrow(d)), cor(x, y, method = "spearman"))
})
matrices <- reactive(panel_matrices(selected(), choice(input$matrix_group, subtype_field)))
output$profile_plot <- renderPlotly(matrix_plot(matrices()$profile))
output$correlation_plot <- renderPlotly({
  matrix <- matrices()$corr
  validate(need(any(is.finite(matrix)), "Select at least three patients with variable expression."))
  matrix_plot(matrix, TRUE)
})
output$download_matrix <- downloadHandler("METABRIC_gene_matrices.csv", function(file) {
  long <- function(m, label) {
    data.frame(metric = label, gene = rep(rownames(m), ncol(m)), group_or_gene = rep(colnames(m), each = nrow(m)),
               value = as.vector(m), n_patients_selected = nrow(selected()), grouping = input$matrix_group)
  }
  write.csv(rbind(long(matrices()$profile, "median_z"), long(matrices()$corr, "spearman_rho")), file, row.names = FALSE)
})
mutations <- reactive(mutation_summary(selected()))
top_genes <- reactive(head(mutations(), as.integer(choice(input$mut_n, 12L))))
output$mutation_rank <- renderPlotly(mutation_plot(top_genes()))
output$mutation_er <- renderPlotly(mutation_plot(top_genes(), TRUE))
output$mutation_insight <- renderText({
  t <- top_genes()[1, ]
  if (t$annotated == 0) return("No nonzero mutation annotations in this selection.")
  sprintf("%s leads this selection with %d of %d patients (%.1f%%).", t$gene, t$annotated, t$patients, 100 * t$frequency)
})
output$mutation_groups <- renderText({
  t <- top_genes()[1, ]
  sprintf("ER+ group, n = %d · ER− group, n = %d. Empty groups are omitted.", t$n_positive, t$n_negative)
})
output$download_mutations <- downloadHandler("METABRIC_mutation_frequencies.csv", function(file) {
  write.csv(mutations(), file, row.names = FALSE)
})
output$importance_plot <- renderPlotly({
  metric <- choice(input$importance_metric, "logloss")
  mean <- importance[[paste0("d_", metric, "_mean")]]
  stdev <- importance[[paste0("d_", metric, "_sd")]]
  ord <- order(mean)
  p <- plot_ly(x = mean[ord], y = toupper(importance$gene[ord]), type = "bar", orientation = "h",
    marker = list(color = ifelse(mean[ord] < 0, rose, teal)), error_x = list(type = "data", array = stdev[ord], color = navy, width = 3, thickness = 1.25),
    text = sprintf("%.5f ± %.5f", mean[ord], stdev[ord]), textposition = "none", hovertemplate = "%{y} · %{text}<extra></extra>")
  chart_finish(p, paste0("importance_", metric), left = 77, top = 10,
    xaxis = axis_style(if (metric == "auroc") "Decrease in AUROC" else "Increase in log loss", nticks = 5),
    yaxis = axis_style(type = "category", showgrid = FALSE, categoryorder = "array",
                       categoryarray = toupper(importance$gene[ord])))
})
score_chart <- function(scores, groups) {
  p <- plot_ly()
  for (s in intersect(c("Positive", "Negative"), unique(groups))) {
    p <- add_trace(p, x = scores[groups == s], type = "histogram", name = s, marker = list(color = colour_for(s)),
      xbins = list(start = 0, end = 1, size = .05), opacity = .85, hovertemplate = "%{x}<br>%{y} samples<extra>%{fullData.name}</extra>")
  }
  threshold <- model_info$threshold
  # Constrain tick spacing for small example batches and avoid fractional patient counts.
  max_bin <- max(tabulate(pmin(20L, floor(scores * 20) + 1L), nbins = 20L))
  ticks <- max(1, diff(pretty(c(0, max_bin), n = 5))[1])
  chart_finish(p, "ER_scores", top = 48, left = 55, legend = TRUE, bargap = .11, barmode = "stack",
    xaxis = axis_style("ER-positive score", range = c(0, 1.001), tickformat = ".0%", dtick = .2),
    yaxis = axis_style("Samples", rangemode = "tozero", dtick = ticks, tickformat = "d"),
    shapes = list(list(type = "line", x0 = threshold, x1 = threshold, yref = "paper", y0 = 0, y1 = .9,
      line = list(dash = "dot", color = navy, width = 1.5))),
    annotations = list(list(x = threshold, y = .98, yref = "paper", showarrow = FALSE,
      text = sprintf("Cutoff %.3f", threshold), bgcolor = "#f0f4f7", borderpad = 4, font = list(size = 13))))
}
output$test_scores <- renderPlotly(score_chart(test_predictions$prob_pos, test_predictions$er_status))
output$batch_scores <- renderPlotly({
  r <- req(csv_state$result)
  score_chart(r$probability_positive, r$predicted_class)
})

