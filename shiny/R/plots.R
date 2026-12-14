# All cohort charts use the supplied table. Model panels use archived held-out results.
format_n <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)
group_choices <- c("ER status" = "er_status", "Internal cohort" = "cohort", "Molecular subtype" = subtype_field)
group_palette <- c(Positive = teal, Negative = rose, LumA = "#009989", LumB = "#4f82cb",
                   Basal = "#a66cb8", Her2 = "#e99046", "claudin-low" = "#ce4f80",
                   Normal = "#6e9a48", NC = "#8894a5", "1" = teal, "2" = "#4479b9",
                   "3" = "#9866b7", "4" = "#d88835", "5" = rose)
mut_cols <- dictionary$field[dictionary$block == "Mutation"]
mutation_calls <- do.call(cbind, lapply(dataset[mut_cols], function(x) !is.na(x) & x != "0" & x != ""))
rownames(mutation_calls) <- as.character(dataset$patient_id)
mutation_summary <- function(d) {
  calls <- mutation_calls[as.character(d$patient_id), , drop = FALSE]
  n <- colSums(calls)
  by_status <- function(status) {
    keep <- d$er_status == status
    if (!any(keep)) return(rep(NA_real_, ncol(calls)))
    colMeans(calls[keep, , drop = FALSE])
  }
  result <- data.frame(gene = toupper(sub("_mut$", "", colnames(calls))), annotated = n,
                       patients = nrow(d), frequency = n / nrow(d),
                       ER_positive = by_status("Positive"), ER_negative = by_status("Negative"),
                       n_positive = sum(d$er_status == "Positive"), n_negative = sum(d$er_status == "Negative"),
                       row.names = NULL)
  result[order(-n, result$gene), , drop = FALSE]
}
full_mut <- mutation_summary(dataset)
importance <- read.csv(file.path(app_dir, "data", "gene_importance.csv"))
stopifnot(setequal(importance$gene, model_info$genes))
chart_font <- list(family = "Segoe UI, Arial, sans-serif", size = 14, color = "#344f69")
chart_finish <- function(p, name, left = 50, bottom = 50, top = 20, right = 23, legend = FALSE, ...) {
  p <- plotly::layout(p, font = chart_font, paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
    margin = list(l = left, r = right, t = top, b = bottom), showlegend = legend,
    legend = list(orientation = "h", y = 1.04, yanchor = "bottom", x = 0, font = list(size = 13)),
    hoverlabel = list(bgcolor = "#10283e", font = list(color = "#ffffff", size = 14)), ...)
  config(p, displaylogo = FALSE, responsive = TRUE, scrollZoom = FALSE,
         modeBarButtonsToRemove = list("select2d", "lasso2d", "hoverCompareCartesian", "hoverClosestCartesian", "sendDataToCloud"),
         toImageButtonOptions = list(filename = paste0("METABRIC_", name), format = "png", scale = 2))
}
axis_style <- function(title = "", ...) {
  c(list(title = list(text = title, font = list(size = 14)), gridcolor = "#e8eef2",
         zeroline = FALSE, automargin = TRUE, tickfont = list(size = 13)), list(...))
}
plot_style <- function(p, x = NULL, y = NULL) {
  layout(p, font = chart_font, paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
         margin = list(l = 66, r = 25, t = 50, b = 58),
         xaxis = axis_style(x), yaxis = axis_style(y),
         legend = list(orientation = "h", y = 1.03, yanchor = "bottom", x = 0))
}
colour_for <- function(group) {
  if (group %in% names(group_palette)) unname(group_palette[group]) else "#718497"
}
group_label <- function(group) if (group %in% as.character(1:5)) paste("Cohort", group) else group

composition_counts <- function(mode) {
  g <- switch(mode,
    cohort = factor(dataset$cohort, 1:5, paste("Cohort", 1:5)),
    age = cut(dataset$age_at_diagnosis, c(-Inf, 40, 50, 60, 70, 80, Inf), right = FALSE,
              labels = c("<40", "40–49", "50–59", "60–69", "70–79", "80+")),
    subtype = factor(dataset[[subtype_field]], levels = names(sort(table(dataset[[subtype_field]]), decreasing = TRUE))))
  table(g, factor(dataset$er_status, c("Positive", "Negative")))
}
composition_plot <- function(mode, share) {
  counts <- composition_counts(mode)
  amounts <- if (share) 100 * prop.table(counts, 1L) else counts
  p <- plot_ly()
  for (k in colnames(counts)) {
    notes <- sprintf("%s · ER %s<br>%s of %s patients (%.1f%%)", rownames(counts), tolower(k),
                     counts[, k], rowSums(counts), 100 * prop.table(counts, 1)[, k])
    p <- add_bars(p, x = as.numeric(amounts[, k]), y = rownames(counts), orientation = "h",
                  marker = list(color = colour_for(k)), name = k, text = notes, textposition = "none",
                  hovertemplate = "%{text}<extra></extra>")
  }
  chart_finish(p, paste0("ER_by_", mode), left = 80, top = 10, bottom = 30,
    barmode = "stack", bargap = .40,
    xaxis = axis_style(ticksuffix = if (share) "%" else "", rangemode = "tozero", nticks = 5),
    yaxis = axis_style(type = "category", categoryorder = "array", categoryarray = rev(rownames(counts)), showgrid = FALSE))
}

distribution_chart <- function(d, field, kind, label) {
  p <- plot_ly()
  groups <- sort(unique(d$.chart_group))
  span <- range(d[[field]])
  step <- if (diff(span) == 0) 1 else diff(span) / 28
  for (g in groups) {
    vals <- d[[field]][d$.chart_group == g]
    col <- colour_for(g)
    name <- group_label(g)
    if (kind == "density" && length(unique(vals)) > 1L) {
      den <- density(vals, n = 256)
      p <- add_trace(p, type = "scatter", mode = "lines", x = den$x, y = den$y, name = name,
                     line = list(color = col, width = 2.5), fill = "tozeroy",
                     fillcolor = grDevices::adjustcolor(col, .15),
                     hovertemplate = paste0(name, "<br>z = %{x:.2f}<br>Density %{y:.3f}<extra></extra>"))
    } else if (kind == "histogram") {
      p <- add_trace(p, type = "histogram", x = vals, marker = list(color = col), name = name,
        opacity = .74, xbins = list(start = span[1] - step / 2, end = span[2] + step, size = step),
        hovertemplate = paste0(name, "<br>%{x}<br>%{y} patients<extra></extra>"))
    } else {
      type <- if (kind == "violin" && length(unique(vals)) > 1L) "violin" else "box"
      props <- if (type == "violin") list(box = list(visible = TRUE), points = FALSE, spanmode = "hard") else list(boxpoints = "outliers")
      p <- do.call(add_trace, c(list(p = p, type = type, y = vals, x = rep(name, length(vals)),
             name = name, line = list(color = col), marker = list(color = col, size = 4),
             fillcolor = grDevices::adjustcolor(col, .35)), props))
    }
  }
  horizontal <- kind %in% c("density", "histogram")
  chart_finish(p, paste(field, kind, sep = "_"), top = if (horizontal) 45 else 15, left = 52,
               legend = horizontal, barmode = "overlay", bargap = .06,
               xaxis = axis_style(if (horizontal) label else "", showgrid = horizontal),
               yaxis = axis_style(switch(kind, density = "Density", histogram = "Patients", label)))
}
pair_chart <- function(d, x, y, kind) {
  if (kind == "density") {
    p <- plot_ly(x = d[[x]], y = d[[y]], type = "histogram2d", nbinsx = 32, nbinsy = 32,
      colorscale = list(list(0, "#f5fafb"), list(.14, "#85dcc6"), list(.50, "#068b89"), list(1, "#102e58")),
      colorbar = list(title = "n", thickness = 10, len = .83),
      hovertemplate = "X %{x}<br>Y %{y}<br>%{z} patients<extra></extra>")
  } else {
    p <- plot_ly()
    for (g in sort(unique(d$.chart_group))) {
      sub <- d[d$.chart_group == g, , drop = FALSE]
      p <- add_markers(p, x = sub[[x]], y = sub[[y]], name = group_label(g),
        marker = list(size = 6.5, opacity = .60, color = colour_for(g)),
        text = paste("Patient", sub$patient_id), hovertemplate = "%{text}<br>X %{x:.3f} · Y %{y:.3f}<extra>%{fullData.name}</extra>")
    }
  }
  chart_finish(p, paste(x, y, kind, sep = "_"), legend = kind == "scatter", top = 47,
    xaxis = axis_style(gene_label(x)), yaxis = axis_style(gene_label(y)))
}

panel_matrices <- function(d, by) {
  genes <- model_info$genes
  x <- as.matrix(d[genes])
  colnames(x) <- toupper(genes)
  groups <- split(seq_len(nrow(d)), as.character(d[[by]]), drop = TRUE)
  profile <- vapply(groups, function(i) apply(x[i, , drop = FALSE], 2, median), numeric(ncol(x)))
  rownames(profile) <- colnames(x)
  n <- lengths(groups)
  colnames(profile) <- sprintf("%s (n=%d)", names(n), n)
  corr <- matrix(NA_real_, ncol(x), ncol(x), dimnames = list(colnames(x), colnames(x)))
  variable <- vapply(seq_len(ncol(x)), function(j) length(unique(x[,j])) > 1, logical(1))
  if (nrow(x) >= 3 && any(variable)) corr[variable, variable] <- cor(x[, variable, drop = FALSE], method = "spearman")
  list(profile = profile, corr = corr)
}
matrix_plot <- function(mat, correlation = FALSE) {
  lim <- if (correlation) 1 else max(.1, max(abs(mat), na.rm = TRUE))
  desc <- if (correlation) "Spearman ρ" else "Median z"
  p <- plot_ly(x = colnames(mat), y = rownames(mat), z = unname(mat), type = "heatmap",
    zmin = -lim, zmax = lim, xgap = 1, ygap = 1, hoverongaps = FALSE,
    colorscale = list(list(0, "#9f3465"), list(.25, "#ed98ac"), list(.5, "#f6f7f9"),
                      list(.75, "#54c5b5"), list(1, "#006864")),
    colorbar = list(thickness = 10, len = .82, nticks = 5, tickformat = ".1f"),
    hovertemplate = paste0("%{y} · %{x}<br>", desc, " %{z:.3f}<extra></extra>"))
  chart_finish(p, if (correlation) "spearman" else "median_expression", left = 73, right = 25,
    bottom = if (correlation) 86 else 125, top = 8,
    xaxis = axis_style(type = "category", tickangle = if (correlation) -90 else -65,
                       tickmode = "array", tickvals = colnames(mat), ticktext = colnames(mat), showgrid = FALSE),
    yaxis = axis_style(type = "category", autorange = "reversed", showgrid = FALSE))
}
mutation_plot <- function(tab, compare = FALSE, compact = FALSE) {
  tab <- tab[rev(seq_len(nrow(tab))), ]
  p <- plot_ly()
  if (compare) {
    if (all(is.finite(tab$ER_positive + tab$ER_negative))) {
      p <- add_segments(p, x = 100 * tab$ER_positive, xend = 100 * tab$ER_negative,
                        y = tab$gene, yend = tab$gene, line = list(color = "#bfd2dc", width = 3),
                        hoverinfo = "skip", showlegend = FALSE)
    }
    for (s in c("Positive", "Negative")) {
      f <- tab[[paste0("ER_", tolower(s))]]
      if (all(is.na(f))) next
      den <- tab[[paste0("n_", tolower(s))]]
      p <- add_markers(p, x = 100 * f, y = tab$gene, name = paste("ER", tolower(s)),
        marker = list(size = 11, color = colour_for(s), line = list(width = 1, color = "white")),
        text = sprintf("%d / %d", round(f * den), den),
        hovertemplate = "%{y} · %{text} (%{x:.1f}%)<extra>%{fullData.name}</extra>")
    }
  } else {
    p <- add_segments(p, x = rep(0, nrow(tab)), xend = 100 * tab$frequency, y = tab$gene, yend = tab$gene,
                      line = list(color = "#81d9cc", width = 4), hoverinfo = "skip")
    p <- add_markers(p, x = 100 * tab$frequency, y = tab$gene, text = paste(tab$annotated, "/", tab$patients),
      marker = list(color = teal, size = 11), hovertemplate = "%{y} · %{text} (%{x:.1f}%)<extra></extra>")
  }
  chart_finish(p, if (compare) "mutations_ER" else "mutations", left = 72, bottom = 37, top = if (compact) 12 else 45,
    legend = compare, xaxis = axis_style(ticksuffix = "%", rangemode = "tozero", nticks = 6),
    yaxis = axis_style(showgrid = FALSE, type = "category", categoryorder = "array", categoryarray = tab$gene))
}

