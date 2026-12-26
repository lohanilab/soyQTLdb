#!/usr/bin/env Rscript
# Rebuild the companion Plotly report from the same CSV files served by the site.
# Usage: Rscript scripts/plot_statistics.R [output.html]
suppressPackageStartupMessages({
  library(plotly)
  library(htmltools)
})

args <- commandArgs(trailingOnly = TRUE)
output <- if (length(args)) args[[1]] else "dist/statistics-r.html"
data_dir <- "public/data"
read_data <- function(name) {
  read.csv(file.path(data_dir, name), stringsAsFactors = FALSE,
           check.names = FALSE, na.strings = character(), fileEncoding = "UTF-8")
}
qtl <- read_data("qtl.csv")
mqtl <- read_data("metaqtl.csv")


palette <- c("#2f7d59", "#cb743e", "#477eaa", "#b2943e",
             "#8666a5", "#cf6e81", "#4b9b91", "#ae6648")
clean <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x) | x == ""] <- "Unknown"
  x
}
counts <- function(x, limit = Inf) {
  tab <- sort(table(clean(x)), decreasing = TRUE)
  data.frame(name = names(tab)[seq_len(min(length(tab), limit))],
             value = as.integer(tab[seq_len(min(length(tab), limit))]))
}
chrom_order <- function(x) {
  match(x, sprintf("Gm%02d", 1:20), nomatch = 21L)
}
chrom_counts <- function(x) {
  out <- counts(x)
  out[order(chrom_order(out$name)), , drop = FALSE]
}
bar_plot <- function(data, color = palette[[1]], horizontal = FALSE, height = 370) {
  if (!nrow(data)) return(plot_ly() %>% layout(height = height))
  if (horizontal) {
    data <- data[nrow(data):1, , drop = FALSE]
    p <- plot_ly(x = data$value, y = factor(data$name, levels = data$name), height = height,
                 type = "bar", orientation = "h", marker = list(color = color),
                 hovertemplate = "%{y}: %{x:,}<extra></extra>")
    p <- layout(p, xaxis = list(title = "Records", tickformat = ",d",
                                gridcolor = "#e5ece4"),
                yaxis = list(title = "", automargin = TRUE))
  } else {
    p <- plot_ly(x = factor(data$name, levels = data$name), y = data$value, height = height,
                 type = "bar", marker = list(color = color),
                 hovertemplate = "%{x}: %{y:,}<extra></extra>")
    p <- layout(p, xaxis = list(title = "", tickangle = -45),
                yaxis = list(title = "Records", tickformat = ",d",
                             gridcolor = "#e5ece4"))
  }
  layout(p, showlegend = FALSE,
         paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
         font = list(family = "Arial, sans-serif", color = "#35483b"),
         margin = list(l = if (horizontal) 210 else 60, r = 25, t = 15,
                       b = if (horizontal) 45 else 105))
}

# Delegate position classification to the site's map parser. This is still an
# R-generated Plotly chart; its inputs use exactly the rules applied on Map.
position_line <- system2("node", c("scripts/statistics_position_counts.mjs",
                                    file.path(data_dir, "qtl.csv")), stdout = TRUE)
if (!is.null(attr(position_line, "status")) || length(position_line) != 1) {
  stop("Could not calculate map-position counts with the site parser")
}
position_counts <- scan(text = position_line, sep = ",", quiet = TRUE)
if (length(position_counts) != 3 || sum(position_counts) != nrow(qtl)) {
  stop("Map-position counts do not sum to the QTL total")
}

# The publication year the data pipeline wrote for each record (from its
# resolved publication). Never scraped from the reference link: DOIs and
# publisher URLs contain four-digit runs that are not years.
year <- function(data) {
  y <- as.character(data$year)
  y[is.na(y) | y == ""] <- "Unknown"
  y
}

panels <- list(
  list("QTL and GWAS position availability", bar_plot(
    data.frame(name = c("Physical (bp)", "Genetic (cM)", "No resolvable position"),
               value = position_counts),
    color = c("#a8b5ac", "#d49a46", "#2f7d59"), horizontal = TRUE, height = 250)),
  list("Mapping records by type", bar_plot(counts(qtl$record_type), palette[[1]], TRUE, 230)),
  list("QTL and GWAS by trait category", bar_plot(counts(qtl$trait), palette[[2]], TRUE, 560)),
  list("QTL and GWAS by chromosome", bar_plot(chrom_counts(qtl$chromosome), palette[[3]])),
  list("Meta-QTL by trait category", bar_plot(counts(mqtl$trait), palette[[4]], TRUE, 530)),
  list("Meta-QTL by chromosome", bar_plot(chrom_counts(mqtl$chromosome), palette[[5]])),
  list("QTL and GWAS by publication year", bar_plot({
    d <- counts(year(qtl)); d <- d[d$name != "Unknown", , drop = FALSE]
    d[order(d$name), , drop = FALSE]
  }, palette[[4]])),
  list("Most frequent reported phenotypes", bar_plot(counts(qtl$parameter, 12), palette[[8]], TRUE, 460))
)

style <- "body{font-family:Inter,Arial,sans-serif;background:#f6f8f3;color:#273a30;max-width:1350px;margin:auto;padding:24px}h1{margin-bottom:8px}.intro{color:#54695c;line-height:1.5}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(500px,1fr));gap:20px}.panel{background:white;border:1px solid #dce5d8;border-radius:14px;padding:18px;box-shadow:0 3px 12px #2638280a}.panel h2{font-size:18px;margin:0 0 12px}@media(max-width:600px){body{padding:12px}.grid{display:block}.panel{margin-bottom:18px}}"
page <- tagList(
  tags$html(tags$head(tags$meta(charset = "utf-8"), tags$meta(name = "viewport", content = "width=device-width, initial-scale=1"), tags$title("SoybeanQTLdb R / Plotly statistics"),
                  tags$style(HTML(style))),
    tags$body(tags$h1("SoybeanQTLdb statistics"),
      tags$p(class = "intro", sprintf("Soybean (Glycine max), Williams 82 assembly 4 (Wm82.a4). The release contains %s QTL and GWAS records and %s published meta-QTL. Unknown indicates a missing chromosome assignment.",
        format(nrow(qtl), big.mark = ","), format(nrow(mqtl), big.mark = ","))),
      tags$div(class = "grid", lapply(panels, function(panel)
        tags$section(class = "panel", tags$h2(panel[[1]]), panel[[2]]))))))

dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
save_html(browsable(page), output, libdir = paste0(tools::file_path_sans_ext(basename(output)), "-libs"))
cat("Wrote", output, "with", length(panels), "Plotly figures\n")
