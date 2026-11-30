#!/usr/bin/env Rscript
# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.

# =============================================================================
# plot_heatmap.R  —  Visualisation script for Efesto output
# =============================================================================
# R renderer used by `efesto plot`; also usable directly in a source checkout.
# Inputs are category-by-genome CSV matrices. Counts measure retained clusters,
# not individual genes. Static output needs optparse and pheatmap. Interactive
# HTML additionally needs plotly, htmlwidgets and Pandoc.

if (!requireNamespace("optparse", quietly = TRUE))
  stop("Install R package 'optparse' to use efesto plot.")
suppressPackageStartupMessages(library(optparse))

# ─────────────────────────────────────────────────────────────────────────────
# Argument parsing
# ─────────────────────────────────────────────────────────────────────────────

option_list <- list(
  make_option("--input",     type = "character", default = NULL,
              help = "CSV file or Efesto output directory"),
  make_option("--type",      type = "character", default = "both",
              help = "Plot type: static | interactive | both  [default: both]"),
  make_option("--format",    type = "character", default = "both",
              help = "Static format: pdf | png | both  [default: both]"),
  make_option("--out",       type = "character", default = NULL,
              help = "Output directory for plots [default: same as input]"),
  make_option("--size",      type = "character", default = "full",
              help = "Page-size preset: full | a4 | half | auto  [default: full]"),
  make_option("--orientation", type = "character", default = "portrait",
              help = "Page orientation for full/a4/half: portrait | landscape  [default: portrait]"),
  make_option("--width",     type = "double",    default = NULL,
              help = "Plot width in inches [default: from --size]"),
  make_option("--height",    type = "double",    default = NULL,
              help = "Plot height in inches [default: from --size]"),
  make_option("--font",      type = "character", default = "Helvetica",
              help = "Font family for plot text [default: Helvetica]"),
  make_option("--min_count", type = "double",    default = 0,
              help = "Min cluster count/coverage per category to include [default: 0]"),
  make_option("--no_cluster_rows", action = "store_true", default = FALSE,
              help = "Disable hierarchical clustering of categories"),
  make_option("--no_cluster_cols", action = "store_true", default = FALSE,
              help = "Disable hierarchical clustering of genomes"),
  make_option("--no_command", action = "store_true", default = FALSE,
              help = "Suppress inset caption showing the Efesto command"),
  make_option("--run_log",   type = "character", default = NULL,
              help = "Path to Efesto-run.log to read the command from [default: auto-detect]")
)

parser <- OptionParser(
  usage       = "Rscript scripts/plot_heatmap.R --input <file_or_dir> [options]",
  option_list = option_list
)
opt <- parse_args(parser)

if (is.null(opt$input)) {
  print_help(parser)
  stop("--input is required.")
}
if (!opt$type %in% c("static", "interactive", "both")) stop("Invalid --type")
if (!opt$format %in% c("pdf", "png", "both")) stop("Invalid --format")
if (!is.finite(opt$min_count) || opt$min_count < 0) stop("Invalid --min_count")
for (dimension in list(opt$width, opt$height))
  if (!is.null(dimension) && (!is.finite(dimension) || dimension <= 0))
    stop("Width and height must be positive and finite")
packages <- c(if (opt$type %in% c("static", "both")) "pheatmap",
              if (opt$type %in% c("interactive", "both")) c("plotly", "htmlwidgets"))
for (package in packages)
  if (!requireNamespace(package, quietly = TRUE)) stop("Install R package '", package, "'.")
if (opt$type %in% c("interactive", "both") && !nzchar(Sys.which("pandoc")))
  stop("Pandoc is required for self-contained interactive HTML. Use --type static or install pandoc.")

# ─────────────────────────────────────────────────────────────────────────────
# Page-size presets (inches)
# ─────────────────────────────────────────────────────────────────────────────

resolve_page_size <- function(size, orientation, width, height) {
  presets <- list(
    full = c(8.5,  11),
    a4   = c(8.27, 11.69),
    half = c(8.5,  5.5)
  )
  if (identical(size, "auto")) {
    # No preset — fall back to content-based sizing in make_static() unless
    # the user gave an explicit --width/--height.
    return(list(width = width, height = height))
  } else {
    if (!size %in% names(presets))
      stop("--size must be one of: full, a4, half, auto")
    dims <- presets[[size]]
    if (identical(orientation, "landscape")) dims <- rev(dims)
    else if (!identical(orientation, "portrait"))
      stop("--orientation must be 'portrait' or 'landscape'")
  }
  list(width = if (!is.null(width)) width else dims[1],
       height = if (!is.null(height)) height else dims[2])
}

page <- resolve_page_size(opt$size, opt$orientation, opt$width, opt$height)

# ─────────────────────────────────────────────────────────────────────────────
# Efesto command caption (inset)
# ─────────────────────────────────────────────────────────────────────────────

find_run_log <- function(csv_path, explicit) {
  if (!is.null(explicit)) {
    if (file.exists(explicit)) return(explicit)
    warning("--run_log not found: ", explicit)
    return(NULL)
  }
  candidate <- file.path(dirname(csv_path), "Efesto-run.log")
  if (file.exists(candidate)) return(candidate)
  NULL
}

read_command_caption <- function(csv_path, explicit, wrap_width = 100) {
  log_path <- find_run_log(csv_path, explicit)
  if (is.null(log_path)) return(NULL)
  lines <- readLines(log_path, warn = FALSE)
  cmd_line <- grep("^Command\\s*:", lines, value = TRUE)
  if (length(cmd_line) == 0) return(NULL)
  cmd <- sub("^Command\\s*:\\s*", "", cmd_line[1])
  paste(strwrap(cmd, width = wrap_width), collapse = "\n")
}

# ─────────────────────────────────────────────────────────────────────────────
# Collect input CSV files
# ─────────────────────────────────────────────────────────────────────────────

collect_csvs <- function(path) {
  if (!file.exists(path)) stop("Input not found: ", path)
  if (dir.exists(path)) {
    files <- list.files(path, pattern = "heatmap.*\\.csv$",
                        full.names = TRUE, ignore.case = TRUE)
    # Also grab the comment-header coverage file
    cov <- list.files(path, pattern = "coverage-heatmap.*\\.csv$",
                      full.names = TRUE, ignore.case = TRUE)
    all_files <- unique(c(files, cov))
    if (length(all_files) == 0)
      stop("No *heatmap*.csv files found in: ", path)
    return(all_files)
  }
  if (!file.exists(path)) stop("File not found: ", path)
  return(path)
}

csv_files <- collect_csvs(opt$input)
cat(sprintf("[INFO] Found %d heatmap file(s)\n", length(csv_files)))

# ─────────────────────────────────────────────────────────────────────────────
# Data loading and preprocessing
# ─────────────────────────────────────────────────────────────────────────────

detect_type <- function(filepath) {
  lines <- readLines(filepath, n = 3, warn = FALSE)
  if (grepl("coverage", basename(filepath), ignore.case = TRUE) ||
      any(grepl("^#.*coverage metric", lines, ignore.case = TRUE))) "coverage" else "count"
}

matrix_unit <- function(filepath, type) {
  lines <- readLines(filepath, n = 3, warn = FALSE)
  if (type == "coverage") {
    if (any(grepl("coverage_per_million_sum", lines))) "Coverage per million (sum)"
    else "Contig mean depth (sum per hit)"
  } else {
    log_path <- find_run_log(filepath, opt$run_log)
    normalized <- FALSE
    if (!is.null(log_path)) {
      command <- grep("^Command\\s*:", readLines(log_path, warn = FALSE), value = TRUE)
      normalized <- any(grepl("(^|[[:space:]])--norm([[:space:]]|$)", command))
    }
    if (normalized) "Clusters per 1,000 proteins" else "Retained clusters"
  }
}

load_heatmap_csv <- function(filepath) {
  # Skip comment lines starting with #
  lines <- readLines(filepath)
  data_lines <- lines[!grepl("^#", lines)]
  con <- textConnection(data_lines)
  on.exit(close(con))
  df <- read.csv(con, check.names = FALSE, row.names = 1)
  df
}

clean_matrix <- function(df, min_count = 0) {
  if (!is.numeric(df) || any(!is.finite(df)) || any(df < 0))
    stop("Matrix values must be finite, nonnegative numbers")
  if (!nrow(df) || !ncol(df)) stop("Matrix has no categories or samples")
  keep <- apply(df, 1, max) > min_count
  df <- df[keep, , drop = FALSE]
  if (nrow(df) == 0) stop("No categories exceed --min_count")
  # Zero-valued samples are retained so absence is visible in comparisons.
  df
}

pretty_category <- function(x) {
  x <- gsub("_", " ", x)
  x <- gsub("-", " / ", x)
  x <- tools::toTitleCase(x)
  x
}

# ─────────────────────────────────────────────────────────────────────────────
# Colour palettes
# ─────────────────────────────────────────────────────────────────────────────

palette_for_type <- function(type) {
  if (type == "coverage") {
    # Blue-purple gradient for coverage
    colorRampPalette(c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"))(100)
  } else {
    # White → warm orange → dark red for cluster counts
    colorRampPalette(c("#FFFFFF", "#FFF3E0", "#FF8F00", "#BF360C"))(100)
  }
}

# ─────────────────────────────────────────────────────────────────────────────
# Static heatmap (pheatmap)
# ─────────────────────────────────────────────────────────────────────────────

make_static <- function(mat, title, type, out_base, caption, unit_label,
                        formats = "both",
                        width = NULL, height = NULL,
                        font = "Helvetica",
                        cluster_rows = TRUE, cluster_cols = TRUE) {

  pal   <- palette_for_type(type)
  nrow_ <- nrow(mat)
  ncol_ <- ncol(mat)

  # Auto-size (used only when --size auto and no explicit --width/--height)
  w <- if (!is.null(width))  width  else max(8,  2 + ncol_ * 0.5)
  h <- if (!is.null(height)) height else max(6,  2 + nrow_ * 0.35)

  # Row labels — pretty-print category names
  rownames(mat) <- pretty_category(rownames(mat))

  # Legend label
  legend_title <- unit_label

  # Value breaks: log1p scaling for counts, linear for coverage
  if (type == "count" && max(mat) > 10) {
    mat_display <- log1p(mat)
    legend_title <- paste0("log1p: ", unit_label)
  } else {
    mat_display <- mat
  }

  # Build the gtable once, without drawing, so we can render it ourselves on a
  # manually-opened device — this is what lets us control font/size/DPI and
  # add the command-caption inset underneath the heatmap.
  built <- pheatmap::pheatmap(
    mat_display,
    color             = pal,
    breaks            = seq(0, max(mat_display), length.out = length(pal) + 1),
    cluster_rows      = cluster_rows && nrow_ > 1,
    cluster_cols      = cluster_cols && ncol_ > 1,
    clustering_method = "ward.D2",
    border_color      = "white",
    cellwidth         = max(12, min(30, 400 / ncol_)),
    cellheight        = max(10, min(20, 300 / nrow_)),
    fontsize_row      = 9,
    fontsize_col      = 8,
    angle_col         = 45,
    main              = paste(title, legend_title, sep = "\n"),
    legend            = TRUE,
    fontfamily        = font,
    filename          = NA,
    silent            = TRUE
  )

  render <- function(open_device) {
    open_device()
    on.exit(grDevices::dev.off(), add = TRUE)
    grid::grid.newpage()
    grid::grid.draw(built$gtable)
    if (!is.null(caption)) {
      grid::grid.text(
        caption,
        x  = grid::unit(0.5, "npc"),
        y  = grid::unit(4, "bigpts"),
        just = "bottom",
        gp = grid::gpar(fontsize = 6.5, fontfamily = font, col = "grey35",
                         lineheight = 1.1)
      )
    }
  }

  if (formats %in% c("pdf", "both")) {
    f <- paste0(out_base, ".pdf")
    render(function() grDevices::pdf(f, width = w, height = h, family = font))
    cat(sprintf("[INFO]   Static PDF  → %s  (%.2fx%.2f in)\n", f, w, h))
  }
  if (formats %in% c("png", "both")) {
    f <- paste0(out_base, ".png")
    render(function() grDevices::png(f, width = w, height = h, units = "in",
                                     res = 300, family = font))
    cat(sprintf("[INFO]   Static PNG  → %s  (%.2fx%.2f in @300dpi)\n", f, w, h))
  }
}

# ─────────────────────────────────────────────────────────────────────────────
# Interactive heatmap (plotly)
# ─────────────────────────────────────────────────────────────────────────────

make_interactive <- function(mat, title, type, out_base, caption, unit_label,
                             font = "Helvetica",
                             cluster_rows = TRUE, cluster_cols = TRUE) {

  # Use the same display-scale distances as the static heatmap.
  clustering_mat <- if (type == "count" && max(mat) > 10) log1p(mat) else mat
  if (cluster_rows && nrow(mat) > 1) {
    hc_row <- hclust(dist(clustering_mat), method = "ward.D2")
    mat    <- mat[hc_row$order, , drop = FALSE]
  }
  if (cluster_cols && ncol(mat) > 1) {
    hc_col <- hclust(dist(t(clustering_mat)), method = "ward.D2")
    mat    <- mat[, hc_col$order,  drop = FALSE]
  }

  # Display values
  if (type == "count" && max(mat) > 10) {
    display_mat <- log1p(mat)
    cbar_title  <- paste0("log1p: ", unit_label)
  } else {
    display_mat <- mat
    cbar_title  <- unit_label
  }

  colorscale <- if (type == "coverage") {
    list(c(0, "#F7FBFF"), c(0.25, "#C6DBEF"), c(0.5, "#6BAED6"),
         c(0.75, "#2171B5"), c(1, "#08306B"))
  } else {
    list(c(0, "#FFFFFF"), c(0.33, "#FFF3E0"), c(0.66, "#FF8F00"),
         c(1, "#BF360C"))
  }

  # Hover text — show original (un-transformed) values
  hover_text <- matrix(
    sprintf("<b>%s</b><br>%s<br>Value: %s",
            rep(pretty_category(rownames(mat)), ncol(mat)),
            rep(colnames(mat), each = nrow(mat)),
            format(as.vector(mat), digits = 3, big.mark = ",")),
    nrow = nrow(mat), ncol = ncol(mat)
  )

  annotations <- NULL
  if (!is.null(caption)) {
    annotations <- list(list(
      text = gsub("\n", "<br>", caption),
      x = 0, y = -0.02, xref = "paper", yref = "paper",
      xanchor = "left", yanchor = "top",
      showarrow = FALSE,
      font = list(size = 9, family = font, color = "grey35")
    ))
  }

  fig <- plotly::plot_ly(
    z           = display_mat,
    zmin        = 0,
    zmax        = max(display_mat),
    x           = colnames(mat),
    y           = pretty_category(rownames(mat)),
    type        = "heatmap",
    colorscale  = colorscale,
    text        = hover_text,
    hoverinfo   = "text",
    colorbar    = list(title = cbar_title)
  )
  fig <- plotly::layout(fig,
      title       = list(text = title, font = list(size = 14, family = font)),
      font        = list(family = font),
      xaxis       = list(title = "", tickangle = -45,
                         tickfont = list(size = 10, family = font)),
      yaxis       = list(title = "", autorange = "reversed",
                         tickfont = list(size = 9, family = font)),
      annotations = annotations,
      margin      = list(l = 200, b = 140, t = 60, r = 60)
    )
  fig <- plotly::config(fig, displayModeBar = TRUE,
                   toImageButtonOptions = list(
                     format = "png", filename = basename(out_base),
                     width = 1200, height = 800
                   ))

  out_file <- paste0(out_base, ".html")
  htmlwidgets::saveWidget(fig, file = out_file, selfcontained = TRUE)
  cat(sprintf("[INFO]   Interactive → %s\n", out_file))
}

# ─────────────────────────────────────────────────────────────────────────────
# Main loop
# ─────────────────────────────────────────────────────────────────────────────

failures <- 0L
outputs <- 0L
for (csv_path in csv_files) {

  cat(sprintf("\n[INFO] Processing: %s\n", basename(csv_path)))

  # Detect data type
  data_type <- detect_type(csv_path)
  cat(sprintf("[INFO]   Detected type: %s\n", data_type))

  # Load and clean
  df  <- tryCatch(load_heatmap_csv(csv_path),
                  error = function(e) { warning("Could not load ", csv_path, ": ", e$message); NULL })
  if (is.null(df)) { failures <- failures + 1L; next }

  mat <- tryCatch(clean_matrix(as.matrix(df), min_count = opt$min_count),
                  error = function(e) { warning(e$message); NULL })
  if (is.null(mat)) { failures <- failures + 1L; next }

  cat(sprintf("[INFO]   Matrix: %d categories × %d genomes\n", nrow(mat), ncol(mat)))

  # Determine output directory and base name
  out_dir <- if (!is.null(opt$out)) opt$out else dirname(csv_path)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  stem     <- tools::file_path_sans_ext(basename(csv_path))
  out_base <- file.path(out_dir, stem)

  # Title
  title <- if (data_type == "coverage") {
    "Efesto: coverage by category"
  } else {
    "Efesto: retained clusters by category"
  }

  unit_label <- matrix_unit(csv_path, data_type)

  # Inset caption: the Efesto command that produced this CSV
  caption <- if (opt$no_command) NULL else read_command_caption(csv_path, opt$run_log)
  if (!opt$no_command && is.null(caption))
    cat("[INFO]   No Efesto-run.log found — skipping command caption\n")

  cluster_rows <- !opt$no_cluster_rows
  cluster_cols <- !opt$no_cluster_cols

  # Generate plots
  if (opt$type %in% c("static", "both")) {
    ok <- tryCatch({
      make_static(mat, title, data_type, out_base, caption, unit_label,
                  formats      = opt$format,
                  width        = page$width,
                  height       = page$height,
                  font         = opt$font,
                  cluster_rows = cluster_rows,
                  cluster_cols = cluster_cols)
      TRUE
    }, error = function(e) { warning("Static plot failed: ", e$message); FALSE })
    if (ok) outputs <- outputs + 1L else failures <- failures + 1L
  }

  if (opt$type %in% c("interactive", "both")) {
    ok <- tryCatch({
      make_interactive(mat, title, data_type, out_base, caption, unit_label,
                       font         = opt$font,
                       cluster_rows = cluster_rows,
                       cluster_cols = cluster_cols)
      TRUE
    }, error = function(e) { warning("Interactive plot failed: ", e$message); FALSE })
    if (ok) outputs <- outputs + 1L else failures <- failures + 1L
  }
}

if (failures > 0L || outputs == 0L) stop("Plotting incomplete: ", failures, " failure(s)")
cat("\n[DONE] Requested heatmaps written.\n")
