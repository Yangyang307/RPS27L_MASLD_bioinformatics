#!/usr/bin/env Rscript
# Supplementary Figure 1H-K | GSE289173
# Run from this directory with R 4.5.3, readr, ragg and systemfonts.
#   Rscript --vanilla Fig1G_by_stage.R
# Input: ../02_源数据/paired_expression_by_stage.csv
# Output: reproduced/ (must be a new directory)
# Optional arguments: a paired CSV, source ZIP or TSV directory, then an output directory.
#
# MA-high and MA-low are the upper and lower quartiles within each donor.
# Delta is MA-high minus MA-low on the log1p CPM scale. Quartiles use type 7.
# Two-sided paired Wilcoxon signed-rank tests are adjusted together across
# the four disease stages by the Benjamini-Hochberg procedure.

stages <- c("No-MASLD", "MASL", "eMASH", "aMASH")
states <- c("MA-low", "MA-high")
pair_file <- "paired_expression_by_stage.csv"
stats_file <- "statistics_by_stage.csv"
figure_stem <- "Supplementary_Fig1H-K_RPS27L"
source_tsv <- "Fig1g_GSE289173_donor_internal_MA_high_low_RPS27L_source_data.tsv"
metadata_tsv <- "GSE289173_GEO_sample_metadata_word_package.tsv"

# Data

check_columns <- function(data, expected) {
  missing <- setdiff(expected, names(data))
  if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))
}

check_id <- function(id, label) {
  if (anyNA(id) || any(!nzchar(trimws(id)))) stop("Missing ", label)
  if (anyDuplicated(id)) stop("Duplicate ", label)
}

read_source_table <- function(input, name) {
  if (dir.exists(input)) {
    connection <- file(file.path(input, name), open = "rt")
  } else {
    members <- utils::unzip(input, list = TRUE)$Name
    matches <- members[basename(members) == name & !startsWith(members, "__MACOSX/")]
    if (length(matches) != 1L) stop("Expected one archive member named ", name)
    connection <- unz(input, matches, open = "rt")
  }
  on.exit(close(connection))
  utils::read.delim(text = readLines(connection, warn = FALSE), colClasses = "character",
                    na.strings = c("", "NA"), check.names = FALSE, comment.char = "")
}

as_expression <- function(x) {
  out <- as.numeric(x)
  if (any(!is.na(x) & !is.finite(out)) || any(out < 0, na.rm = TRUE)) {
    stop("Invalid log1p CPM value.")
  }
  out
}

read_pairs <- function(input) {
  # Retain the Fig. 1G donor set when joining GEO metadata.
  expr <- read_source_table(input, source_tsv)
  meta <- read_source_table(input, metadata_tsv)
  check_columns(expr, c("orig.ident", "gsm", "state", "disease_group", "RPS27L_log1p_cpm"))
  check_columns(meta, c("orig.ident", "gsm", "disease_group"))
  check_id(meta$orig.ident, "donor ID in metadata")
  if (anyNA(expr$orig.ident) || any(!nzchar(trimws(expr$orig.ident)))) {
    stop("Unidentified expression record.")
  }
  if (!all(expr$state %in% states)) stop("Unknown MA state.")
  if (anyDuplicated(expr[c("orig.ident", "state")])) stop("Duplicate donor and state.")

  idx <- match(expr$orig.ident, meta$orig.ident)
  if (any(expr$gsm != meta$gsm[idx], na.rm = TRUE) ||
      any(expr$disease_group != meta$disease_group[idx], na.rm = TRUE)) {
    stop("Inconsistent GSM or stage labels for the same donor.")
  }
  donors <- unique(expr$orig.ident)
  meta_idx <- match(donors, meta$orig.ident)
  by_state <- function(label) {
    group <- expr[expr$state == label, ]
    as_expression(group$RPS27L_log1p_cpm[match(donors, group$orig.ident)])
  }
  data.frame(donor_id = donors, stage = meta$disease_group[meta_idx],
             low = by_state("MA-low"), high = by_state("MA-high"),
             gsm = expr$gsm[match(donors, expr$orig.ident)])
}

load_data <- function(input) {
  if (!file.exists(input)) stop("Input file or directory not found: ", input)
  if (!dir.exists(input) && tolower(tools::file_ext(input)) == "csv") {
    x <- utils::read.csv(input, colClasses = "character", na.strings = c("", "NA"))
    check_columns(x, c("donor_id", "stage", "low", "high", "gsm"))
    x$low <- as_expression(x$low)
    x$high <- as_expression(x$high)
  } else {
    x <- read_pairs(input)
  }
  check_id(x$donor_id, "donor ID in the paired table")
  check_id(x$gsm, "GSM accession in the paired table")
  if (any(!is.na(x$stage) & !x$stage %in% stages)) stop("Unrecognized stage.")

  x$delta <- x$high - x$low
  x$included <- complete.cases(x[c("stage", "low", "high")])
  x$missing_reason <- vapply(seq_len(nrow(x)), function(i) {
    absent <- c(is.na(x$stage[i]), is.na(x$low[i]), is.na(x$high[i]))
    paste(c("Missing stage", "Missing MA-low", "Missing MA-high")[absent], collapse = " | ")
  }, character(1))
  fields <- c("donor_id", "stage", "low", "high", "delta", "included", "missing_reason", "gsm")
  x[order(match(x$stage, stages), x$donor_id, method = "radix"), fields]
}

# Statistics

summaries <- function(x, name) {
  q <- stats::quantile(x, c(0.25, 0.5, 0.75), names = FALSE, type = 7)
  labels <- paste0(name, c("_median", "_q1", "_q3", "_iqr"))
  as.data.frame(setNames(as.list(c(q[2], q[1], q[3], q[3] - q[1])), labels))
}

stage_statistics <- function(pairs, stage) {
  x <- pairs[pairs$included & pairs$stage == stage, , drop = FALSE]
  delta <- x$delta
  n <- nrow(x)
  nz <- sum(delta != 0)
  warning_text <- character()
  note <- ""
  statistic <- p <- NA_real_
  method <- "Descriptive only"
  if (n < 3L || nz == 0L) {
    if (n < 3L) note <- "Fewer than three complete pairs."
    if (n > 0 && nz == 0L) note <- trimws(paste(note, "All differences are zero."))
  } else {
    fit <- withCallingHandlers(
      stats::wilcox.test(x$high, x$low, paired = TRUE, alternative = "two.sided",
                         exact = NULL, correct = TRUE),
      warning = function(w) {
        warning_text <<- c(warning_text, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    statistic <- unname(fit$statistic)
    p <- fit$p.value
    method <- if (grepl("exact", fit$method, ignore.case = TRUE)) "Exact" else fit$method
    if (method == "Exact") note <- "Exact signed-rank distribution. No continuity correction applied."
  }
  data.frame(
    stage = stage, n_complete_pairs = n, n_nonzero_delta = nz,
    summaries(x$low, "low"), summaries(x$high, "high"), summaries(delta, "delta"),
    n_positive = sum(delta > 0), n_zero = sum(delta == 0), n_negative = sum(delta < 0),
    tied_abs_ranks = anyDuplicated(abs(delta[delta != 0])) > 0L,
    V = statistic, p_value = p, test = "Paired Wilcoxon signed-rank", alternative = "two.sided",
    p_method = method, exact = "NULL (automatic)",
    correct = TRUE, software = paste("R", getRversion()),
    warnings = paste(unique(warning_text), collapse = " | "), note = note,
    check.names = FALSE
  )
}

write_tables <- function(input, output_dir) {
  pairs <- load_data(input)
  results <- do.call(rbind, lapply(stages, function(stage) stage_statistics(pairs, stage)))
  results$p_bh <- stats::p.adjust(results$p_value, method = "BH", n = 4)
  results$p_bh_display <- sprintf("%.4g", results$p_bh)
  results$significant_bh_0_05 <- results$p_bh < 0.05
  results$bh_family_size <- 4L
  first <- c("stage", "n_complete_pairs", "n_nonzero_delta", "V", "p_value", "p_bh",
             "p_bh_display", "significant_bh_0_05", "bh_family_size")
  results <- results[c(first, setdiff(names(results), first))]
  stopifnot(sum(results$n_complete_pairs) == sum(pairs$included),
            all(results$n_positive + results$n_negative == results$n_nonzero_delta),
            all(results$n_nonzero_delta + results$n_zero == results$n_complete_pairs))
  readr::write_csv(pairs, file.path(output_dir, pair_file), na = "NA")
  readr::write_csv(results, file.path(output_dir, stats_file), na = "NA")
}

read_plot_tables <- function(folder) {
  x <- utils::read.csv(file.path(folder, pair_file), stringsAsFactors = FALSE)
  s <- utils::read.csv(file.path(folder, stats_file), colClasses = c(p_bh_display = "character"))
  x <- x[x$included, , drop = FALSE]
  stopifnot(identical(s$stage, stages), !anyDuplicated(x$donor_id),
            all(table(factor(x$stage, stages)) == s$n_complete_pairs),
            all(abs(x$high - x$low - x$delta) < 1e-12))
  list(pairs = x, stats = s)
}

# Figure
# Coordinates in mm, line widths in points.
fig_w <- 183
fig_h <- 89
panel_ids <- c("h", "i", "j", "k")
left_edge <- 16.50
pitch <- 42.10
plot_w <- 36.45
expr_bot <- 31.0
expr_top <- 81.75
expr_lim <- c(1.60, 6.60)
delta_lim <- c(0, 1.60)
d_bot <- 11.55
d_top <- 23.10
mm <- function(x) grid::unit(x, "mm")
ey <- function(v) expr_bot + (v - expr_lim[1]) / diff(expr_lim) * (expr_top - expr_bot)
lw <- function(pt) pt * 96 / 72
black <- "#000000"
state_fill <- c("#87EBFA", "#FFCDCD")
txt <- function(label, x, y, size, face = "plain", just = "centre", rot = 0) {
  grid::grid.text(label, mm(x), mm(y), just = just, rot = rot,
                  gp = grid::gpar(fontsize = size, col = black, fontface = face, lineheight = 1.04))
}
seg <- function(x1, y1, x2, y2, pt = .96, col = black, alpha = 1, lty = 1) {
  grid::grid.segments(mm(x1), mm(y1), mm(x2), mm(y2),
                      gp = grid::gpar(col = col, lwd = lw(pt), alpha = alpha,
                                      lty = lty, lineend = "butt"))
}

# Symbols use unrounded adjusted P values.
mark <- function(p) {
  if (!is.finite(p)) return("NA")
  if (p < 0.001) return("***")
  if (p < 0.01)  return("**")
  if (p < 0.05)  return("*")
  "ns"
}

# Spread markers only along the axis perpendicular to the measured value.
spread <- function(y, gap, upward = FALSE) {
  x <- numeric(length(y))
  placed <- integer()
  for (i in order(y)) {
    near <- placed[abs(y[placed] - y[i]) < gap]
    if (length(near)) {
      dx <- sqrt(gap^2 - (y[i] - y[near])^2)
      candidates <- c(0, x[near] - dx, x[near] + dx)
      if (upward) candidates <- candidates[candidates >= 0]
      candidates <- candidates[order(abs(candidates))]
      for (offset in candidates) {
        if (all(abs(offset - x[near]) >= dx - 1e-8)) { x[i] <- offset; break }
      }
    }
    placed <- c(placed, i)
  }
  x
}

draw_panel <- function(index, tables) {
  s <- tables$stats[index, ]
  x <- tables$pairs[tables$pairs$stage == s$stage, , drop = FALSE]
  left <- left_edge + (index - 1) * pitch
  right <- left + plot_w
  sx <- left + plot_w * c(0.2727, 0.7273)
  r <- 0.75
  stopifnot(all(c(x$low,x$high) >= 1.72 & c(x$low,x$high) <= 5.75),
            all(x$delta >= delta_lim[1] & x$delta <= delta_lim[2]))
  txt(paste0(panel_ids[index], ". ", s$stage), left, 85.50, 9, face = "bold", just = "left")
  tick <- 2:6
  grid::grid.lines(mm(c(left, left, right)), mm(c(expr_top, expr_bot, expr_bot)),
                   gp = grid::gpar(col = black, lwd = lw(.96), linejoin = "mitre", lineend = "butt"))
  seg(left - 1.35, ey(tick), left, ey(tick))
  txt(tick, left - 2.08, ey(tick), 6, just = "right")
  seg(sx, expr_bot, sx, expr_bot - 1.35)
  txt(states, sx, expr_bot - 3.37, 6)
  bracket <- ey(5.92)
  grid::grid.lines(mm(rep(sx, each = 2)),
                   mm(bracket + c(-1.42, 0, 0, -1.42)),
                   gp = grid::gpar(col = black, lwd = lw(.90), lineend = "butt", linejoin = "mitre"))
  sym <- mark(s$p_bh)
  txt(sym, mean(sx), bracket + ifelse(sym %in% c("ns","NA"), 2.05, 1.58),
      ifelse(sym %in% c("ns","NA"), 8, 9), face = "bold")

  if (!nrow(x)) return(invisible(NULL))
  yl <- ey(x$low)
  yh <- ey(x$high)
  xl <- sx[1] + spread(yl, 1.79)
  xh <- sx[2] + spread(yh, 1.79)
  stopifnot(min(xl) - r > left, max(xh) + r < right, max(xl) + 2*r < min(xh))
  seg(xl, yl, xh, yh, pt = .68, col = "#8C8C8C", alpha = .45)
  grid::grid.circle(mm(c(xl, xh)), mm(c(yl, yh)), r = mm(r),
                    gp = grid::gpar(col = "#202020", lwd = lw(.43), alpha = .82,
                                    fill = rep(state_fill, each = nrow(x))))

  # Positions on the horizontal axis are exact. Offsets only separate dots vertically.
  dx <- function(v) left + (v - delta_lim[1]) / diff(delta_lim) * plot_w
  dticks <- c(0, 0.5, 1, 1.5)
  seg(left, d_bot, right, d_bot)
  seg(dx(dticks), d_bot, dx(dticks), d_bot - 1.2)
  seg(dx(0), d_bot, dx(0), d_top, pt = .60, lty = "43")
  txt(c("0", "0.5", "1.0", "1.5"), dx(dticks), d_bot - 3.27, 6)
  px <- dx(x$delta)
  rd <- .61
  py <- d_bot + 4.6 + spread(px, 1.42, upward = TRUE)
  stopifnot(max(py) + rd < expr_bot - 5.35, min(px) - rd > left, max(px) + rd < right)
  grid::grid.circle(mm(px), mm(py), r = mm(rd),
                    gp = grid::gpar(col = NA, fill = "#858585"))
  bar_y <- d_bot + 2.06
  seg(dx(s$delta_q1), bar_y, dx(s$delta_q3), bar_y, pt = 1.03)
  m <- dx(s$delta_median)
  grid::grid.polygon(mm(m + c(-.90, 0, .90, 0)), mm(bar_y + c(0, .90, 0, -.90)),
                     gp = grid::gpar(fill = black, col = black, lwd = lw(.20)))
}

font_family <- function() {
  available <- unique(systemfonts::system_fonts()$family)
  for (f in c("Arial", "Helvetica", "Liberation Sans")) if (f %in% available) return(f)
  "sans"
}
render <- function(tables, path) {
  family <- font_family()
  w <- fig_w / 25.4
  h <- fig_h / 25.4
  if (endsWith(path, ".png")) {
    ragg::agg_png(path, width = w, height = h, units = "in", res = 300, background = "white")
  } else if (isTRUE(capabilities("aqua"))) {
    grDevices::quartz(type = "pdf", file = path, width = w, height = h, family = family,
                      title = "Supplementary Figure 1H-K. Hepatocyte RPS27L expression", bg = "white")
  } else if (isTRUE(capabilities("cairo"))) {
    grDevices::cairo_pdf(path, width = w, height = h, family = family, bg = "white")
  } else {
    stop("A Quartz or Cairo PDF device is required for embedded fonts.")
  }
  on.exit(grDevices::dev.off())
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(gp = grid::gpar(fontfamily = family)))
  txt("Hepatocyte pseudobulk\nRPS27L (log1p CPM)", 5.45, (expr_bot + expr_top) / 2, 8, rot = 90)
  for (i in seq_along(stages)) draw_panel(i, tables)
  txt("ΔRPS27L (log1p CPM)", left_edge + (3 * pitch + plot_w) / 2, 3.38, 8)
  grid::popViewport()
}

# Main

main <- function(args) {
  if (length(args) > 2L) stop("Usage: Rscript Fig1G_by_stage.R [archive_csv_or_folder] [output_folder]")
  dependencies <- c("readr", "ragg", "systemfonts")
  missing <- dependencies[!vapply(dependencies, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "))
  input <- if (length(args)) args[1] else if (file.exists(file.path("..", "02_源数据", pair_file))) {
    file.path("..", "02_源数据", pair_file)
  } else pair_file
  target <- if (length(args) >= 2L) args[2] else "reproduced"
  if (file.exists(target)) stop("Choose a new output folder to preserve existing files.")
  parent <- dirname(target)
  if (!dir.exists(parent)) stop("Parent folder does not exist: ", parent)
  temp <- tempfile(pattern = ".fig1g-", tmpdir = parent)
  if (!dir.create(temp)) stop("Could not create a temporary output folder.")
  on.exit(unlink(temp, recursive = TRUE), add = TRUE)
  write_tables(input, temp)
  tables <- read_plot_tables(temp)
  for (ext in c(".pdf", ".png")) render(tables, file.path(temp, paste0(figure_stem, ext)))
  if (file.exists(target) || !file.rename(temp, target)) stop("Could not write output folder.")
  print(tables$stats[c("stage", "n_complete_pairs", "delta_median", "p_value", "p_bh")],
        row.names = FALSE)
  message("Outputs saved in ", target)
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
