#' Zoom into several loci at once
#'
#' Draws the whole genome and, below it, one panel per chosen locus. A shaded
#' wedge opens from each peak onto its panel. Panels follow genome order, so the
#' wedges never cross, and they share one y axis, so peak heights can be compared.
#'
#' @inheritParams gwas_manhattan
#' @param highlight The loci to zoom into; see [highlight_top()]. A single number
#'   means that many of the strongest loci. Up to about four stay readable.
#' @param flank Base pairs shown on each side of the lead SNP.
#' @param interactive Logical; if `TRUE`, hover the SNPs in the zoomed panels for
#'   details (requires \pkg{ggiraph}).
#'
#' @return A patchwork of ggplots (requires \pkg{patchwork}), or a
#'   [ggiraph::girafe()] htmlwidget when `interactive = TRUE`.
#' @seealso [gwas_locus()] for one locus with its genes and LD.
#' @export
#'
#' @examples
#' if (requireNamespace("patchwork", quietly = TRUE)) {
#'   gwas_zoom(gwas_bmi, highlight_top(genes = c("TMEM18", "FTO", "MC4R")))
#' }
gwas_zoom <- function(data, highlight = 3, flank = 4e5, threshold = 5e-8,
                      label_by = c("gene", "SNP"), title = NULL, subtitle = NULL,
                      interactive = FALSE, ymax = NULL) {
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("gwas_zoom() needs the 'patchwork' package.", call. = FALSE)
  }
  label_by <- match.arg(label_by)
  if (!is.numeric(flank) || length(flank) != 1 || is.na(flank) || flank <= 0) {
    stop("`flank` must be one positive number of base pairs.", call. = FALSE)
  }
  data <- validate_gwas(data)
  prep <- .cap_y(.prepare_manhattan(data), ymax)
  hits <- .apply_highlight(prep, .as_highlight(highlight))
  if (nrow(hits) == 0) stop("`highlight` matches no markers.", call. = FALSE)
  hits <- hits[order(hits$cum_pos), , drop = FALSE]
  n <- nrow(hits)

  # Every locus gets a slot of equal width on the genome's own x axis. Sharing
  # that axis is what makes the wedges meet the panels exactly.
  full <- range(prep$cum_pos)
  gap <- if (n > 1) 0.035 * diff(full) else 0
  width <- (diff(full) - gap * (n - 1)) / n
  slot <- data.frame(
    from = full[1] + (seq_len(n) - 1) * (width + gap),
    start = pmax(hits$POS - flank, 0), end = hits$POS + flank,
    name = .label_text(hits, label_by),
    chr = paste("Chr", .bare_chr(hits$CHR))
  )
  slot$to <- slot$from + width
  place <- function(pos, i) {
    slot$from[i] + (pos - slot$start[i]) / (slot$end[i] - slot$start[i]) * width
  }

  snps <- do.call(rbind, lapply(seq_len(n), function(i) {
    d <- prep[prep$CHR == hits$CHR[i] & prep$POS >= slot$start[i] &
                prep$POS <= slot$end[i], , drop = FALSE]
    d$x <- place(d$POS, i)
    d$slot <- i
    d
  }))
  leads <- snps[snps$SNP == hits$SNP[snps$slot], , drop = FALSE]
  ticks <- do.call(rbind, lapply(seq_len(n), function(i) {
    at <- pretty(c(slot$start[i], slot$end[i]) / 1e6, 4)
    x <- place(at * 1e6, i)
    # Leave room at the edges, where neighbouring panels would touch.
    ok <- x > slot$from[i] + 0.06 * width & x < slot$to[i] - 0.06 * width
    data.frame(x = x, label = format(at, trim = TRUE))[ok, , drop = FALSE]
  }))

  offset <- hits$cum_pos - hits$POS
  peak <- data.frame(from = offset + slot$start, to = offset + slot$end)
  narrow <- pmax(0.006 * diff(full) - (peak$to - peak$from), 0) / 2
  peak$from <- peak$from - narrow
  peak$to <- peak$to + narrow

  top <- .shaded_manhattan(data, peak$from, peak$to, threshold, ymax)
  wedge <- .wedge_panel(peak, full, 0.005, slot)
  zoom <- .zoom_panel(snps, leads, slot, ticks, full, threshold, interactive)
  out <- patchwork::wrap_plots(list(top, wedge, zoom), ncol = 1,
                               heights = c(1.5, 0.45, 1.8)) +
    patchwork::plot_annotation(title = title, subtitle = subtitle,
                               theme = theme_gwasplot())
  .as_girafe(out, interactive, width_svg = 7.5, height_svg = 7)
}

.zoom_panel <- function(snps, leads, slot, ticks, full, threshold, interactive) {
  peak <- max(snps$neg_log10_p, -log10(threshold))
  slot$head <- 1.2 * peak
  x <- "x"
  if (interactive) snps$.tooltip <- .tooltip_text(snps)
  size <- .auto_size(nrow(snps))
  accent <- .gwasplot_pal$accent
  family <- getOption("gwasplot.family", "")
  inset <- 0.02 * (slot$to[1] - slot$from[1])
  segment <- function(y, ...) {
    ggplot2::geom_segment(ggplot2::aes(.data$from, y, xend = .data$to, yend = y),
                          slot, ...)
  }
  ggplot2::ggplot() +
    ggplot2::geom_rect(
      ggplot2::aes(xmin = .data$from, xmax = .data$to, ymin = 0, ymax = Inf),
      slot, fill = "#F7F6F7") +
    segment(0, colour = .gwasplot_pal$line, linewidth = 0.5) +
    segment(-log10(threshold), colour = accent, linewidth = 0.4,
            linetype = "dashed") +
    .point_geom(
      interactive,
      ggplot2::aes(.data$x, .data$neg_log10_p, tooltip = .data$.tooltip,
                   data_id = .data$SNP),
      data = snps, colour = .gwasplot_pal$band[1], size = size, alpha = 0.8,
      shape = .dot_shape(snps)) +
    .signal_layers(snps, leads, x, threshold, NULL, accent, accent, size,
                   interactive) +
    ggplot2::geom_text(
      ggplot2::aes(.data$from + inset, .data$head, label = .data$name), slot,
      hjust = 0, fontface = "bold", size = 4.2, family = family,
      colour = .gwasplot_pal$ink) +
    ggplot2::geom_text(
      ggplot2::aes(.data$to - inset, .data$head, label = .data$chr), slot,
      hjust = 1, size = 3.5, family = family, colour = .gwasplot_pal$muted) +
    ggplot2::scale_x_continuous(
      limits = full, breaks = ticks$x, labels = ticks$label,
      expand = ggplot2::expansion(0.005)) +
    .y_scale(threshold) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = "Position on the chromosome (Mb)",
                  y = expression(-log[10](italic(P)))) +
    theme_gwasplot() +
    ggplot2::theme(axis.line.x = ggplot2::element_blank(),
                   plot.margin = ggplot2::margin(0, 14, 6, 12))
}
