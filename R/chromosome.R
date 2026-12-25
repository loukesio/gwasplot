#' Single-chromosome (regional) plot of GWAS results
#'
#' Zooms into one chromosome (optionally a base-pair window), plotting
#' \eqn{-\log_{10}(P)} against position in megabases. Significance lines and
#' top-marker highlighting work as in [gwas_manhattan()].
#'
#' @inheritParams gwas_manhattan
#' @param chr The chromosome to plot (matched against the `CHR` column, with or
#'   without a `"chr"` prefix).
#' @param xlim Optional numeric length-2 base-pair window `c(start, end)` to
#'   restrict the region shown.
#' @param point_color Colour for the (non-highlighted) points.
#' @param interactive Logical; if `TRUE`, return an interactive `girafe`
#'   widget with hover tooltips (requires \pkg{ggiraph}).
#'
#' @return A [ggplot2::ggplot] object, or a [ggiraph::girafe()] htmlwidget when
#'   `interactive = TRUE`.
#' @seealso [gwas_manhattan()], [highlight_top()]
#' @export
#'
#' @examples
#' data(gwas_example)
#' gwas_chromosome(gwas_example, chr = 1)
#' gwas_chromosome(gwas_example, chr = 1, highlight = highlight_top(top_n = 3))
gwas_chromosome <- function(data,
                            chr,
                            xlim = NULL,
                            threshold = 5e-8,
                            suggestive = NULL,
                            highlight = NULL,
                            label = TRUE,
                            label_by = c("gene", "SNP", "both"),
                            point_color = "#8F8A94",
                            highlight_color = "#B4405F",
                            point_size = NULL,
                            point_alpha = 0.8,
                            interactive = FALSE,
                            title = NULL,
                            subtitle = NULL,
                            significant_color = "#B4405F",
                            lead_window = 5e5) {
  data <- validate_gwas(data)
  label_by <- match.arg(label_by)

  # Resolve the requested chromosome against the CHR factor levels.
  want <- sub("^chr", "", as.character(chr), ignore.case = TRUE)
  lev_clean <- sub("^chr", "", levels(data$CHR), ignore.case = TRUE)
  hit_lev <- levels(data$CHR)[match(want, lev_clean)]
  if (is.na(hit_lev)) {
    stop(sprintf("Chromosome '%s' not found. Available: %s",
                 chr, paste(levels(data$CHR), collapse = ", ")),
         call. = FALSE)
  }

  sub <- data[as.character(data$CHR) == hit_lev, , drop = FALSE]
  if (!is.null(xlim)) {
    sub <- sub[sub$POS >= xlim[1] & sub$POS <= xlim[2], , drop = FALSE]
  }
  if (nrow(sub) == 0) {
    stop("No markers on chromosome ", hit_lev,
         if (!is.null(xlim)) " in the requested window." else ".",
         call. = FALSE)
  }

  sub$neg_log10_p <- -log10(sub$P)
  sub$pos_mb <- sub$POS / 1e6
  if (isTRUE(interactive)) sub$.tooltip <- .tooltip_text(sub)
  point_size <- .auto_size(nrow(sub), point_size)

  spec <- .as_highlight(highlight)
  hits <- .apply_highlight(sub, spec)

  p <- ggplot2::ggplot(
    sub, ggplot2::aes(x = .data$pos_mb, y = .data$neg_log10_p)
  ) +
    .point_geom(
      interactive,
      ggplot2::aes(tooltip = .data$.tooltip, data_id = .data$SNP),
      colour = point_color, size = point_size, alpha = point_alpha
    ) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    .y_scale(threshold) +
    .threshold_lines(threshold, suggestive,
                     significant_color %||% .gwasplot_pal$accent) +
    .signal_layers(sub, hits, "pos_mb", threshold, lead_window,
                   significant_color, highlight_color, point_size,
                   isTRUE(interactive))

  if (nrow(hits) > 0 && isTRUE(label)) {
    hits$.label <- .label_text(hits, label_by)
    p <- p + .repel_labels(hits, "pos_mb", "neg_log10_p",
                           nudge_y = 0.05 * max(sub$neg_log10_p))
  }

  p <- p +
    ggplot2::labs(
      x = paste0("Chromosome ", hit_lev, " position (Mb)"),
      y = expression(-log[10](italic(P))),
      title = title %||% paste("Chromosome", hit_lev),
      subtitle = subtitle
    ) +
    ggplot2::coord_cartesian(clip = "off") +
    theme_gwasplot()

  .as_girafe(p, interactive, width_svg = 8, height_svg = 5)
}
