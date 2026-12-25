#' Manhattan plot of GWAS results
#'
#' Draws a classic linear Manhattan plot: \eqn{-\log_{10}(P)} against genome
#' position, with chromosomes laid end-to-end in two alternating greys. Every
#' marker above the genome-wide line is drawn in one accent colour, and the
#' lead marker of each locus is drawn larger with a white ring. Use `highlight`
#' to name the loci that matter.
#'
#' @param data A GWAS data frame. It is passed through [validate_gwas()], so
#'   raw column names (e.g. `BP`, `pvalue`) are accepted.
#' @param threshold Genome-wide significance p-value drawn as a dashed line
#'   (default `5e-8`) and written on the right-hand axis. Markers below this
#'   p-value get `significant_color`. Use `NULL` to omit both.
#' @param suggestive Optional suggestive p-value, for example `1e-5`, drawn as
#'   a dotted grey line. `NULL` (default) draws none.
#' @param highlight A [highlight_top()] specification, a single number
#'   (shorthand for `top_n`), or `NULL` for no highlighting. Highlighted
#'   markers are drawn in `highlight_color`.
#' @param label Logical; label the highlighted markers (default `TRUE` when
#'   `highlight` is given). Requires the highlighted set to be non-empty.
#' @param label_by Column used for labels, `"gene"` (default, falls back to
#'   `"SNP"` for markers without a gene name), `"SNP"`, or `"both"` (gene name
#'   above the SNP id).
#' @param colors Length-2 vector of alternating chromosome-band colours.
#' @param highlight_color Colour for highlighted markers. Labels are always
#'   dark, so they stay readable.
#' @param point_size,point_alpha Size and alpha of the background points. The
#'   default size (`NULL`) shrinks as the number of markers grows.
#' @param ylim Optional numeric length-2 y-axis limit on the
#'   \eqn{-\log_{10}(P)} scale.
#' @param ymax Zoom in by cutting the y axis at this \eqn{-\log_{10}(P)}. Markers
#'   beyond it are drawn as triangles at the top, and their labels give the real
#'   value. Useful when one huge locus flattens all the others.
#' @param interactive Logical; if `TRUE`, points carry hover tooltips (SNP,
#'   gene, chromosome, position, p-value) and the plot is returned as an
#'   interactive `girafe` widget. Requires the \pkg{ggiraph} package.
#' @param big_data Logical; enable the large-GWAS pipeline (millions of SNPs).
#'   The dense background is drawn as a rasterised bitmap layer --- all points
#'   kept, via \pkg{scattermore} --- instead of one grob per point. When
#'   combined with `interactive = TRUE`, only the significant and highlighted
#'   markers become interactive (the points worth hovering), so the widget
#'   stays light. Leaving `big_data = FALSE` uses the ordinary vector point
#'   layer and changes nothing.
#' @param raster Logical or `NULL`; draw the points as a rasterised bitmap
#'   layer (keeps all points, bounded render cost). `NULL` lets `big_data`
#'   decide. Requires \pkg{scattermore}.
#' @param max_points Optional integer; if set, the data is thinned to about
#'   this many points with [thin_gwas()] before plotting (all hits kept).
#' @param title,subtitle Optional plot title and subtitle.
#' @param significant_color Colour for every marker that passes `threshold`.
#'   `NULL` leaves them in the background colour and marks no lead markers.
#' @param lead_window Distance in base pairs that separates two loci (default
#'   `5e5`). Within it only the strongest marker is a lead marker. This is a
#'   distance rule, not linkage-disequilibrium clumping. `NULL` marks no leads.
#' @param known Optional list of variants already reported, as a data frame with
#'   chromosome and position or a vector of SNP ids; see [gwas_known()]. Loci
#'   near one of them are drawn in `known_color`, all others in
#'   `significant_color`, with a key that counts both. Labels are then boxed:
#'   filled for novel loci, outlined for known ones. Use
#'   `highlight_top(top_n = 3, by = "status")` to label the strongest of each.
#' @param known_color Colour for known loci.
#'
#' @return A [ggplot2::ggplot] object, or a [ggiraph::girafe()] htmlwidget when
#'   `interactive = TRUE`.
#' @seealso [highlight_top()], [gwas_chromosome()], [gwas_table()],
#'   [theme_gwasplot()]
#' @export
#'
#' @examples
#' data(gwas_example)
#' gwas_manhattan(gwas_example)
#' gwas_manhattan(gwas_example, highlight = highlight_top(top_n = 5),
#'                label_by = "both")
gwas_manhattan <- function(data,
                           threshold = 5e-8,
                           suggestive = NULL,
                           highlight = NULL,
                           label = TRUE,
                           label_by = c("gene", "SNP", "both"),
                           colors = c("#8F8A94", "#C9C5CB"),
                           highlight_color = "#B4405F",
                           point_size = NULL,
                           point_alpha = 1,
                           ylim = NULL,
                           interactive = FALSE,
                           big_data = FALSE,
                           raster = NULL,
                           max_points = NULL,
                           title = NULL,
                           subtitle = NULL,
                           significant_color = "#B4405F",
                           lead_window = 5e5,
                           known = NULL,
                           known_color = "#013D5A",
                           ymax = NULL) {
  data <- validate_gwas(data)
  label_by <- match.arg(label_by)

  plan <- .resolve_bigdata(big_data, raster, max_points, interactive)
  if (!is.null(plan$max_points)) {
    data <- .thin_validated(data, max_points = plan$max_points)
  }

  prepped <- .prepare_manhattan(data, fast = plan$fast)
  prepped <- .cap_y(prepped, ymax)
  if (plan$base_interactive) prepped$.tooltip <- .tooltip_text(prepped)
  point_size <- .auto_size(nrow(prepped), point_size)
  centers <- attr(prepped, "chr_centers")

  # Known and novel loci; markers of both get a `status` that highlight can use.
  if (!is.null(known)) {
    status_col <- c(known = known_color,
                    novel = significant_color %||% .gwasplot_pal$accent)
    window <- lead_window %||% 5e5
    leads <- .known_leads(prepped, known, window, threshold)
    prepped$status <- .marker_status(prepped, leads, window, threshold)
  }

  spec <- .as_highlight(highlight)
  hits <- .apply_highlight(prepped, spec)

  p <- ggplot2::ggplot(
    prepped,
    ggplot2::aes(x = .data$cum_pos, y = .data$neg_log10_p)
  ) +
    .point_geom(
      plan$base_interactive,
      ggplot2::aes(colour = .data$chr_band,
                   tooltip = .data$.tooltip, data_id = .data$SNP),
      data = prepped[!prepped$.over, ],
      size = point_size, alpha = point_alpha, raster = plan$base_raster
    ) +
    (if (any(prepped$.over)) {
      .point_geom(
        plan$highlight_interactive,
        ggplot2::aes(colour = .data$chr_band,
                     tooltip = .data$.tooltip, data_id = .data$SNP),
        data = .with_tooltip(prepped[prepped$.over, ]),
        size = point_size, shape = 17
      )
    }) +
    ggplot2::scale_colour_manual(values = c(`TRUE` = colors[1],
                                            `FALSE` = colors[2]),
                                 guide = "none") +
    ggplot2::scale_x_continuous(
      breaks = centers,
      labels = names(centers),
      guide = ggplot2::guide_axis(check.overlap = TRUE),
      expand = ggplot2::expansion(mult = 0.005)
    ) +
    .y_scale(threshold) +
    .threshold_lines(threshold, suggestive,
                     significant_color %||% .gwasplot_pal$accent) +
    (if (is.null(known)) {
      .signal_layers(prepped, hits, "cum_pos", threshold, lead_window,
                     significant_color, highlight_color, point_size,
                     plan$highlight_interactive)
    } else {
      c(.known_layers(prepped, leads, hits, status_col, point_size,
                      plan$highlight_interactive),
        .known_key(leads, status_col))
    })

  if (nrow(hits) > 0 && isTRUE(label)) {
    hits$.label <- .label_text(hits, label_by)
    p <- p + .repel_labels(hits, "cum_pos", "neg_log10_p",
                           nudge_y = 0.05 * max(prepped$neg_log10_p),
                           box = if (!is.null(known)) status_col[hits$status])
  }

  p <- p +
    ggplot2::labs(
      x = "Chromosome",
      y = expression(-log[10](italic(P))),
      title = title,
      subtitle = subtitle
    ) +
    ggplot2::coord_cartesian(ylim = ylim,
                             clip = if (is.null(ylim)) "off" else "on") +
    theme_gwasplot()
  if (!is.null(known)) {
    p <- p + ggplot2::theme(
      legend.position = "top", legend.justification = "left",
      legend.location = "plot",
      legend.margin = ggplot2::margin(0, 0, 4, 0)
    )
  }

  .as_girafe(p, plan$return_girafe, width_svg = 7.5, height_svg = 4.6)
}
