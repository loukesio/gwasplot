# Greys for Giemsa stains. Centromere, stalks and variable bands are light.
.stain_pal <- c(gneg = "#F4F2F4", gpos25 = "#DAD6DB", gpos50 = "#BDB8BF",
                gpos75 = "#9B95A0", gpos100 = "#75707B", acen = "#E3DFE4",
                gvar = "#CFCAD1", stalk = "#E3DFE4")

# The bands of one chromosome, in Mb. A table without `stain` or `band` is fine:
# one row per chromosome then gives a plain bar.
.check_bands <- function(bands, chr) {
  if (!is.data.frame(bands) || !all(c("chr", "start", "end") %in% names(bands))) {
    stop("`bands` needs the columns chr, start and end ",
         "(optional: band, stain).", call. = FALSE)
  }
  b <- bands[.on_chr(bands$chr, chr), , drop = FALSE]
  if (nrow(b) == 0) {
    stop(sprintf("Chromosome '%s' is not in `bands`.", chr), call. = FALSE)
  }
  b <- data.frame(
    start = as.numeric(b$start) / 1e6, end = as.numeric(b$end) / 1e6,
    band = if ("band" %in% names(b)) as.character(b$band) else "",
    stain = if ("stain" %in% names(b)) as.character(b$stain) else "gneg"
  )
  b$stain[!b$stain %in% names(.stain_pal)] <- "gneg"
  b[order(b$start), , drop = FALSE]
}

# Half-height of the chromosome at `x`: round ends and a waist at the
# centromere.
.chr_height <- function(x, b) {
  lo <- min(b$start)
  hi <- max(b$end)
  r <- 0.012 * (hi - lo)
  d <- pmin(pmax(pmin(x - lo, hi - x), 0), r)
  h <- sqrt(1 - (1 - d / r)^2)
  cen <- b[b$stain == "acen", , drop = FALSE]
  if (nrow(cen) > 0) {
    from <- min(cen$start)
    to <- max(cen$end)
    mid <- if (nrow(cen) > 1) cen$end[1] else (from + to) / 2
    away <- ifelse(x < mid, (mid - x) / (mid - from), (x - mid) / (to - mid))
    h <- pmin(h, 0.25 + 0.75 * pmin(away, 1))
  }
  h / 2
}

.ideogram_panel <- function(bands, chr, mark, interactive, expand = 0.01) {
  b <- .check_bands(bands, chr)
  name <- .bare_chr(chr)[1]
  span <- c(min(b$start), max(b$end))
  r <- 0.012 * diff(span)
  curve <- r * (1 - cos(seq(0, pi / 2, length.out = 25)))
  grid <- c(span[1] + curve, span[2] - curve,
            seq(span[1], span[2], length.out = 300), b$start, b$end)
  shape <- function(from, to) {
    # One shared grid, dense at the round ends, so bands and outline agree.
    x <- sort(unique(c(from, to, grid[grid > from & grid < to])))
    h <- .chr_height(x, b)
    data.frame(x = c(x, rev(x)), y = c(h, -rev(h)))
  }
  poly <- do.call(rbind, lapply(seq_len(nrow(b)), function(i) {
    cbind(shape(b$start[i], b$end[i]), id = i, fill = .stain_pal[[b$stain[i]]],
          tip = sprintf("<b>%s%s</b><br/>%.1f to %.1f Mb", name, b$band[i],
                        b$start[i], b$end[i]))
  }))
  aes_band <- ggplot2::aes(.data$x, .data$y, group = .data$id, fill = .data$fill)
  bands_layer <- if (interactive) {
    aes_band$tooltip <- ggplot2::aes(tooltip = .data$tip)$tooltip
    aes_band$data_id <- ggplot2::aes(data_id = paste0("band", .data$id))$data_id
    ggiraph::geom_polygon_interactive(aes_band, poly)
  } else {
    ggplot2::geom_polygon(aes_band, poly)
  }
  p <- ggplot2::ggplot() + bands_layer + ggplot2::scale_fill_identity() +
    ggplot2::geom_polygon(ggplot2::aes(.data$x, .data$y),
                          shape(span[1], span[2]), fill = NA,
                          colour = .gwasplot_pal$muted, linewidth = 0.35)

  # Name the bands that are wide enough; the marked one always, and in black.
  b$mid <- (b$start + b$end) / 2
  b$here <- FALSE
  if (!is.null(mark)) {
    b$here <- b$start < mark[2] & b$end > mark[1]
    # A locus is a hair on a chromosome, so give the marker a visible width.
    w <- max(diff(mark), 0.004 * diff(span)) / 2
    p <- p + ggplot2::annotate(
      "rect", xmin = mean(mark) - w, xmax = mean(mark) + w,
      ymin = -0.68, ymax = 0.68, fill = .gwasplot_pal$accent
    )
  }
  room <- 0.0085 * diff(span) * (nchar(b$band) + 1)
  lab <- b[nzchar(b$band) & (b$here | (b$end - b$start) > room), , drop = FALSE]
  # Drop names that would touch the marked one.
  for (i in which(lab$here)) {
    need <- 0.0085 * diff(span) * (nchar(lab$band) + nchar(lab$band[i]) + 2) / 2
    lab <- lab[lab$here | abs(lab$mid - lab$mid[i]) > need, , drop = FALSE]
  }
  p +
    ggplot2::geom_text(
      ggplot2::aes(.data$mid, -0.98, label = .data$band), lab, size = 2.7,
      colour = ifelse(lab$here, .gwasplot_pal$ink, .gwasplot_pal$muted),
      fontface = ifelse(lab$here, "bold", "plain"),
      family = getOption("gwasplot.family", "")
    ) +
    ggplot2::scale_x_continuous(limits = span,
                                expand = ggplot2::expansion(expand)) +
    ggplot2::scale_y_continuous(limits = c(-1.15, 0.7),
                                expand = ggplot2::expansion(0)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(y = paste("Chr", name)) +
    ggplot2::theme_void(base_size = 12,
                        base_family = getOption("gwasplot.family", "")) +
    ggplot2::theme(
      axis.title.y = ggplot2::element_text(
        colour = .gwasplot_pal$muted, angle = 0, vjust = 0.72, size = 10,
        margin = ggplot2::margin(r = 6)),
      plot.margin = ggplot2::margin(2, 14, 2, 12)
    )
}

#' Chromosome ideogram
#'
#' Draws one chromosome with its bands, a waist at the centromere and an optional
#' mark for a locus.
#'
#' @param chr Chromosome to draw, with or without a `"chr"` prefix.
#' @param mark Base-pair window `c(start, end)` to mark, such as the `xlim` of
#'   [gwas_locus()]. Its band is named in black. Very narrow windows are drawn a
#'   little wider so that they stay visible.
#' @param bands Data frame with columns `chr`, `start` and `end`, and optionally
#'   `band` and `stain`, like [hg38_bands]. With one row per chromosome the
#'   ideogram is a plain bar, which suits species without a band map.
#' @param title,subtitle Optional plot title and subtitle.
#' @param interactive Logical; if `TRUE`, hover a band for its name and
#'   coordinates (requires \pkg{ggiraph}).
#'
#' @return A [ggplot2::ggplot] object, or a [ggiraph::girafe()] htmlwidget when
#'   `interactive = TRUE`.
#' @seealso [gwas_locus()], whose `bands` argument adds the ideogram to a locus.
#' @export
#'
#' @examples
#' gwas_ideogram(16, mark = c(53.69e6, 53.91e6))
#'
#' # A species without bands: chromosome lengths are enough
#' gwas_ideogram(4, mark = c(120e6, 124e6),
#'               bands = data.frame(chr = 4, start = 0, end = 250e6))
gwas_ideogram <- function(chr, mark = NULL, bands = gwasplot::hg38_bands,
                          title = NULL, subtitle = NULL, interactive = FALSE) {
  if (!is.null(mark)) mark <- mark / 1e6
  p <- .ideogram_panel(bands, chr, mark, interactive) +
    ggplot2::labs(title = title, subtitle = subtitle) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.4)),
      plot.title.position = "plot"
    )
  .as_girafe(p, interactive, width_svg = 9, height_svg = 1.2)
}
