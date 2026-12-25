# Standardise a gene table: one row per gene, plus optional exon rows.
.check_genes <- function(genes) {
  need <- c("gene", "start", "end")
  if (!is.data.frame(genes) || !all(need %in% names(genes))) {
    stop("`genes` needs the columns gene, start and end ",
         "(optional: strand, type).", call. = FALSE)
  }
  out <- data.frame(
    gene = as.character(genes$gene),
    start = as.numeric(genes$start) / 1e6, end = as.numeric(genes$end) / 1e6,
    strand = if ("strand" %in% names(genes)) as.character(genes$strand) else "*",
    type = if ("type" %in% names(genes)) as.character(genes$type) else "gene"
  )
  out
}

# Greedy rows, so that genes and their centred names never overlap.
.gene_lanes <- function(left, right) {
  lane <- integer(length(left))
  ends <- numeric(0)
  for (i in order(left)) {
    free <- which(ends < left[i])
    k <- if (length(free)) free[1] else length(ends) + 1L
    lane[i] <- k
    ends[k] <- right[i]
  }
  lane
}

.gene_panel <- function(genes, xlim, highlight, interactive, expand = 0.01) {
  g <- .check_genes(genes)
  g <- g[g$end >= xlim[1] & g$start <= xlim[2], , drop = FALSE]
  g$xmin <- pmax(g$start, xlim[1])
  g$xmax <- pmin(g$end, xlim[2])
  body <- g[g$type == "gene", , drop = FALSE]
  exon <- g[g$type == "exon", , drop = FALSE]

  p <- ggplot2::ggplot()
  if (nrow(body) > 0) {
    # Plotmath arrows: unlike arrow characters, every graphics device has them.
    arrow <- ifelse(body$strand %in% c("+", "1"), "%s %%->%% phantom()",
                    ifelse(body$strand %in% c("-", "-1"),
                           "phantom() %%<-%% %s", "%s"))
    quoted <- vapply(body$gene, deparse, character(1), USE.NAMES = FALSE)
    body$label <- sprintf(arrow, sprintf("italic(%s)", quoted))
    # Room for the name: about 1.3% of the width per character at 8 inches.
    half <- pmax(body$xmax - body$xmin,
                 (nchar(body$gene) + 3) * 0.013 * diff(xlim)) / 2
    body$mid <- pmin(pmax((body$xmin + body$xmax) / 2, xlim[1] + half),
                     xlim[2] - half)
    body$lane <- -.gene_lanes(pmin(body$xmin, body$mid - half),
                              pmax(body$xmax, body$mid + half) +
                                0.01 * diff(xlim))
    body$col <- ifelse(body$gene %in% highlight, .gwasplot_pal$accent,
                       .gwasplot_pal$muted)
    m <- match(exon$gene, body$gene)
    exon <- exon[!is.na(m), , drop = FALSE]
    exon$lane <- body$lane[m[!is.na(m)]]
    exon$col <- body$col[m[!is.na(m)]]
    has_exon <- body$gene %in% exon$gene
    body$tip <- sprintf("<b>%s</b><br/>%s to %s", body$gene,
                        format(body$start * 1e6, big.mark = ",", trim = TRUE),
                        format(body$end * 1e6, big.mark = ",", trim = TRUE))
    # Genes without exon rows are drawn as one solid box.
    solid <- body[!has_exon, , drop = FALSE]
    boxes <- rbind(exon[c("xmin", "xmax", "lane", "col")],
                   solid[c("xmin", "xmax", "lane", "col")])
    line <- ggplot2::aes(x = .data$xmin, xend = .data$xmax, y = .data$lane,
                         yend = .data$lane, colour = .data$col)
    if (interactive) {
      line$tooltip <- ggplot2::aes(tooltip = .data$tip)$tooltip
      line$data_id <- ggplot2::aes(data_id = .data$gene)$data_id
      p <- p + ggiraph::geom_segment_interactive(line, body, linewidth = 0.6)
    } else {
      p <- p + ggplot2::geom_segment(line, body, linewidth = 0.6)
    }
    p <- p +
      ggplot2::geom_rect(
        ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                     ymin = .data$lane - 0.16, ymax = .data$lane + 0.16,
                     fill = .data$col, colour = .data$col),
        boxes, linewidth = 0.25
      ) +
      ggplot2::geom_text(
        ggplot2::aes(x = .data$mid, y = .data$lane + 0.42,
                     label = .data$label),
        body, size = 3.2, parse = TRUE, colour = .gwasplot_pal$ink,
        family = getOption("gwasplot.family", "")
      ) +
      ggplot2::scale_colour_identity() +
      ggplot2::scale_fill_identity() +
      ggplot2::scale_y_continuous(limits = c(min(body$lane) - 0.35, -0.3),
                                  expand = ggplot2::expansion(0))
  }
  p +
    ggplot2::scale_x_continuous(limits = xlim,
                                expand = ggplot2::expansion(expand)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = "Position (Mb)", y = NULL) +
    theme_gwasplot() +
    ggplot2::theme(axis.line.y = ggplot2::element_blank(),
                   axis.ticks.y = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_blank())
}

#' Gene track
#'
#' Draws the genes of a region: a line for the gene, boxes for its exons and an
#' arrow for its direction. Genes that would overlap go on separate rows.
#'
#' @param genes Data frame with columns `gene`, `start` and `end` (base pairs),
#'   and optionally `strand` (`"+"` or `"-"`) and `type`. Rows with `type`
#'   `"gene"` give the gene; rows with `"exon"` give its boxes. Without exon
#'   rows a gene is one solid box. All rows must be on one chromosome.
#' @param xlim Base-pair window `c(start, end)`. Defaults to all genes.
#' @param highlight Names of genes to draw in the accent colour.
#' @param title,subtitle Optional plot title and subtitle.
#' @param interactive Logical; if `TRUE`, hover a gene for its coordinates
#'   (requires \pkg{ggiraph}).
#'
#' @return A [ggplot2::ggplot] object, or a [ggiraph::girafe()] htmlwidget when
#'   `interactive = TRUE`.
#' @seealso [gwas_locus()]
#' @export
#'
#' @examples
#' gwas_genes(fto_locus$genes, highlight = "FTO")
gwas_genes <- function(genes, xlim = NULL, highlight = NULL,
                       title = NULL, subtitle = NULL, interactive = FALSE) {
  if (is.null(xlim)) xlim <- range(genes$start, genes$end)
  p <- .gene_panel(genes, xlim / 1e6, highlight, interactive) +
    ggplot2::labs(title = title, subtitle = subtitle)
  .as_girafe(p, interactive, width_svg = 8, height_svg = 2.2)
}
