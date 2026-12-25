#' One locus in full: association, genes and LD
#'
#' Stacks up to five views: the whole genome, the chromosome with its bands, the
#' SNPs of the locus, the genes, and the LD triangle. The last three share one
#' position axis. Give
#' only what you have; each part is optional except the association plot.
#'
#' With `ld`, SNPs are coloured by their \eqn{r^2} with the lead SNP, on the
#' same scale as the triangle. SNPs without an LD value are drawn as crosses.
#'
#' @inheritParams gwas_chromosome
#' @param xlim Base-pair window `c(start, end)`. By default 250 kb either side of
#'   the lead SNP.
#' @param genes Optional gene table; see [gwas_genes()].
#' @param ld Optional square matrix of \eqn{r^2}; see [gwas_ld()].
#' @param genome Optional GWAS table for the whole genome. When given, a
#'   Manhattan plot goes on top, with lines that open out onto the locus.
#' @param bands Optional chromosome bands, such as [hg38_bands]. Adds an ideogram
#'   with the locus marked; see [gwas_ideogram()].
#' @param interactive Logical; if `TRUE`, return a \pkg{ggiraph} widget. Hover a
#'   SNP for its details, and its line to the LD triangle lights up with it.
#' @param lead SNP id of the lead SNP. By default the strongest SNP in the
#'   window.
#' @param highlight_genes Names of genes to draw in the accent colour.
#' @param max_snps Largest number of SNPs in the LD triangle; see [gwas_ld()].
#' @param label_by Text for the lead SNP: `"SNP"` (default), `"gene"` or
#'   `"both"`.
#'
#' @return A \pkg{patchwork} object, or a [ggiraph::girafe()] htmlwidget when
#'   `interactive = TRUE`. Requires the \pkg{patchwork} package.
#' @seealso [gwas_chromosome()], [gwas_genes()], [gwas_ld()]
#' @export
#'
#' @examples
#' if (requireNamespace("patchwork", quietly = TRUE)) {
#'   gwas_locus(fto_locus$gwas, chr = 16, genes = fto_locus$genes,
#'              ld = fto_locus$ld, bands = hg38_bands, highlight_genes = "FTO")
#' }
gwas_locus <- function(data, chr, xlim = NULL, genes = NULL, ld = NULL,
                       genome = NULL, bands = NULL,
                       lead = NULL, highlight_genes = NULL,
                       threshold = 5e-8, max_snps = 120,
                       label_by = c("SNP", "gene", "both"),
                       interactive = FALSE, title = NULL, subtitle = NULL) {
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("gwas_locus() requires the 'patchwork' package.", call. = FALSE)
  }
  label_by <- match.arg(label_by)
  data <- validate_gwas(data)
  sub <- data[.on_chr(data$CHR, chr), , drop = FALSE]
  if (!is.null(xlim)) {
    sub <- sub[sub$POS >= xlim[1] & sub$POS <= xlim[2], , drop = FALSE]
  }
  if (nrow(sub) == 0) {
    stop("No markers in the requested region.", call. = FALSE)
  }
  if (is.null(lead)) lead <- sub$SNP[which.min(sub$P)]
  if (!lead %in% sub$SNP) {
    stop(sprintf("Lead SNP '%s' is not in the region.", lead), call. = FALSE)
  }
  if (is.null(xlim)) {
    xlim <- sub$POS[match(lead, sub$SNP)] + c(-2.5e5, 2.5e5)
    xlim[1] <- max(xlim[1], 0)
    sub <- sub[sub$POS >= xlim[1] & sub$POS <= xlim[2], , drop = FALSE]
  }
  sub <- sub[order(sub$POS), , drop = FALSE]
  mb <- xlim / 1e6
  panels <- list()
  heights <- numeric(0)

  if (!is.null(genome)) {
    # With an ideogram the genome opens onto the chromosome, else onto the locus.
    top <- .genome_panel(genome, chr, if (is.null(bands)) xlim, threshold)
    panels <- c(panels, list(top$plot, .wedge_panel(top$at, top$full, 0.005)))
    heights <- c(heights, 1.5, if (is.null(bands)) 0.45 else 0.3)
  }
  if (!is.null(bands)) {
    b <- .check_bands(bands, chr)
    panels <- c(panels, list(
      .ideogram_panel(bands, chr, mb, interactive),
      .wedge_panel(mb, c(min(b$start), max(b$end)), 0.01)
    ))
    heights <- c(heights, 0.42, 0.35)
  }

  if (!is.null(ld)) {
    ld <- .check_ld(ld)
    if (!lead %in% colnames(ld)) {
      stop(sprintf("Lead SNP '%s' is not in `ld`; choose another `lead`.", lead),
           call. = FALSE)
    }
    sub$r2 <- ld[lead, ][match(sub$SNP, colnames(ld))]
  }
  assoc <- .assoc_panel(sub, mb, lead, threshold, label_by, !is.null(ld),
                        interactive)
  panels <- c(panels, list(assoc))
  heights <- c(heights, 2)

  # The lowest panel with positions carries the axis.
  if (!is.null(genes)) {
    track <- .gene_panel(genes, mb, highlight_genes, interactive)
    panels[[length(panels)]] <- assoc + .no_x_text()
    panels <- c(panels, list(track))
    lanes <- length(unique(stats::na.omit(unlist(
      lapply(track$layers, function(l) l$data$lane)))))
    heights <- c(heights, 0.35 * max(lanes, 1) + 0.1)
  }
  k <- length(panels)
  panels[[k]] <- panels[[k]] +
    ggplot2::labs(x = sprintf("Chromosome %s position (Mb)",
                              sub("^chr", "", as.character(chr),
                                  ignore.case = TRUE)))

  if (!is.null(ld)) {
    snps <- sub$SNP[!is.na(sub$r2)]
    keep <- .spread(snps, max_snps, lead)
    if (length(keep) < 2) {
      stop("Fewer than two SNPs of the region are in `ld`.", call. = FALSE)
    }
    if (length(keep) < length(snps)) {
      message(sprintf(
        "gwas_locus(): LD triangle shows %d of %d SNPs, evenly spread; see `max_snps`.",
        length(keep), length(snps)))
    }
    d <- sub[sub$SNP %in% keep, ]
    tri <- .ld_panel(ld, data.frame(SNP = d$SNP, x = d$POS / 1e6), mb, lead,
                     interactive)
    panels <- c(panels, list(tri))
    heights <- c(heights, 2.3)
  }

  out <- patchwork::wrap_plots(panels, ncol = 1, heights = heights) +
    patchwork::plot_annotation(title = title, subtitle = subtitle,
                               theme = theme_gwasplot())
  .as_girafe(out, interactive, width_svg = 7.5, height_svg = 1 + sum(heights) * 1.15)
}

# Rows on chromosome `chr`, with or without a "chr" prefix on either side.
.on_chr <- function(x, chr) {
  bare <- function(z) sub("^chr", "", as.character(z), ignore.case = TRUE)
  bare(x) == bare(chr)
}

.no_x_text <- function() {
  ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                 axis.title.x = ggplot2::element_blank(),
                 plot.margin = ggplot2::margin(4, 14, 2, 12))
}

.assoc_panel <- function(sub, xlim, lead, threshold, label_by, by_ld,
                         interactive) {
  sub$neg_log10_p <- -log10(sub$P)
  sub$pos_mb <- sub$POS / 1e6
  if (interactive) {
    sub$.tooltip <- .tooltip_text(sub)
    if (by_ld) {
      sub$.tooltip <- paste0(sub$.tooltip, ifelse(
        is.na(sub$r2), "", sprintf("<br/>r\u00b2 with lead: %.2f", sub$r2)))
    }
  }
  is_lead <- sub$SNP == lead
  hit <- sub[is_lead, , drop = FALSE]
  hit$.label <- .label_text(hit, label_by)
  # Put the name on the side of the lead SNP with fewer tall neighbours.
  tall <- sub$neg_log10_p > 0.75 * hit$neg_log10_p[1]
  side <- if (sum(tall & sub$pos_mb > hit$pos_mb[1]) >
              sum(tall & sub$pos_mb < hit$pos_mb[1])) -1 else 1
  size <- max(.auto_size(nrow(sub)), 1.3) * 1.3
  base <- ggplot2::aes(x = .data$pos_mb, y = .data$neg_log10_p,
                       tooltip = .data$.tooltip, data_id = .data$SNP)

  p <- ggplot2::ggplot(sub) +
    .y_scale(threshold) +
    .threshold_lines(threshold, NULL, .gwasplot_pal$accent)
  if (by_ld) {
    # Draw strong LD last, so it is not hidden.
    known <- sub[!is.na(sub$r2) & !is_lead, , drop = FALSE]
    known <- known[order(known$r2), , drop = FALSE]
    r2_aes <- base
    r2_aes$fill <- ggplot2::aes(fill = .data$r2)$fill
    p <- p +
      .point_geom(interactive, base, data = sub[is.na(sub$r2), , drop = FALSE],
                  shape = 4, colour = "#8F8A94", size = size * 0.7) +
      .point_geom(interactive, r2_aes, data = known, size = size * 1.15,
                  shape = 21, colour = "#8F8A94", stroke = 0.25,
                  show.legend = FALSE) +
      .ld_scale()
  } else {
    sig <- if (is.null(threshold)) rep(FALSE, nrow(sub)) else sub$P < threshold
    p <- p +
      .point_geom(interactive, base, data = sub[!sig, , drop = FALSE],
                  colour = .gwasplot_pal$band[1], size = size) +
      .point_geom(interactive, base, data = sub[sig, , drop = FALSE],
                  colour = .gwasplot_pal$accent, size = size)
  }
  p +
    .point_geom(interactive, base, data = hit, shape = 23, size = size * 2,
                fill = .gwasplot_pal$ink, colour = "white", stroke = 0.5) +
    .repel_labels(hit, "pos_mb", "neg_log10_p",
                  nudge_x = side * 0.1 * diff(xlim)) +
    ggplot2::scale_x_continuous(limits = xlim,
                                expand = ggplot2::expansion(0.01)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = NULL, y = expression(-log[10](italic(P)))) +
    theme_gwasplot()
}

# Whole-genome plot with `at` (base pairs on `chr`) shaded behind the dots.
# Returns the plot, the shaded stretch and the full range in plot coordinates.
.genome_panel <- function(genome, chr, at, threshold) {
  genome <- validate_gwas(genome)
  prep <- .prepare_manhattan(genome)
  here <- .on_chr(prep$CHR, chr)
  if (!any(here)) {
    stop(sprintf("Chromosome '%s' is not in `genome`.", chr), call. = FALSE)
  }
  offset <- prep$cum_pos[here][1] - prep$POS[here][1]
  at <- if (is.null(at)) range(prep$cum_pos[here]) else offset + at
  full <- range(prep$cum_pos)
  w <- max(diff(at), 0.008 * diff(full)) / 2
  man <- .shaded_manhattan(genome, mean(at) - w, mean(at) + w, threshold)
  list(plot = man, at = at, full = full)
}

# Manhattan plot with the stretches `from` to `to` shaded behind the dots.
.shaded_manhattan <- function(genome, from, to, threshold, ymax = NULL) {
  man <- gwas_manhattan(genome, threshold = threshold, ymax = ymax) +
    ggplot2::labs(x = NULL) +
    ggplot2::theme(plot.margin = ggplot2::margin(4, 14, 0, 12))
  mark <- ggplot2::ggplot() +
    ggplot2::annotate("rect", xmin = from, xmax = to, ymin = 0, ymax = Inf,
                      fill = "#EFEDEE")
  man$layers <- c(mark$layers, man$layers)
  man
}

# Wedges that open from the stretches `at` onto the slots `onto` of the next
# panel, by default its full width. Both are data frames with `from` and `to`.
.wedge_panel <- function(at, full, expand, onto = NULL) {
  if (!is.data.frame(at)) at <- data.frame(from = at[1], to = at[2])
  if (is.null(onto)) {
    edge <- full + c(-1, 1) * expand * diff(full)
    onto <- data.frame(from = edge[1], to = edge[2])
  }
  wedge <- data.frame(
    x = c(at$from, at$to, onto$to, onto$from),
    y = rep(c(1, 1, 0, 0), each = nrow(at)), id = seq_len(nrow(at))
  )
  ggplot2::ggplot(wedge, ggplot2::aes(.data$x, .data$y, group = .data$id)) +
    ggplot2::geom_polygon(fill = "#EFEDEE") +
    ggplot2::scale_x_continuous(limits = full, oob = function(x, ...) x,
                                expand = ggplot2::expansion(expand)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(0)) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.margin = ggplot2::margin(0, 14, 0, 12))
}
