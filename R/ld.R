# Sequential r2 colours: light is weak, dark is strong. Lightness falls all the
# way, so the scale also reads in greyscale.
.ld_pal <- c("#F4F2F4", "#DDA5B5", "#B4405F", "#561B30")

.ld_scale <- function() {
  ggplot2::scale_fill_gradientn(
    colours = .ld_pal, limits = c(0, 1),
    breaks = c(0, 0.5, 1), na.value = "white",
    name = expression("LD, " * italic(r)^2),
    guide = ggplot2::guide_colourbar(
      direction = "horizontal", title.position = "top",
      theme = ggplot2::theme(
        legend.key.width = ggplot2::unit(3, "cm"),
        legend.key.height = ggplot2::unit(0.22, "cm"),
        legend.ticks = ggplot2::element_blank()
      )
    )
  )
}

#' Linkage disequilibrium from genotypes
#'
#' Squared correlation between the allele counts of every pair of SNPs, the
#' usual composite estimate of \eqn{r^2} for unphased genotypes. With phased
#' haplotypes coded 0/1 it is the haplotype \eqn{r^2}.
#'
#' @param genotypes Numeric matrix with samples (or haplotypes) in rows and SNPs
#'   in named columns, holding allele counts 0, 1, 2 (or 0, 1). `NA` is allowed.
#' @return A square matrix of \eqn{r^2}, named by SNP. SNPs that do not vary in
#'   these samples get `NA`.
#' @seealso [gwas_ld()], [gwas_locus()]
#' @export
#'
#' @examples
#' g <- cbind(rs1 = c(0, 1, 2, 1, 0), rs2 = c(0, 1, 2, 2, 0),
#'            rs3 = c(2, 0, 1, 0, 1))
#' ld_r2(g)
ld_r2 <- function(genotypes) {
  genotypes <- as.matrix(genotypes)
  if (!is.numeric(genotypes) || is.null(colnames(genotypes))) {
    stop("`genotypes` must be a numeric matrix with SNP names as columns.",
         call. = FALSE)
  }
  use <- if (anyNA(genotypes)) "pairwise.complete.obs" else "everything"
  suppressWarnings(stats::cor(genotypes, use = use))^2
}

.check_ld <- function(ld) {
  if (!is.matrix(ld) || !is.numeric(ld) || nrow(ld) != ncol(ld) ||
      is.null(colnames(ld)) ||
      (!is.null(rownames(ld)) && !identical(rownames(ld), colnames(ld)))) {
    stop("`ld` must be a square matrix of r2 with SNP names on both sides, ",
         "such as ld_r2() returns.", call. = FALSE)
  }
  if (any(ld < 0 | ld > 1 + 1e-8, na.rm = TRUE)) {
    stop("`ld` must hold r2 values between 0 and 1.", call. = FALSE)
  }
  rownames(ld) <- colnames(ld)
  ld
}

# Pick at most `n` SNPs evenly along the region, always keeping `always`.
.spread <- function(snps, n, always = NULL) {
  if (length(snps) <= n) return(snps)
  pick <- snps[unique(round(seq(1, length(snps), length.out = n)))]
  snps[snps %in% union(pick, always)]
}

# The LD triangle. `snps`: data frame with SNP and x (position in Mb, or NULL
# for no connectors), ordered along the region. `xlim` in the same unit.
.ld_panel <- function(ld, snps, xlim, lead, interactive, expand = 0.01) {
  n <- nrow(snps)
  step <- diff(xlim) / n
  slot <- xlim[1] + (seq_len(n) - 0.5) * step
  pair <- which(upper.tri(diag(n)), arr.ind = TRUE)
  i <- pair[, 1]
  j <- pair[, 2]
  mid <- (slot[i] + slot[j]) / 2
  depth <- -(j - i) / 2
  r2 <- ld[cbind(match(snps$SNP[i], colnames(ld)),
                 match(snps$SNP[j], colnames(ld)))]
  id <- seq_along(i)
  cells <- data.frame(
    id = rep(id, each = 4),
    x = as.vector(rbind(mid - step / 2, mid, mid + step / 2, mid)),
    y = as.vector(rbind(depth, depth + 0.5, depth, depth - 0.5)),
    r2 = rep(r2, each = 4)
  )
  mapping <- ggplot2::aes(.data$x, .data$y, group = .data$id, fill = .data$r2)
  tiles <- if (interactive) {
    cells$tip <- rep(sprintf("%s \u00d7 %s<br/>r\u00b2: %.2f",
                             snps$SNP[i], snps$SNP[j], r2), each = 4)
    mapping$tooltip <- ggplot2::aes(tooltip = .data$tip)$tooltip
    mapping$data_id <- ggplot2::aes(data_id = .data$id)$data_id
    ggiraph::geom_polygon_interactive(mapping, cells, colour = NA)
  } else {
    ggplot2::geom_polygon(mapping, cells, colour = NA)
  }

  p <- ggplot2::ggplot() + tiles + .ld_scale()
  if (!is.null(snps$x)) {
    top <- max(3, n * 0.11)
    link <- data.frame(x = snps$x, xend = slot, lead = snps$SNP %in% lead)
    seg <- ggplot2::aes(x = .data$x, xend = .data$xend, y = top, yend = 0.3)
    line <- ggplot2::geom_segment
    if (interactive) {
      # The same id as the SNP above, so hovering either lights up both.
      link$SNP <- snps$SNP
      seg$data_id <- ggplot2::aes(data_id = .data$SNP)$data_id
      seg$tooltip <- ggplot2::aes(tooltip = .data$SNP)$tooltip
      line <- ggiraph::geom_segment_interactive
    }
    p <- p +
      line(seg, link[!link$lead, ], linewidth = 0.2, colour = "#B9B4BB") +
      line(seg, link[link$lead, ], linewidth = 0.6, colour = .gwasplot_pal$ink)
  }
  p +
    ggplot2::scale_x_continuous(limits = xlim,
                                expand = ggplot2::expansion(expand)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(c(0.01, 0))) +
    ggplot2::coord_cartesian(clip = "off") +
    theme_gwasplot() +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.title.x = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank(),
      legend.position = "inside", legend.position.inside = c(0, 0.02),
      legend.justification = c(0, 0)
    )
}

#' Triangle heat map of linkage disequilibrium
#'
#' Shows \eqn{r^2} between every pair of SNPs. SNPs are evenly spaced along the
#' top edge, and thin lines join each one to its true position. Dark triangles
#' are blocks of SNPs that are inherited together.
#'
#' @param ld Square matrix of \eqn{r^2} with SNP names, from [ld_r2()] or
#'   another program. It should come from a population that matches the GWAS.
#' @param data Optional GWAS table that gives the SNP positions. SNPs missing
#'   from either `ld` or `data` are left out. Without it, SNPs are drawn in
#'   matrix order and no position lines are shown.
#' @param lead Optional SNP id whose position line is drawn in black.
#' @param max_snps Largest number of SNPs to draw. Longer regions are sampled
#'   evenly, and a message says so.
#' @param title,subtitle Optional plot title and subtitle.
#' @param interactive Logical; if `TRUE`, hover a cell for its two SNPs and
#'   \eqn{r^2} (requires \pkg{ggiraph}).
#'
#' @return A [ggplot2::ggplot] object, or a [ggiraph::girafe()] htmlwidget when
#'   `interactive = TRUE`.
#' @seealso [gwas_locus()] to stack it under the association plot and genes.
#' @export
#'
#' @examples
#' gwas_ld(fto_locus$ld, fto_locus$gwas, lead = "rs1421085")
gwas_ld <- function(ld, data = NULL, lead = NULL, max_snps = 120,
                    title = NULL, subtitle = NULL, interactive = FALSE) {
  ld <- .check_ld(ld)
  if (is.null(data)) {
    snps <- data.frame(SNP = .spread(colnames(ld), max_snps, lead))
    total <- ncol(ld)
    xlim <- c(0, 1)
  } else {
    data <- validate_gwas(data)
    data <- data[data$SNP %in% colnames(ld), , drop = FALSE]
    if (length(unique(data$CHR)) > 1L) {
      stop("The SNPs in `ld` lie on more than one chromosome.", call. = FALSE)
    }
    data <- data[order(data$POS), , drop = FALSE]
    total <- nrow(data)
    keep <- .spread(data$SNP, max_snps, lead)
    data <- data[data$SNP %in% keep, , drop = FALSE]
    snps <- data.frame(SNP = data$SNP, x = data$POS / 1e6)
    xlim <- range(snps$x)
  }
  if (nrow(snps) < 2) {
    stop("Fewer than two SNPs are shared by `ld` and `data`.", call. = FALSE)
  }
  if (nrow(snps) < total) {
    message(sprintf("gwas_ld(): drawing %d of %d SNPs, evenly spread; see `max_snps`.",
                    nrow(snps), total))
  }
  p <- .ld_panel(ld, snps, xlim, lead, interactive) +
    ggplot2::labs(title = title, subtitle = subtitle)
  .as_girafe(p, interactive, width_svg = 8, height_svg = 4.8)
}
