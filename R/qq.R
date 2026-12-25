#' Genomic inflation factor
#'
#' The median chi-squared statistic of the study divided by its expected value
#' under no association, 0.455 (Devlin and Roeder, 1999). It asks one question:
#' is the *middle* SNP of the study, which should show nothing, behaving as chance
#' predicts?
#'
#' @section Reading lambda:
#' * **Close to 1**: the middle SNP has a p-value near 0.5, as chance gives.
#' * **Above 1**: p-values are smaller than expected across the genome. The cause can
#'   be a problem, such as population structure, relatedness or a batch effect. It
#'   can also be real: thousands of tiny effects in a large study. Lambda cannot tell
#'   these apart; LD score regression can help (Bulik-Sullivan et al., 2015).
#' * **Below 1**: p-values are larger than expected. The test is too strict, for
#'   example because a correction was applied twice, and real loci are missed.
#'
#' There is no universal cut-off, because lambda from real effects grows with the
#' sample size. Always look at the shape of the Q-Q plot as well: see [qq_examples].
#'
#' @references
#' Devlin B, Roeder K (1999). Genomic control for association studies.
#' *Biometrics* 55, 997-1004. \doi{10.1111/j.0006-341x.1999.00997.x}
#'
#' Bulik-Sullivan BK et al. (2015). LD Score regression distinguishes confounding
#' from polygenicity in genome-wide association studies. *Nature Genetics* 47,
#' 291-295. \doi{10.1038/ng.3211}
#'
#' @param p Numeric vector of p-values from *all* tested markers.
#' @return A single number.
#' @seealso [gwas_qq()]
#' @export
#'
#' @examples
#' gwas_lambda(gwas_example$P)
gwas_lambda <- function(p) {
  p <- p[!is.na(p)]
  if (!length(p)) stop("`p` has no values.", call. = FALSE)
  # A quantile of p maps to the same quantile of the statistic, so one qchisq()
  # call is enough, however large the study.
  stats::qchisq(stats::median(p), df = 1, lower.tail = FALSE) /
    stats::qchisq(0.5, df = 1)
}

# Q-Q coordinates for one set of p-values. All markers set the ranks; only the
# drawing is thinned, and only where dots overlap (expected -log10 P below 2).
.qq_points <- function(data, ci) {
  data <- data[order(data$P), , drop = FALSE]
  n <- nrow(data)
  i <- seq_len(n)
  expected <- -log10((i - 0.5) / n)
  keep <- expected > 2 | !duplicated(round(expected, 3))
  out <- data[keep, , drop = FALSE]
  i <- i[keep]
  out$expected <- expected[keep]
  out$observed <- -log10(out$P)
  tail <- (1 - ci) / 2
  out$lower <- -log10(stats::qbeta(1 - tail, i, n - i + 1))
  out$upper <- -log10(stats::qbeta(tail, i, n - i + 1))
  out
}

#' Q-Q plot of GWAS p-values
#'
#' Compares the observed p-values with those expected if no marker were
#' associated. Dots on the diagonal are what chance gives; a tail that lifts
#' off is signal; a whole line that lifts off early points to inflation. The
#' genomic inflation factor is written in the subtitle.
#'
#' Use *every* tested marker. A table that was filtered or thinned by p-value,
#' such as [gwas_bmi], gives a wrong plot and a wrong lambda.
#'
#' @inheritParams gwas_manhattan
#' @param threshold Genome-wide significance p-value. Markers below it are
#'   coloured. `NULL` colours none.
#' @param ci Width of the pointwise confidence band around the diagonal
#'   (default `0.95`). `NULL` draws none.
#' @param lambda Logical; write the genomic inflation factor (default `TRUE`).
#' @param color Colour of the markers that do not pass `threshold`.
#' @param colors Colours for the traits when the data has a `trait` column with
#'   more than one trait. Each trait is then one colour throughout.
#' @param point_size Size of the points.
#' @param panels Logical; if `TRUE` and the data has several traits, draw one panel
#'   per trait, each with its own lambda, instead of one colour per trait.
#' @param ymax Cut the y axis at this \eqn{-\log_{10}(P)}. Markers beyond it are drawn
#'   as triangles at the edge. One huge locus otherwise hides the lower part of the
#'   curve, which is where inflation shows. Lambda still uses every marker.
#'
#' @return A [ggplot2::ggplot] object, or a [ggiraph::girafe()] htmlwidget when
#'   `interactive = TRUE`.
#' @seealso [gwas_lambda()], [gwas_manhattan()]
#' @export
#'
#' @examples
#' gwas_qq(gwas_example)
#' gwas_qq(gwas_multi)
#'
#' # What good and bad look like
#' gwas_qq(qq_examples, panels = TRUE, ymax = 8)
gwas_qq <- function(data,
                    threshold = 5e-8,
                    ci = 0.95,
                    lambda = TRUE,
                    color = "#8F8A94",
                    significant_color = "#B4405F",
                    colors = NULL,
                    point_size = 1.3,
                    interactive = FALSE,
                    title = NULL,
                    subtitle = NULL,
                    panels = FALSE,
                    ymax = NULL) {
  if (!is.null(attr(data, "thinned_from"))) {
    warning("This table was thinned by p-value, so its Q-Q plot and lambda ",
            "are not valid. Use the full results.", call. = FALSE)
  }
  if (!is.null(ymax) && (!is.numeric(ymax) || length(ymax) != 1 ||
                         is.na(ymax) || ymax <= 0)) {
    stop("`ymax` must be one positive number.", call. = FALSE)
  }
  data <- validate_gwas(data)
  traits <- if ("trait" %in% names(data)) unique(data$trait) else NULL
  multi <- length(traits) > 1L
  sets <- if (multi) split(data, factor(data$trait, traits)) else list(data)

  pts <- do.call(rbind, lapply(sets, .qq_points, ci = ci %||% 0.95))
  pts$over <- if (is.null(ymax)) FALSE else pts$observed > ymax
  if (!is.null(ymax)) {
    pts$observed <- pmin(pts$observed, ymax)
    pts$upper <- pmin(pts$upper, ymax)
    pts$lower <- pmin(pts$lower, ymax)
  }
  if (interactive) pts$.tooltip <- .tooltip_text(pts)
  lam <- vapply(sets, function(d) gwas_lambda(d$P), numeric(1))

  panels <- isTRUE(panels) && multi
  if (panels) pts$trait <- factor(pts$trait, traits)

  p <- ggplot2::ggplot(pts, ggplot2::aes(.data$expected, .data$observed))
  if (!is.null(ci)) {
    # Traits of one study share a marker count, so one band is enough.
    band <- if (multi && !panels) pts[pts$trait == traits[1], ] else pts
    p <- p + ggplot2::geom_ribbon(
      data = band,
      ggplot2::aes(ymin = .data$lower, ymax = .data$upper), fill = "#EFEDEE"
    )
  }
  p <- p + ggplot2::geom_abline(slope = 1, intercept = 0, linewidth = 0.4,
                                linetype = "dashed",
                                colour = .gwasplot_pal$muted)

  hover <- ggplot2::aes(tooltip = .data$.tooltip, data_id = .data$SNP)
  if (multi && !panels) {
    cols <- rep(colors %||% .trait_pal, length.out = length(traits))
    pts$trait <- factor(pts$trait, traits)
    aes_trait <- hover
    aes_trait$colour <- ggplot2::aes(colour = .data$trait)$colour
    labs <- if (lambda) {
      as.expression(Map(function(t, l) bquote(.(t) * " (" * lambda == .(l) * ")"),
                        traits, sprintf("%.2f", lam)))
    } else {
      traits
    }
    p <- p +
      .point_geom(interactive, aes_trait, data = pts[!pts$over, ],
                  size = point_size) +
      ggplot2::scale_colour_manual(values = stats::setNames(cols, traits),
                                   labels = labs, name = NULL)
  } else {
    if (lambda && is.null(subtitle) && !panels) {
      # Plotmath, because the default PDF device has no Greek letters in text.
      subtitle <- bquote(lambda == .(sprintf("%.2f", lam)) * ", " *
                           .(format(nrow(data), big.mark = ",")) * " markers")
    }
    sig <- if (is.null(threshold)) FALSE else pts$P < threshold
    p <- p + .point_geom(interactive, hover, data = pts[!sig & !pts$over, ],
                         colour = color, size = point_size)
    if (any(sig)) {
      p <- p + .point_geom(interactive, hover, data = pts[sig & !pts$over, ],
                           colour = significant_color, size = point_size * 1.15)
    }
  }

  if (any(pts$over)) {
    over <- pts[pts$over, ]
    p <- p + if (multi && !panels) {
      .point_geom(interactive, aes_trait, data = over, shape = 17,
                  size = point_size * 1.4)
    } else {
      hit <- !is.null(threshold) & over$P < (threshold %||% 0)
      .point_geom(interactive, hover, data = over, shape = 17,
                  size = point_size * 1.4,
                  colour = ifelse(hit, significant_color, color))
    }
  }

  p <- p +
    ggplot2::scale_x_continuous(limits = c(0, NA),
                                expand = ggplot2::expansion(c(0, 0.03))) +
    ggplot2::scale_y_continuous(limits = c(0, NA),
                                expand = ggplot2::expansion(c(0, 0.05))) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = expression("Expected " * -log[10](italic(P))),
                  y = expression("Observed " * -log[10](italic(P))),
                  title = title, subtitle = subtitle) +
    theme_gwasplot()
  if (panels) {
    p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$trait), axes = "all") +
      ggplot2::theme(strip.background = ggplot2::element_blank(),
                     panel.spacing = ggplot2::unit(1.4, "lines"),
                     strip.text = ggplot2::element_text(
        face = "bold", hjust = 0, size = ggplot2::rel(1.05),
        colour = .gwasplot_pal$ink))
    if (lambda) {
      text <- data.frame(trait = factor(traits, traits),
                         lab = sprintf("lambda == '%.2f'", lam))
      p <- p + ggplot2::geom_text(
        data = text, ggplot2::aes(x = 0, y = Inf, label = .data$lab),
        parse = TRUE, hjust = -0.15, vjust = 1.4, size = 4.4,
        colour = .gwasplot_pal$ink, family = getOption("gwasplot.family", "")
      )
    }
  } else if (multi) {
    p <- p + ggplot2::theme(
      legend.position = "inside", legend.position.inside = c(0.02, 0.98),
      legend.justification = c(0, 1)
    )
  }
  side <- if (panels) 8 else 5.5
  .as_girafe(p, interactive, width_svg = side, height_svg = side)
}
