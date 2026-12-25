#' Genomic inflation factor
#'
#' The median chi-squared statistic of the study divided by its expected value
#' under no association. Close to 1 is what chance gives. Higher values can
#' come from population structure, but also from a highly polygenic trait in a
#' large sample.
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
#'
#' @return A [ggplot2::ggplot] object, or a [ggiraph::girafe()] htmlwidget when
#'   `interactive = TRUE`.
#' @seealso [gwas_lambda()], [gwas_manhattan()]
#' @export
#'
#' @examples
#' gwas_qq(gwas_example)
#' gwas_qq(gwas_multi)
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
                    subtitle = NULL) {
  if (!is.null(attr(data, "thinned_from"))) {
    warning("This table was thinned by p-value, so its Q-Q plot and lambda ",
            "are not valid. Use the full results.", call. = FALSE)
  }
  data <- validate_gwas(data)
  traits <- if ("trait" %in% names(data)) unique(data$trait) else NULL
  multi <- length(traits) > 1L
  sets <- if (multi) split(data, factor(data$trait, traits)) else list(data)

  pts <- do.call(rbind, lapply(sets, .qq_points, ci = ci %||% 0.95))
  if (interactive) pts$.tooltip <- .tooltip_text(pts)
  lam <- vapply(sets, function(d) gwas_lambda(d$P), numeric(1))

  p <- ggplot2::ggplot(pts, ggplot2::aes(.data$expected, .data$observed))
  if (!is.null(ci)) {
    # Traits of one study share a marker count, so one band is enough.
    band <- if (multi) pts[pts$trait == traits[1], ] else pts
    p <- p + ggplot2::geom_ribbon(
      data = band,
      ggplot2::aes(ymin = .data$lower, ymax = .data$upper), fill = "#EFEDEE"
    )
  }
  p <- p + ggplot2::geom_abline(slope = 1, intercept = 0, linewidth = 0.4,
                                linetype = "dashed",
                                colour = .gwasplot_pal$muted)

  hover <- ggplot2::aes(tooltip = .data$.tooltip, data_id = .data$SNP)
  if (multi) {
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
      .point_geom(interactive, aes_trait, data = pts, size = point_size) +
      ggplot2::scale_colour_manual(values = stats::setNames(cols, traits),
                                   labels = labs, name = NULL)
  } else {
    if (lambda && is.null(subtitle)) {
      # Plotmath, because the default PDF device has no Greek letters in text.
      subtitle <- bquote(lambda == .(sprintf("%.2f", lam)) * ", " *
                           .(format(nrow(data), big.mark = ",")) * " markers")
    }
    sig <- if (is.null(threshold)) FALSE else pts$P < threshold
    p <- p + .point_geom(interactive, hover, data = pts[!sig, ],
                         colour = color, size = point_size)
    if (any(sig)) {
      p <- p + .point_geom(interactive, hover, data = pts[sig, ],
                           colour = significant_color, size = point_size * 1.15)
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
  if (multi) {
    p <- p + ggplot2::theme(
      legend.position = "inside", legend.position.inside = c(0.02, 0.98),
      legend.justification = c(0, 1)
    )
  }
  .as_girafe(p, interactive, width_svg = 5.5, height_svg = 5.5)
}
