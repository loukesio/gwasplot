# --- Polar geometry helpers -------------------------------------------------
# Angles are measured clockwise from the top (12 o'clock): a point at genome
# fraction f sits at angle 2*pi*f, with x = r*sin(angle), y = r*cos(angle).

# Points along a circular arc, for drawing threshold rings / chromosome ticks.
.arc_path <- function(a1, a2, r, n = 120) {
  a <- seq(a1, a2, length.out = n)
  data.frame(x = r * sin(a), y = r * cos(a))
}

# A filled annulus sector (ring segment between radii r1 < r2 and angles
# a1 < a2), for background chromosome bands and the central ideogram.
.annulus_sector <- function(a1, a2, r1, r2, n = 60) {
  a_out <- seq(a1, a2, length.out = n)
  a_in <- rev(a_out)
  data.frame(
    x = c(r2 * sin(a_out), r1 * sin(a_in)),
    y = c(r2 * cos(a_out), r1 * cos(a_in))
  )
}

# Mix colours with white; amount 0 keeps the colour, 1 gives white.
.tint <- function(cols, amount) {
  m <- grDevices::col2rgb(cols)
  m <- m + (255 - m) * amount
  grDevices::rgb(m[1, ], m[2, ], m[3, ], maxColorValue = 255)
}

#' Compute shared circular genome coordinates
#'
#' Lays every chromosome around a circle once (shared angular axis across all
#' traits) and returns each row's angle plus, as attributes, the per-chrom
#' angular spans and centres.
#'
#' @param data A validated GWAS frame (possibly multi-trait).
#' @param gap Fraction of the genome length inserted as padding after each
#'   chromosome (also opens a seam at the top).
#' @return `data` with a `theta` column and `neg_log10_p`; attributes
#'   `"chr_ang"` (matrix of start/centre/end angles per chromosome).
#' @keywords internal
#' @noRd
.prepare_circular <- function(data, gap = 0.01, fast = FALSE) {
  data$CHR <- droplevels(data$CHR)
  chr_levels <- levels(data$CHR)

  # Genome layout uses the max position seen for each chromosome across ALL
  # traits, so every ring shares one angular axis.
  chr_max <- .group_max(data$POS, as.integer(data$CHR), length(chr_levels), fast)
  names(chr_max) <- chr_levels
  n_chr <- length(chr_levels)
  pad <- gap * sum(chr_max)
  total <- sum(chr_max) + n_chr * pad

  offsets <- c(0, cumsum(chr_max[-n_chr] + pad))
  names(offsets) <- chr_levels

  cum <- data$POS + offsets[as.character(data$CHR)]
  data$theta <- 2 * pi * (cum / total)
  data$neg_log10_p <- -log10(data$P)

  starts <- offsets
  ends <- offsets + chr_max
  chr_ang <- cbind(
    start  = 2 * pi * (starts / total),
    center = 2 * pi * ((starts + chr_max / 2) / total),
    end    = 2 * pi * (ends / total)
  )
  rownames(chr_ang) <- chr_levels
  attr(data, "chr_ang") <- chr_ang
  data
}

#' Circular (CMplot-style) plot of GWAS results, with multiple trait rings
#'
#' Draws a circular Manhattan plot: chromosomes are arranged once around the
#' circle and each trait is shown as its own concentric ring, from the outside
#' in. Genome-wide significance rings and top-marker highlighting are supported
#' per trait. This is the multi-ring analogue of [gwas_manhattan()].
#'
#' @param data A GWAS data frame (passed through [validate_gwas()]). For
#'   multiple rings it must contain a trait column, or you can bind several
#'   single-trait frames together and set `trait`.
#' @param trait Column that splits the data into rings (default `"trait"` when
#'   present, otherwise a single ring). Set `NULL` to force a single ring.
#' @param threshold Genome-wide significance p-value drawn as a ring per trait
#'   (default `5e-8`; `NULL` to omit).
#' @param highlight A [highlight_top()] spec, a single number (`top_n`), or
#'   `NULL`. Use `by = "trait"` in the spec to pick `top_n` per ring.
#' @param label Logical; label highlighted markers (default `TRUE`).
#' @param label_by Text for labels: `"gene"` (default; the SNP id where no gene
#'   is named), `"SNP"` or `"both"`.
#' @param colors Optional vector of ring colours (one per trait). With a
#'   single trait and two or more colours, they alternate by chromosome. Recycled /
#'   truncated as needed; defaults to a built-in palette.
#' @param highlight_color Colour for highlighted markers. By default they keep
#'   the colour of their ring's significant markers.
#' @param significant_color Colour for markers that pass `threshold` in a
#'   single-ring plot. With several rings, significant markers take the ring's
#'   colour and the background a pale tint of it. `NULL` turns this off.
#' @param lead_window Distance in base pairs that separates two loci; see
#'   [gwas_manhattan()].
#' @param ideogram Logical; draw a central chromosome colour band (default
#'   `TRUE`).
#' @param point_size,point_alpha Size and alpha of points.
#' @param shared_scale Logical; if `TRUE` (default) all rings share one
#'   \eqn{-\log_{10}(P)} scale so ring heights are comparable. If `FALSE` each
#'   ring is scaled to its own maximum.
#' @param ymax Optional cap on the \eqn{-\log_{10}(P)} scale of the rings.
#'   One very strong locus (for example FTO in a body-mass GWAS, at
#'   \eqn{-\log_{10}(P) \approx 158}) otherwise squeezes every other signal
#'   into the bottom of the ring. Markers above the cap are drawn at the ring
#'   edge as triangles, so they are not mistaken for values at the cap.
#' @param r_inner Innermost radius of the ring stack (0-1); the space inside is
#'   used for the ideogram and labels.
#' @param ring_gap Radial gap between adjacent rings (0-1).
#' @param interactive Logical; if `TRUE`, return an interactive `girafe`
#'   widget with per-point hover tooltips (requires \pkg{ggiraph}).
#' @param big_data Logical; enable the large-GWAS pipeline --- rasterise the
#'   rings for a static plot (all points kept, via \pkg{scattermore}) or thin
#'   to `max_points` for an interactive one. See [gwas_manhattan()].
#' @param raster Logical or `NULL`; rasterise the point layer. `NULL` lets
#'   `big_data` decide. Requires \pkg{scattermore}.
#' @param max_points Optional integer; thin to about this many points with
#'   [thin_gwas()] before plotting (all hits kept).
#' @param title,subtitle Optional title and subtitle.
#'
#' @return A [ggplot2::ggplot] object, or a [ggiraph::girafe()] htmlwidget when
#'   `interactive = TRUE`.
#' @seealso [gwas_manhattan()], [gwas_table()], [highlight_top()]
#' @export
#'
#' @examples
#' data(gwas_multi)
#' gwas_circular(gwas_multi)                                   # 3 rings
#' gwas_circular(gwas_multi, highlight = highlight_top(top_n = 1, by = "trait"))
#'
#' data(gwas_example)
#' gwas_circular(gwas_example)                                 # single ring
gwas_circular <- function(data,
                          trait = "trait",
                          threshold = 5e-8,
                          highlight = NULL,
                          label = TRUE,
                          label_by = c("gene", "SNP", "both"),
                          colors = NULL,
                          highlight_color = NULL,
                          ideogram = TRUE,
                          point_size = NULL,
                          point_alpha = 1,
                          shared_scale = TRUE,
                          ymax = NULL,
                          r_inner = 0.38,
                          ring_gap = 0.035,
                          interactive = FALSE,
                          big_data = FALSE,
                          raster = NULL,
                          max_points = NULL,
                          title = NULL,
                          subtitle = NULL,
                          significant_color = "#B4405F",
                          lead_window = 5e5) {
  data <- validate_gwas(data)
  label_by <- match.arg(label_by)

  plan <- .resolve_bigdata(big_data, raster, max_points, interactive)
  if (!is.null(plan$max_points)) {
    data <- .thin_validated(data, max_points = plan$max_points)
  }

  # Resolve the ring/trait grouping.
  if (!is.null(trait) && trait %in% names(data)) {
    data$.trait <- as.character(data[[trait]])
    traits <- unique(data$.trait)
  } else {
    data$.trait <- "trait"
    traits <- "trait"
  }
  n_ring <- length(traits)
  if (n_ring > 6) {
    warning(sprintf(
      "gwas_circular(): %d rings requested; more than ~6 becomes hard to read.",
      n_ring), call. = FALSE)
  }

  prepped <- .prepare_circular(data, fast = plan$fast)
  chr_ang <- attr(prepped, "chr_ang")
  n_chr <- nrow(chr_ang)

  # Ring radial geometry (outermost ring = first trait).
  r_outer <- 1
  avail <- r_outer - r_inner
  ring_h <- (avail - (n_ring - 1) * ring_gap) / n_ring
  ring_geo <- lapply(seq_len(n_ring), function(k) {
    outer <- r_outer - (k - 1) * (ring_h + ring_gap)
    list(trait = traits[k], inner = outer - ring_h, outer = outer)
  })
  names(ring_geo) <- traits

  # -log10(P) scaling per ring.
  thr_y <- if (!is.null(threshold)) -log10(threshold) else NA_real_
  ring_max <- if (shared_scale) {
    m <- max(prepped$neg_log10_p, thr_y, na.rm = TRUE)
    stats::setNames(rep(m, n_ring), traits)
  } else {
    vapply(traits, function(tr) {
      max(prepped$neg_log10_p[prepped$.trait == tr], thr_y, na.rm = TRUE)
    }, numeric(1))
  }
  ring_max <- ring_max * 1.05
  if (!is.null(ymax)) {
    stopifnot(is.numeric(ymax), length(ymax) == 1L, ymax > 0)
    ring_max[] <- ymax
  }
  prepped$.capped <- prepped$neg_log10_p > ring_max[prepped$.trait]

  # Per-row radius from its ring band.
  inner_v <- vapply(ring_geo, function(g) g$inner, numeric(1))[prepped$.trait]
  h_v <- ring_h
  frac <- prepped$neg_log10_p / ring_max[prepped$.trait]
  prepped$r <- inner_v + pmin(frac, 1) * h_v
  prepped$x <- prepped$r * sin(prepped$theta)
  prepped$y <- prepped$r * cos(prepped$theta)
  if (plan$highlight_interactive) prepped$.tooltip <- .tooltip_text(prepped)
  point_size <- .auto_size(nrow(prepped), point_size)

  # Colours. The background is quiet and the signal carries the colour: two
  # greys by chromosome for a single ring, a pale tint of the ring's own colour
  # for several. Keys are "bg..." for background and the trait for signal.
  show_sig <- !is.null(threshold) && !is.null(significant_color)
  if (n_ring == 1L) {
    band <- colors %||% .gwasplot_pal$band
    chr_i <- match(as.character(prepped$CHR), rownames(chr_ang))
    prepped$.col <- paste0("bg", (chr_i - 1L) %% length(band) + 1L)
    cols <- c(
      stats::setNames(band, paste0("bg", seq_along(band))),
      stats::setNames(significant_color %||% .gwasplot_pal$accent, traits)
    )
  } else {
    pal <- colors %||% c("#B4405F", "#013D5A", "#B26A00", "#2E8C8C",
                         "#6B5790", "#68656C")
    sig_cols <- stats::setNames(rep(pal, length.out = n_ring), traits)
    bg_cols <- if (show_sig) .tint(sig_cols, 0.6) else sig_cols
    names(bg_cols) <- paste0("bg", traits)
    prepped$.col <- paste0("bg", prepped$.trait)
    cols <- c(bg_cols, sig_cols)
  }

  # --- Build the plot -------------------------------------------------------
  p <- ggplot2::ggplot()

  # Alternating chromosome background bands spanning the ring stack.
  band_lo <- r_inner
  band_hi <- r_outer + 0.005
  for (i in seq_len(n_chr)) {
    if (i %% 2L == 1L) next
    poly <- .annulus_sector(chr_ang[i, "start"], chr_ang[i, "end"],
                            band_lo, band_hi)
    p <- p + ggplot2::geom_polygon(
      data = poly, ggplot2::aes(x = .data$x, y = .data$y),
      fill = "#F6F5F4", colour = NA
    )
  }

  # Threshold ring(s).
  if (!is.null(threshold)) {
    for (k in seq_len(n_ring)) {
      g <- ring_geo[[k]]
      r_thr <- g$inner + pmin(thr_y / ring_max[traits[k]], 1) * ring_h
      arc <- .arc_path(0, 2 * pi, r_thr)
      p <- p + ggplot2::geom_path(
        data = arc, ggplot2::aes(x = .data$x, y = .data$y),
        colour = .gwasplot_pal$muted, linetype = "dashed",
        linewidth = 0.35
      )
    }
  }

  # Background points, then the markers above the line, then locus leads.
  point_aes <- ggplot2::aes(x = .data$x, y = .data$y, colour = .data$.col,
                            tooltip = .data$.tooltip, data_id = .data$SNP)
  sig_aes <- point_aes
  sig_aes$colour <- ggplot2::aes(colour = .data$.trait)$colour
  lead_aes <- ggplot2::aes(x = .data$x, y = .data$y, fill = .data$.trait,
                           shape = .data$.capped,
                           tooltip = .data$.tooltip, data_id = .data$SNP)
  p <- p + .point_geom(
    plan$base_interactive, point_aes, data = prepped,
    size = point_size, alpha = point_alpha, raster = plan$base_raster,
    pixels = c(2200, 2200), show.legend = FALSE
  )
  big <- .lead_size(point_size)
  leads <- prepped[0, , drop = FALSE]
  if (show_sig) {
    sig <- prepped[prepped$P < threshold, , drop = FALSE]
    leads <- .lead_markers(prepped, threshold, lead_window)
    if (nrow(sig) > 0) {
      p <- p + .point_geom(plan$highlight_interactive, sig_aes, data = sig,
                           size = point_size * 1.25, show.legend = FALSE)
    }
    if (nrow(leads) > 0) {
      p <- p + .point_geom(plan$highlight_interactive, lead_aes, data = leads,
                           colour = "white", size = big, stroke = 0.35,
                           show.legend = FALSE)
    }
  }
  if (n_ring > 1L) {
    # An empty layer that carries the legend: one full-colour dot per ring.
    key <- data.frame(x = NA_real_, y = NA_real_,
                      .trait = factor(traits, levels = traits))
    p <- p + ggplot2::geom_point(
      data = key, ggplot2::aes(x = .data$x, y = .data$y,
                               colour = .data$.trait),
      size = 3, na.rm = TRUE
    )
  }
  p <- p +
    ggplot2::scale_colour_manual(values = cols, breaks = traits,
                                 name = NULL) +
    ggplot2::scale_fill_manual(values = cols, guide = "none") +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 24),
                                guide = "none")

  # Central chromosome ideogram band.
  if (isTRUE(ideogram)) {
    ideo_lo <- max(r_inner - 0.12, 0.12)
    ideo_hi <- r_inner - 0.02
    chr_fill <- rep(.tint(.gwasplot_pal$band, 0.45), length.out = n_chr)
    for (i in seq_len(n_chr)) {
      poly <- .annulus_sector(chr_ang[i, "start"], chr_ang[i, "end"],
                              ideo_lo, ideo_hi)
      p <- p + ggplot2::geom_polygon(
        data = poly, ggplot2::aes(x = .data$x, y = .data$y),
        fill = chr_fill[i], colour = "white", linewidth = 0.2
      )
    }
  }

  # Chromosome labels just outside the outer ring.
  lab_r <- r_outer + 0.07
  chr_lab <- data.frame(
    x = lab_r * sin(chr_ang[, "center"]),
    y = lab_r * cos(chr_ang[, "center"]),
    label = rownames(chr_ang)
  )
  p <- p + ggplot2::geom_text(
    data = chr_lab, ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
    size = 3.2, colour = .gwasplot_pal$muted,
    family = getOption("gwasplot.family", "")
  )

  # Highlighted markers + labels.
  hits <- .apply_highlight(prepped, .as_highlight(highlight))
  if (nrow(hits) > 0) {
    fixed <- list(colour = "white", size = big * 1.25, stroke = 0.4,
                  show.legend = FALSE)
    if (!is.null(highlight_color)) fixed$fill <- highlight_color
    p <- p + do.call(.point_geom, c(
      list(plan$highlight_interactive, lead_aes, data = hits), fixed
    ))
    if (isTRUE(label)) {
      hits$.label <- .label_text(hits, label_by)
      # Push labels outwards, and pass the chromosome numbers along as empty
      # labels so that ggrepel keeps clear of them.
      lab <- rbind(
        data.frame(x = hits$x, y = hits$y, .label = hits$.label,
                   dx = 0.1 * sin(hits$theta), dy = 0.1 * cos(hits$theta)),
        data.frame(x = chr_lab$x, y = chr_lab$y, .label = "", dx = 0, dy = 0)
      )
      p <- p + .repel_labels(lab, "x", "y", nudge_x = lab$dx,
                             nudge_y = lab$dy, clear = 0.45)
    }
  }

  p <- p +
    ggplot2::coord_fixed(clip = "off") +
    ggplot2::labs(title = title, subtitle = subtitle) +
    ggplot2::theme_void(base_size = 12,
                        base_family = getOption("gwasplot.family", "")) +
    ggplot2::theme(
      legend.position = if (n_ring > 1) "right" else "none",
      text = ggplot2::element_text(colour = .gwasplot_pal$ink),
      plot.title = ggplot2::element_text(face = "bold",
                                         size = ggplot2::rel(1.4)),
      plot.subtitle = ggplot2::element_text(
        colour = .gwasplot_pal$muted, margin = ggplot2::margin(t = 5)
      ),
      plot.caption = ggplot2::element_text(colour = .gwasplot_pal$muted,
                                           hjust = 0),
      plot.title.position = "plot",
      plot.caption.position = "plot",
      plot.margin = ggplot2::margin(12, 12, 12, 12)
    )

  .as_girafe(p, plan$return_girafe, width_svg = 7, height_svg = 6.5)
}
