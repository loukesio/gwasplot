# Shared drawing rules for the signal above the significance line: which
# markers are significant, which one leads each locus, and how both are drawn.

# House colours: one accent for the signal, grey for everything else.
.gwasplot_pal <- list(
  band    = c("#8F8A94", "#C9C5CB"),
  accent  = "#B4405F",
  ink     = "#25232A",
  muted   = "#68656C",
  line    = "#DAD7D5",
  suggestive = "#8F8A94"
)

# One colour per trait, for rings and Q-Q lines.
.trait_pal <- c("#B4405F", "#013D5A", "#B26A00", "#2E8C8C", "#6B5790",
                "#68656C")

# Greedy distance clumping: walk the markers from smallest P upwards and keep
# one if no stronger marker already kept lies within `window` bp of it in the
# same `group` (chromosome, or trait x chromosome). Stops after `n` loci.
# Returns row indices, strongest first. Distance only; no LD is used.
.clump <- function(group, pos, p, window, n = Inf) {
  group <- as.character(group)
  keep <- integer(0)
  kept_pos <- list()
  for (i in order(p)) {
    if (length(keep) >= n) break
    g <- group[i]
    if (any(abs(kept_pos[[g]] - pos[i]) < window)) next
    keep <- c(keep, i)
    kept_pos[[g]] <- c(kept_pos[[g]], pos[i])
  }
  keep
}

# Clumping group for each row: chromosomes, kept apart by trait if present.
.clump_group <- function(data) {
  g <- as.character(data$CHR)
  if ("trait" %in% names(data)) g <- paste(data$trait, g, sep = "\r")
  g
}

# Lead marker of every locus that passes `threshold`.
.lead_markers <- function(data, threshold, window) {
  if (is.null(threshold) || is.null(window)) return(data[0, , drop = FALSE])
  sig <- data[data$P < threshold, , drop = FALSE]
  if (nrow(sig) == 0) return(sig)
  sig[.clump(.clump_group(sig), sig$POS, sig$P, window), , drop = FALSE]
}

# Default point size: smaller dots as the plot gets denser.
.auto_size <- function(n, size = NULL) {
  if (!is.null(size)) return(size)
  if (n <= 5000) 1.4 else if (n <= 5e4) 1 else if (n <= 2e5) 0.8 else 0.5
}

# Lead markers stay visible however small the background dots are.
.lead_size <- function(size) max(size * 1.9, 2.4)

# Cut the y axis at `ymax`. Markers beyond it keep their place on the genome but
# sit at the edge, flagged in `.over` so that they are drawn as triangles.
.cap_y <- function(data, ymax) {
  if (is.null(ymax)) {
    data$.over <- rep(FALSE, nrow(data))
    return(data)
  }
  if (!is.numeric(ymax) || length(ymax) != 1 || is.na(ymax) || ymax <= 0) {
    stop("`ymax` must be one positive number.", call. = FALSE)
  }
  data$.over <- data$neg_log10_p > ymax
  data$neg_log10_p <- pmin(data$neg_log10_p, ymax)
  data
}

# The `.over` flag, FALSE for data that never went through .cap_y().
.is_over <- function(data) {
  if (".over" %in% names(data)) data$.over else rep(FALSE, nrow(data))
}

# Point shapes: a triangle for markers beyond the cut, else a dot.
.dot_shape <- function(data, ring = FALSE) {
  over <- .is_over(data)
  if (ring) ifelse(over, 24, 21) else ifelse(over, 17, 19)
}

# Text for each highlighted marker. A missing gene name falls back to the SNP
# id, so a highlighted marker never goes unlabelled.
.label_text <- function(hits, label_by) {
  gene <- if ("gene" %in% names(hits)) {
    hits$gene
  } else {
    rep(NA_character_, nrow(hits))
  }
  none <- is.na(gene) | !nzchar(gene)
  switch(label_by,
         SNP  = hits$SNP,
         gene = ifelse(none, hits$SNP, gene),
         both = ifelse(none, hits$SNP, paste0(gene, "\n", hits$SNP))) |>
    .add_true_height(hits)
}

# A marker beyond the cut gets its real -log10(P) in the label.
.add_true_height <- function(text, hits) {
  over <- .is_over(hits)
  ifelse(over, sprintf("%s (%.0f)", text, -log10(hits$P)), text)
}

# Significant markers, lead markers and highlighted markers for the linear
# plots, in drawing order. `xcol` names the x column; y is neg_log10_p.
.signal_layers <- function(data, hits, xcol, threshold, lead_window,
                           significant_color, highlight_color,
                           size, interactive) {
  layers <- list()
  add <- function(d, ..., ring = TRUE) {
    if (nrow(d) == 0) return(invisible())
    if (interactive) d$.tooltip <- .tooltip_text(d)
    layers[[length(layers) + 1]] <<- .point_geom(
      interactive,
      ggplot2::aes(x = .data[[xcol]], y = .data$neg_log10_p,
                   tooltip = .data$.tooltip, data_id = .data$SNP),
      data = d, shape = .dot_shape(d, ring), ...
    )
  }
  big <- .lead_size(size)
  if (!is.null(threshold) && !is.null(significant_color)) {
    add(data[data$P < threshold, , drop = FALSE],
        colour = significant_color, size = size * 1.25, ring = FALSE)
    add(.lead_markers(data, threshold, lead_window),
        fill = significant_color, colour = "white",
        size = big, stroke = 0.35)
  }
  add(hits, fill = highlight_color, colour = "white",
      size = big * 1.25, stroke = 0.4)
  layers
}

# Suggestive and genome-wide lines. The genome-wide value is written on the
# right-hand axis by .y_scale(), so the line needs no legend.
.threshold_lines <- function(threshold, suggestive, colour) {
  hline <- function(p, col, type) {
    ggplot2::geom_hline(yintercept = -log10(p), linetype = type,
                        colour = col, linewidth = 0.4)
  }
  list(
    if (!is.null(suggestive)) {
      hline(suggestive, .gwasplot_pal$suggestive, "dotted")
    },
    if (!is.null(threshold)) hline(threshold, colour, "dashed")
  )
}

# 5e-8 -> 5 %*% 10^-8, as a plotmath expression.
.p_expression <- function(p) {
  e <- floor(log10(p))
  m <- signif(p / 10^e, 3)
  if (isTRUE(all.equal(m, 1))) bquote(10^.(e)) else bquote(.(m) %*% 10^.(e))
}

.y_scale <- function(threshold) {
  ggplot2::scale_y_continuous(
    limits = c(0, NA),   # always show the baseline; drops nothing
    expand = ggplot2::expansion(mult = c(0, 0.1)),
    sec.axis = if (is.null(threshold)) {
      ggplot2::waiver()
    } else {
      ggplot2::dup_axis(breaks = -log10(threshold),
                        labels = as.expression(.p_expression(threshold)),
                        name = NULL)
    }
  )
}
