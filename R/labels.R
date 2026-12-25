# Shared label layer for highlighted markers. Uses ggrepel when available
# (non-overlapping, with leader lines), otherwise a plain overlap-checked
# geom_text. `xcol`/`ycol` name the position columns and `hits` must carry a
# `.label` column. `nudge_y` lifts labels clear of the tower they name;
# a thin white halo keeps them readable over points.
.repel_labels <- function(hits, xcol, ycol, nudge_x = 0, nudge_y = 0,
                          clear = 0.25, box = NULL) {
  mapping <- ggplot2::aes(x = .data[[xcol]], y = .data[[ycol]],
                          label = .data$.label)
  family <- getOption("gwasplot.family", "")
  if (!is.null(box)) return(.boxed_labels(hits, mapping, box, family, nudge_y))
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    ggrepel::geom_text_repel(
      data = hits, mapping,
      colour = .gwasplot_pal$ink, size = 3.5, lineheight = 0.92,
      family = family, nudge_x = nudge_x, nudge_y = nudge_y,
      bg.color = "white", bg.r = 0.12,
      min.segment.length = 0, max.overlaps = Inf,
      segment.colour = .gwasplot_pal$muted, segment.size = 0.3,
      box.padding = 0.4, point.padding = clear, seed = 2
    )
  } else {
    ggplot2::geom_text(
      data = hits, mapping,
      colour = .gwasplot_pal$ink, size = 3.5, lineheight = 0.92,
      family = family, vjust = -0.6, check_overlap = TRUE
    )
  }
}

# Boxed labels for known and novel loci. `box` holds one colour per label,
# named by status: novel labels are filled, known ones only outlined. Highlighted
# markers without a status (below the line) get a grey outline.
.boxed_labels <- function(hits, mapping, box, family, nudge_y) {
  novel <- !is.na(names(box)) & names(box) == "novel"
  col <- ifelse(is.na(box), .gwasplot_pal$muted, unname(box))
  text <- ifelse(novel, "white", col)
  fill <- ifelse(novel, col, "white")
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    ggrepel::geom_label_repel(
      data = hits, mapping, colour = text, fill = fill, size = 3.3,
      lineheight = 0.92, family = family, nudge_y = nudge_y,
      label.r = 0.2, label.padding = 0.22, label.size = 0.35,
      min.segment.length = 0, max.overlaps = Inf,
      segment.colour = .gwasplot_pal$muted, segment.size = 0.3,
      box.padding = 0.4, point.padding = 0.25, seed = 2
    )
  } else {
    ggplot2::geom_label(data = hits, mapping, colour = text, fill = fill,
                        size = 3.3, lineheight = 0.92, family = family,
                        nudge_y = nudge_y)
  }
}
