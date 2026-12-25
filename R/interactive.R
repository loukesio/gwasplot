# --- Interactivity helpers (ggiraph) ----------------------------------------
# gwasplot's plots become interactive by swapping their point layers for
# ggiraph interactive geoms and wrapping the finished ggplot in girafe().
# ggiraph is an optional (Suggests) dependency, guarded at every use.

# Build the per-point hover text shown in tooltips.
.tooltip_text <- function(df) {
  txt <- paste0("SNP: ", df$SNP)
  if ("gene" %in% names(df)) {
    named <- !is.na(df$gene) & nzchar(df$gene)
    txt[named] <- paste0("<b>", df$gene[named], "</b><br/>", txt[named])
  }
  if ("trait" %in% names(df)) txt <- paste0(txt, "<br/>Trait: ", df$trait)
  paste0(
    txt,
    "<br/>CHR: ", as.character(df$CHR),
    "<br/>POS: ", format(df$POS, big.mark = ",", scientific = FALSE,
                         trim = TRUE),
    sprintf("<br/>P: %.2e", df$P)
  )
}

# A point layer that adapts to the rendering mode:
#   * interactive = TRUE  -> ggiraph interactive geom (tooltips/hover)
#   * raster = TRUE        -> scattermore bitmap layer (millions of points)
#   * otherwise            -> a plain geom_point
# `mapping` may include the `tooltip`/`data_id` aesthetics; they are stripped
# for the non-interactive geoms. `size` is translated to scattermore's
# `pointsize` for the raster path.
# `pixels` is the raster grid (width, height). scattermore's own default,
# 512 x 512, is stretched to the panel when saved, so on a wide Manhattan plot
# each pixel became a visible horizontal dash. The grid is now sized for print
# and can be changed with options(gwasplot.raster_pixels = c(w, h)).
.point_geom <- function(interactive, mapping, ..., raster = FALSE,
                        pixels = c(3000, 1250)) {
  if (isTRUE(interactive) && requireNamespace("ggiraph", quietly = TRUE)) {
    return(ggiraph::geom_point_interactive(mapping = mapping, ...))
  }
  mapping[["tooltip"]] <- NULL
  mapping[["data_id"]] <- NULL
  if (isTRUE(raster) && requireNamespace("scattermore", quietly = TRUE)) {
    dots <- list(...)
    px <- getOption("gwasplot.raster_pixels", pixels)
    # Point size in raster pixels: scale with the grid so a dot keeps about
    # the size of its vector equivalent (ggplot2 size 1 ~ 1/360 of the width).
    size <- if (!is.null(dots$size)) dots$size else 1
    ps <- max(1, size * px[1] / 600)
    dots$size <- NULL
    return(do.call(scattermore::geom_scattermore,
                   c(list(mapping = mapping, pointsize = ps,
                          pixels = px), dots)))
  }
  ggplot2::geom_point(mapping = mapping, ...)
}

# Wrap a finished ggplot as an interactive girafe widget, or return it
# unchanged when interactive is FALSE. Warns (and falls back to static) if
# ggiraph is unavailable.
.as_girafe <- function(p, interactive, width_svg = 8, height_svg = 5.5) {
  if (!isTRUE(interactive)) return(p)
  if (!requireNamespace("ggiraph", quietly = TRUE)) {
    warning("interactive = TRUE requires the 'ggiraph' package; ",
            "returning a static plot.", call. = FALSE)
    return(p)
  }
  ggiraph::girafe(
    ggobj = p, width_svg = width_svg, height_svg = height_svg,
    options = list(
      ggiraph::opts_hover(css = "stroke:#25232A;stroke-width:1.5px;"),
      ggiraph::opts_tooltip(
        css = paste0("background:#fff;color:#25232A;padding:7px 10px;",
                     "border:1px solid #DAD7D5;",
                     "box-shadow:0 2px 6px rgba(0,0,0,.12);",
                     "border-radius:4px;font-size:14px;line-height:1.35;font-family:sans-serif;"),
        opacity = 0.95
      ),
      ggiraph::opts_zoom(min = 1, max = 6)
    )
  )
}

# Add the hover text column to a data frame.
.with_tooltip <- function(df) {
  df$.tooltip <- .tooltip_text(df)
  df
}
