#' A clean theme for gwasplot figures
#'
#' White background, no grid, light axis lines, and a bold left-aligned title
#' over a grey subtitle. Used by default in the linear plots; add or override it
#' like any ggplot2 theme.
#'
#' @param base_size Base font size, passed to [ggplot2::theme_classic()].
#' @param base_family Base font family. Defaults to the option
#'   `gwasplot.family`, so `options(gwasplot.family = "Roboto Condensed")`
#'   sets the font of every gwasplot figure, including point labels.
#'
#' @return A ggplot2 theme object.
#' @export
#'
#' @examples
#' library(ggplot2)
#' ggplot(mtcars, aes(wt, mpg)) + geom_point() + theme_gwasplot()
theme_gwasplot <- function(base_size = 12,
                           base_family = getOption("gwasplot.family", "")) {
  pal <- .gwasplot_pal
  axis_line <- ggplot2::element_line(linewidth = 0.35, colour = pal$line)
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = pal$ink),
      axis.line = axis_line,
      axis.line.y.right = ggplot2::element_blank(),
      axis.ticks = axis_line,
      axis.ticks.x = ggplot2::element_blank(),
      axis.ticks.y.right = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(colour = pal$muted),
      axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 8)),
      axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 8)),
      plot.title = ggplot2::element_text(
        face = "bold", size = ggplot2::rel(1.4),
        margin = ggplot2::margin(b = 5)
      ),
      plot.subtitle = ggplot2::element_text(
        colour = pal$muted, margin = ggplot2::margin(b = 12)
      ),
      plot.caption = ggplot2::element_text(
        colour = pal$muted, hjust = 0, margin = ggplot2::margin(t = 12)
      ),
      plot.title.position = "plot",
      plot.caption.position = "plot",
      plot.margin = ggplot2::margin(14, 14, 10, 12),
      legend.position = "none"
    )
}
