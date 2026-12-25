#' Points for weaving plots together
#'
#' Returns where chosen markers sit in a gwasplot figure, in that figure's own
#' coordinates. Use them as `anchors` in the
#' [ggweave](https://github.com/loukesio/ggweave) package to run threads from a
#' peak to any other ggplot that shows the same marker or gene, or to add your
#' own layers at the right place.
#'
#' @param data The GWAS table given to the plot.
#' @param highlight Which markers to return; see [highlight_top()].
#' @param plot The plot the points are for: `"manhattan"` (genome-wide position)
#'   or `"chromosome"` (position in Mb, also right for [gwas_locus()] panels).
#' @param id Column to use as the shared identifier, such as `"SNP"` (default)
#'   or `"gene"`.
#'
#' @return A data frame with columns `id`, `x` and `y`.
#' @export
#'
#' @examples
#' top <- highlight_top(genes = c("FTO", "MC4R"))
#' gwas_anchors(gwas_bmi, top, id = "gene")
gwas_anchors <- function(data, highlight, plot = c("manhattan", "chromosome"),
                         id = "SNP") {
  plot <- match.arg(plot)
  data <- .prepare_manhattan(validate_gwas(data))
  hits <- .apply_highlight(data, .as_highlight(highlight))
  if (!id %in% names(hits)) {
    stop(sprintf("Column '%s' is not in `data`.", id), call. = FALSE)
  }
  data.frame(id = as.character(hits[[id]]),
             x = if (plot == "manhattan") hits$cum_pos else hits$POS / 1e6,
             y = hits$neg_log10_p)
}
