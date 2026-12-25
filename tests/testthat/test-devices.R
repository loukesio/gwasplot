# The default pdf() device cannot draw characters outside Latin-1 on Linux and
# Windows, although macOS can. Check the text itself, so any machine catches it.
drawn_text <- function(grob) {
  own <- if (is.character(grob$label)) grob$label
  kids <- c(grob$children, grob$grobs)
  c(own, unlist(lapply(kids, drawn_text)))
}

test_that("static plots draw only text that every device supports", {
  skip_if_not_installed("patchwork")
  hl <- highlight_top(top_n = 2)
  plots <- list(
    ggplot2::ggplotGrob(gwas_manhattan(gwas_example, highlight = hl)),
    ggplot2::ggplotGrob(gwas_manhattan(gwas_bmi, known = bmi_known)),
    ggplot2::ggplotGrob(gwas_qq(gwas_example)),
    ggplot2::ggplotGrob(gwas_qq(gwas_multi)),
    ggplot2::ggplotGrob(gwas_qq(qq_examples, panels = TRUE)),
    ggplot2::ggplotGrob(gwas_circular(gwas_multi, highlight = hl)),
    ggplot2::ggplotGrob(gwas_genes(fto_locus$genes)),
    ggplot2::ggplotGrob(gwas_ideogram(16, mark = c(53.7e6, 53.9e6))),
    patchwork::patchworkGrob(gwas_zoom(gwas_bmi, 2)),
    patchwork::patchworkGrob(gwas_locus(
      fto_locus$gwas, 16, c(53.7e6, 53.85e6), genes = fto_locus$genes,
      ld = fto_locus$ld, max_snps = 200))
  )
  for (g in plots) {
    txt <- drawn_text(g)
    expect_gt(length(txt), 0)
    expect_false(anyNA(iconv(txt, "UTF-8", "latin1")))
  }
})
