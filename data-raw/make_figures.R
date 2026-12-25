# Renders the README figures into man/figures/.
# Run from the package root: Rscript data-raw/make_figures.R
devtools::load_all(quiet = TRUE)
library(ggplot2)

save_fig <- function(name, plot, width, height) {
  ggsave(file.path("man/figures", paste0(name, ".png")), plot,
         width = width, height = height, dpi = 200, bg = "white",
         device = ragg::agg_png)
}

six <- highlight_top(genes = c("FTO", "MC4R", "TMEM18", "GNPDA2", "SEC16B",
                               "TFAP2B"))
source_bmi <- "Data: GIANT, Locke et al. 2015 (GWAS Catalog GCST002783), thinned."

save_fig("manhattan", width = 11, height = 5.4, gwas_manhattan(
  gwas_bmi, highlight = six, label_by = "both",
  title = "Dozens of loci are linked to body mass index, and FTO towers over them",
  subtitle = "Each dot is one SNP. Coloured dots pass the dashed line; ringed dots lead their locus."
) + labs(caption = source_bmi))

save_fig("manhattan-quick", gwas_manhattan(gwas_bmi), 11, 4.2)

save_fig("chromosome", width = 8.5, height = 4.6, gwas_chromosome(
  gwas_bmi, chr = 16, xlim = c(53.2e6, 54.4e6), label_by = "both",
  highlight = highlight_top(genes = "FTO"),
  title = "The FTO signal is one narrow block",
  subtitle = "Chromosome 16, 53.2\u201354.4 Mb (GRCh38)"
) + labs(caption = source_bmi))

save_fig("circular-single", width = 7.5, height = 7.8, gwas_circular(
  gwas_bmi, ymax = 60, highlight = six,
  title = "The same study around a circle",
  subtitle = "Scale capped at 60; the triangle marks FTO, which lies beyond it"
) + labs(caption = source_bmi))

save_fig("circular-multi", width = 8, height = 7.4, gwas_circular(
  gwas_multi, highlight = highlight_top(top_n = 1, by = "trait"),
  title = "Three traits, one genome",
  subtitle = "Simulated data. The strongest locus per trait is named"
))

table <- gwas_table(gwas_bmi, highlight = highlight_top(top_n = 8),
                    title = "Eight strongest loci for body mass index",
                    subtitle = "One lead SNP per 500 kb")
gt::gtsave(table, "man/figures/table.png", zoom = 2, expand = 8)
