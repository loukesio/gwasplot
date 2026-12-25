# Renders the README figures into man/figures/.
# Run from the package root: Rscript data-raw/make_figures.R
devtools::load_all(quiet = TRUE)
library(ggplot2)

# GitHub shows images about 830 pixels wide. Drawing at 7.5 inches keeps text
# and dots large; a wider figure would be shrunk, and its text with it.
save_fig <- function(name, plot, width, height) {
  ggsave(file.path("man/figures", paste0(name, ".png")), plot,
         width = width, height = height, dpi = 250, bg = "white",
         device = ragg::agg_png)
}

five <- highlight_top(genes = c("FTO", "MC4R", "TMEM18", "GNPDA2", "TFAP2B"))
source_bmi <- "Data: GIANT, Locke et al. 2015 (GWAS Catalog GCST002783), thinned."

save_fig("manhattan", width = 7.5, height = 6.2, gwas_manhattan(
  gwas_bmi, highlight = five, ymax = 65,
  title = "Dozens of loci are linked to body mass index",
  subtitle = "Each dot is one SNP. Coloured dots pass the dashed line.\nThe axis is cut at 65; the triangle is FTO, at 158."
) + labs(caption = source_bmi))

save_fig("manhattan-quick", gwas_manhattan(gwas_bmi), 7.5, 5.1)

save_fig("known", width = 7.5, height = 6.6, gwas_manhattan(
  gwas_bmi, known = bmi_known, ymax = 65, highlight = highlight_top(
    genes = c("FTO", "MC4R", "TMEM18"),
    snps = c("rs7550711", "rs12286929", "rs12429545")),
  title = "Strong loci were known; the new ones are weaker",
  subtitle = "Known: within 500 kb of a locus from the 2010 study.\nThree of each kind are named."
) + labs(caption = "Data: Locke et al. 2015, thinned; known loci from Speliotes et al. 2010."))

save_fig("chromosome", width = 7.5, height = 5.6, gwas_chromosome(
  gwas_bmi, chr = 16, xlim = c(53.65e6, 53.95e6), label_by = "both",
  highlight = highlight_top(genes = "FTO"),
  title = "The FTO signal is one narrow block",
  subtitle = "Chromosome 16, 53.65\u201353.95 Mb (GRCh38)"
) + labs(caption = source_bmi))

save_fig("circular-single", width = 7.5, height = 7.8, gwas_circular(
  gwas_bmi, ymax = 60, highlight = five,
  title = "The same study around a circle",
  subtitle = "Scale capped at 60; the triangle marks FTO, which lies beyond it"
) + labs(caption = source_bmi))

save_fig("circular-multi", width = 8, height = 7.4, gwas_circular(
  gwas_multi, highlight = highlight_top(top_n = 1, by = "trait"),
  title = "Three traits, one genome",
  subtitle = "Simulated data. The strongest locus per trait is named"
))

save_fig("locus", width = 7.5, height = 10.9, gwas_locus(
  fto_locus$gwas, chr = 16, xlim = c(53.69e6, 53.91e6),
  genes = fto_locus$genes, ld = fto_locus$ld, genome = gwas_bmi, bands = hg38_bands,
  highlight_genes = "FTO", label_by = "both",
  title = "The FTO signal follows one block of linked SNPs",
  subtitle = "Body mass index. SNPs are coloured by their LD with rs1421085"
) + patchwork::plot_annotation(
  caption = paste("Data: Locke et al. 2015; LD from 503 European samples,",
                  "1000 Genomes; genes from Ensembl.")
))

save_fig("genes", width = 8, height = 2.1,
         gwas_genes(fto_locus$genes, highlight = "FTO"))
save_fig("ld", width = 8, height = 4.8,
         gwas_ld(fto_locus$ld, subset(fto_locus$gwas, POS > 53.69e6 & POS < 53.91e6),
                 lead = "rs1421085"))

# The Q-Q plot needs every p-value, so it reads the full study (89 MB):
# https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST002001-GCST003000/GCST002783/harmonised/25673413-GCST002783-EFO_0004340.h.tsv.gz
full <- commandArgs(trailingOnly = TRUE)[1]
if (!is.na(full)) {
  bmi <- data.table::fread(cmd = paste("gzip -dc", shQuote(full)),
                           select = c("hm_rsid", "hm_chrom", "hm_pos", "p_value"))
  bmi <- validate_gwas(as.data.frame(bmi), snp = "hm_rsid", chr = "hm_chrom",
                       pos = "hm_pos", p = "p_value")
  bmi <- bmi[bmi$CHR %in% 1:22, ]
  save_fig("big-data", gwas_manhattan(bmi, big_data = TRUE, ymax = 65), 7.5, 5.1)
  save_fig("qq", width = 5.6, height = 5.8, gwas_qq(
    bmi, title = "Far more strong signals than chance predicts"
  ) + labs(caption = "Data: GIANT, Locke et al. 2015, all autosomal SNPs"))
}

table <- gwas_table(gwas_bmi, highlight = highlight_top(top_n = 8),
                    title = "Eight strongest loci for body mass index",
                    subtitle = "One lead SNP per 500 kb")
gt::gtsave(table, "man/figures/table.png", zoom = 3, expand = 8)

save_fig("zoom", width = 7.5, height = 7.5, gwas_zoom(
  gwas_bmi, highlight_top(genes = c("TMEM18", "GNPDA2", "MC4R")), ymax = 65,
  title = "Three strong loci for body mass index, up close",
  subtitle = "Each panel shows 400 kb on either side of the lead SNP"
))

save_fig("qq-examples", width = 7.5, height = 7.9, gwas_qq(
  qq_examples, panels = TRUE, ymax = 8,
  title = "In a good study, only the tail leaves the line",
  subtitle = "Four simulated studies. Coloured SNPs pass 5e-8;\nin the inflated study all of them are false"
) + labs(caption = "Triangles lie above the cut at 8."))
