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

save_fig("known", width = 11, height = 5.8, gwas_manhattan(
  gwas_bmi, known = bmi_known, highlight = highlight_top(top_n = 4, by = "status"),
  title = "The 2015 study found the strong loci again, and many weaker new ones",
  subtitle = "Known: within 500 kb of a locus from the 2010 study. The four strongest of each kind are named."
) + labs(caption = "Data: Locke et al. 2015, thinned; known loci from Speliotes et al. 2010 (GWAS Catalog GCST000830)."))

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

save_fig("locus", width = 9, height = 10.4, gwas_locus(
  fto_locus$gwas, chr = 16, xlim = c(53.69e6, 53.91e6),
  genes = fto_locus$genes, ld = fto_locus$ld, genome = gwas_bmi, bands = hg38_bands,
  highlight_genes = "FTO", label_by = "both",
  title = "The FTO signal follows one block of linked SNPs",
  subtitle = "Body mass index. SNPs are coloured by their LD with rs1421085"
) + patchwork::plot_annotation(
  caption = paste("Data: Locke et al. 2015; LD from 503 European samples,",
                  "1000 Genomes; genes from Ensembl.")
))

save_fig("genes", width = 8.5, height = 2.1,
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
  save_fig("qq", width = 5.6, height = 5.8, gwas_qq(
    bmi, title = "Far more strong signals than chance predicts"
  ) + labs(caption = "Data: GIANT, Locke et al. 2015, all autosomal SNPs"))
}

table <- gwas_table(gwas_bmi, highlight = highlight_top(top_n = 8),
                    title = "Eight strongest loci for body mass index",
                    subtitle = "One lead SNP per 500 kb")
gt::gtsave(table, "man/figures/table.png", zoom = 2, expand = 8)

# Threads from peaks to zooms; needs a ggweave version with draw_canvas(margin =)
if (requireNamespace("ggweave", quietly = TRUE) &&
    "margin" %in% names(formals(ggweave::draw_canvas))) {
  genes <- c("TMEM18", "FTO", "MC4R")
  peaks <- highlight_top(genes = genes)
  zoom <- function(g) {
    snp <- gwas_bmi[match(g, gwas_bmi$gene), ]
    gwas_chromosome(gwas_bmi, snp$CHR, xlim = snp$POS + c(-4e5, 4e5),
                    highlight = highlight_top(genes = g), label = FALSE, title = g)
  }
  fig <- ggweave::canvas("AAA\nBCD", heights = c(1.15, 1), gap = 0.05)
  fig <- ggweave::place(fig, "A", gwas_manhattan(gwas_bmi, highlight = peaks),
                        anchors = gwas_anchors(gwas_bmi, peaks, id = "gene"))
  for (i in 1:3) {
    slot <- c("B", "C", "D")[i]
    fig <- ggweave::place(fig, slot, zoom(genes[i]), anchors = gwas_anchors(
      gwas_bmi, highlight_top(genes = genes[i]), "chromosome", id = "gene"))
    fig <- ggweave::connect(fig, "A", slot, colour = "#013D5A", curvature = 0.12,
                            lwd = 1.3)
  }
  ggweave::draw_canvas(fig, "man/figures/weave.png", dev_w = 11, dev_h = 7.5,
                       dpi = 200, margin = 0.02)
}
