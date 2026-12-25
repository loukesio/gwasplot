# The README says which columns each function requires. These tables hold only
# those, so the promise is checked.
test_that("every function works from its required columns alone", {
  skip_if_not_installed("patchwork")
  gwas <- as.data.frame(gwas_bmi)[c("CHR", "POS", "P")]
  known <- as.data.frame(bmi_known)[c("CHR", "POS")]
  genes <- fto_locus$genes[fto_locus$genes$type == "gene", c("gene", "start", "end")]
  bands <- data.frame(chr = 16, start = 0, end = 90338345)
  win <- c(53.7e6, 53.85e6)
  draw <- function(p) expect_no_error(ggplot2::ggplotGrob(p))

  draw(gwas_manhattan(gwas))
  draw(gwas_manhattan(gwas, known = known))
  draw(gwas_manhattan(gwas_bmi, known = c("rs1421085", "rs6567160")))
  draw(suppressWarnings(gwas_qq(gwas)))
  draw(gwas_chromosome(gwas, 16, xlim = win))
  draw(gwas_circular(gwas))
  draw(gwas_circular(gwas_multi[c("CHR", "POS", "P", "trait")]))
  draw(gwas_genes(genes))
  draw(gwas_ld(fto_locus$ld[1:20, 1:20]))
  draw(gwas_ideogram(16, bands = bands))
  expect_no_error(patchwork::patchworkGrob(gwas_zoom(gwas)))
  expect_no_error(patchwork::patchworkGrob(suppressMessages(gwas_locus(
    fto_locus$gwas[c("SNP", "CHR", "POS", "P")], 16, win, genes = genes,
    ld = fto_locus$ld, bands = bands))))
  expect_equal(nrow(gwas_top(gwas, 3)), 3)
  expect_equal(nrow(gwas_known(gwas, known)), 88)
  expect_equal(dim(ld_r2(cbind(rs1 = c(0, 1, 2, 1), rs2 = c(0, 1, 2, 2)))), c(2, 2))
})
