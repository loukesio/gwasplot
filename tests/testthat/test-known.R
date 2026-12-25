d <- data.frame(
  SNP = paste0("rs", 1:6), CHR = c(1, 1, 1, 1, 2, 3),
  POS = c(1e6, 1.45e6, 1.6e6, 9e6, 1e6, 1e6),
  P = c(1e-50, 1e-30, 1e-10, 1e-12, 1e-9, 0.5)
)
known <- data.frame(chrom = "chr1", bp = 0.9e6, marker = "old")

test_that("loci are known only near a listed variant on the same chromosome", {
  k <- gwas_known(d, known)
  expect_equal(k$SNP, c("rs1", "rs4", "rs3", "rs5"))
  expect_equal(k$status, c("known", "novel", "novel", "novel"))
  expect_equal(k$distance[1], 1e5)
  expect_true(is.na(k$known_snp[4]))
})

test_that("a shoulder SNP belongs to its strong lead, not to a nearer weak one", {
  v <- validate_gwas(d)
  leads <- gwasplot:::.known_leads(v, known, 5e5, 5e-8)
  # rs2 is 450 kb from rs1 (known) but only 150 kb from rs3 (novel).
  expect_equal(gwasplot:::.marker_status(v, leads, 5e5, 5e-8),
               c("known", "known", "novel", "novel", "novel", NA))
})

test_that("known accepts SNP ids and rejects unusable input", {
  expect_equal(gwas_known(d, "rs4")$status[2], "known")
  expect_message(gwas_known(d, c("rs4", "rs999")), "1 of 2")
  expect_error(gwas_known(d, "rs999"), "None of the")
  expect_error(gwas_known(d, 5), "data frame")
  expect_error(gwas_manhattan(d, known = known, threshold = NULL), "threshold")
  expect_true(all(gwas_known(d, known[0, ])$status == "novel"))
})

test_that("known plots render, also without hits or in other modes", {
  hl <- highlight_top(top_n = 1, by = "status")
  null <- transform(d, P = 0.5)
  for (p in list(gwas_manhattan(d, known = known, highlight = hl),
                 gwas_manhattan(d, known = known, highlight = highlight_top(snps = "rs6")),
                 gwas_manhattan(null, known = known, highlight = 2),
                 gwas_manhattan(d, known = known, lead_window = NULL))) {
    expect_no_error(ggplot2::ggplotGrob(p))
  }
  skip_if_not_installed("ggiraph")
  g <- gwas_manhattan(d, known = known, highlight = hl, interactive = TRUE)
  expect_match(g$x$html, "Locus: known")
})

test_that("the bundled data gives 29 known and 59 novel loci", {
  expect_equal(nrow(bmi_known), 32)
  expect_equal(as.vector(table(gwas_known(gwas_bmi, bmi_known)$status)), c(29, 59))
})
