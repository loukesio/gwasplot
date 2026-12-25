test_that("gwas_zoom gives each locus a panel, in genome order", {
  skip_if_not_installed("patchwork")
  p <- gwas_zoom(gwas_bmi, highlight_top(genes = c("MC4R", "FTO", "TMEM18")))
  expect_no_error(patchwork::patchworkGrob(p))
  slot <- p[[3]]$layers[[1]]$data
  expect_equal(slot$name, c("TMEM18", "FTO", "MC4R"))
  expect_true(all(slot$from[-1] > slot$to[-3]))

  # Wedges keep that order at both ends, so they cannot cross.
  w <- p[[2]]$data
  expect_false(is.unsorted(w$x[w$y == 1][1:3]))
  expect_equal(w$x[w$y == 0], c(slot$to, slot$from))
})

test_that("zoomed SNPs sit at the right place in their panel", {
  skip_if_not_installed("patchwork")
  p <- gwas_zoom(gwas_bmi, highlight_top(genes = "FTO"), flank = 1e5)
  slot <- p[[3]]$layers[[1]]$data
  d <- p[[3]]$layers[[4]]$data
  back <- slot$start + (d$x - slot$from) / (slot$to - slot$from) *
    (slot$end - slot$start)
  expect_equal(back, as.numeric(d$POS))
})

test_that("gwas_zoom takes a number, any flank, and reports bad input", {
  skip_if_not_installed("patchwork")
  expect_no_error(patchwork::patchworkGrob(gwas_zoom(gwas_example, 1)))
  expect_no_error(patchwork::patchworkGrob(gwas_zoom(gwas_example, 4, flank = 5e6)))
  expect_error(gwas_zoom(gwas_bmi, flank = -1), "positive")
  skip_if_not_installed("ggiraph")
  expect_s3_class(gwas_zoom(gwas_example, 2, interactive = TRUE), "girafe")
})
