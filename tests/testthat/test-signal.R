peak <- data.frame(
  SNP = paste0("rs", 1:6),
  CHR = c(1, 1, 1, 1, 2, 2),
  POS = c(1e6, 1.1e6, 1.2e6, 9e6, 1e6, 5e6),
  P   = c(1e-20, 1e-30, 1e-15, 1e-10, 1e-9, 0.5),
  gene = c(NA, "A", NA, "B", "", "C")
)

layer_rows <- function(p) {
  vapply(p$layers, function(l) {
    if (is.data.frame(l$data)) nrow(l$data) else NA_integer_
  }, integer(1))
}

test_that("top_n and threshold keep one marker per locus", {
  expect_equal(gwas_top(peak, highlight_top(top_n = 3))$SNP,
               c("rs2", "rs4", "rs5"))
  expect_equal(gwas_top(peak, highlight_top(threshold = 5e-8))$SNP,
               c("rs2", "rs4", "rs5"))
  expect_equal(gwas_top(peak, highlight_top(top_n = 3, window = NULL))$SNP,
               c("rs2", "rs1", "rs3"))
})

test_that("named SNPs are never dropped by the locus window", {
  expect_setequal(gwas_top(peak, highlight_top(snps = c("rs1", "rs2")))$SNP,
                  c("rs1", "rs2"))
})

test_that("loci of different traits are kept apart", {
  two <- rbind(cbind(peak, trait = "a"), cbind(peak, trait = "b"))
  expect_equal(nrow(gwas_top(two, highlight_top(threshold = 5e-8))), 6)
})

test_that("markers above the line and locus leads get their own layers", {
  p <- gwas_manhattan(peak)
  expect_true(all(c(5L, 3L) %in% layer_rows(p)))
  expect_false(3L %in% layer_rows(gwas_manhattan(peak, lead_window = NULL)))
  expect_false(5L %in% layer_rows(gwas_manhattan(peak, significant_color = NULL)))
})

test_that("labels fall back to the SNP id", {
  expect_equal(gwasplot:::.label_text(peak[c(1, 2, 5), ], "gene"),
               c("rs1", "A", "rs5"))
  expect_equal(gwasplot:::.label_text(peak[1:2, ], "both"), c("rs1", "A\nrs2"))
  expect_equal(gwasplot:::.label_text(peak[1:2, -5], "gene"), c("rs1", "rs2"))
})

test_that("plots render without hits, thresholds or signal", {
  null <- transform(peak, P = 0.5)
  for (p in list(gwas_manhattan(null), gwas_circular(null),
                 gwas_manhattan(peak, threshold = NULL),
                 gwas_circular(peak, threshold = NULL),
                 gwas_circular(peak, significant_color = NULL, highlight = 1),
                 gwas_chromosome(peak, chr = 1, highlight = 1, label_by = "both"),
                 gwas_manhattan(peak, ylim = c(0, 12), suggestive = 1e-5))) {
    expect_no_error(ggplot2::ggplotGrob(p))
  }
})

test_that("gwas_bmi keeps all genome-wide significant SNPs and 88 loci", {
  expect_equal(sum(gwas_bmi$P < 5e-8), 2042)
  expect_equal(nrow(gwas_top(gwas_bmi, highlight_top(threshold = 5e-8))), 88)
})
