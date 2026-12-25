test_that("gwas_lambda is 1 under the null and rises with inflation", {
  p <- (seq_len(1e4) - 0.5) / 1e4
  expect_equal(gwas_lambda(p), 1, tolerance = 1e-6)
  chi <- qchisq(p, 1, lower.tail = FALSE)
  expect_equal(gwas_lambda(pchisq(1.3 * chi, 1, lower.tail = FALSE)), 1.3,
               tolerance = 1e-6)
})

test_that("Q-Q ranks use all markers, and thinning only affects drawing", {
  p <- (seq_len(1e4) - 0.5) / 1e4
  q <- gwasplot:::.qq_points(data.frame(P = rev(p)), 0.95)
  expect_lt(nrow(q), 1e4)
  expect_equal(q$observed, q$expected)
  expect_true(all(q$lower <= q$expected & q$expected <= q$upper))
})

test_that("gwas_qq draws one or several traits and warns on thinned data", {
  expect_no_error(ggplot2::ggplotGrob(gwas_qq(gwas_example)))
  expect_no_error(ggplot2::ggplotGrob(gwas_qq(gwas_multi, ci = NULL)))
  expect_no_error(ggplot2::ggplotGrob(gwas_qq(gwas_example, threshold = NULL)))
  expect_warning(gwas_qq(gwas_bmi), "thinned")
})

test_that("ld_r2 is the squared correlation and handles odd columns", {
  g <- cbind(a = c(0, 1, 2, 1), b = c(2, 1, 0, 1), c = c(0, 0, 1, 1),
             fixed = 1)
  r2 <- ld_r2(g)
  expect_equal(r2["a", "b"], 1)
  expect_equal(r2["a", "c"], cor(g[, "a"], g[, "c"])^2)
  expect_true(is.na(r2["a", "fixed"]))
  expect_error(ld_r2(unname(g)), "SNP names")
})

test_that("LD cells carry the r2 of their own pair", {
  ld <- matrix(c(1, .1, .2, .1, 1, .3, .2, .3, 1), 3,
               dimnames = rep(list(c("a", "b", "c")), 2))
  # Positions run c, a, b, so the matrix must be reordered.
  d <- data.frame(SNP = c("a", "b", "c"), CHR = 1, POS = c(2e6, 3e6, 1e6), P = 0.1)
  cells <- gwas_ld(ld, d)$layers[[1]]$data
  one <- cells[!duplicated(cells$id), ]
  expect_equal(one$r2, c(.2, .3, .1))   # c-a, c-b, a-b
  expect_error(gwas_ld(ld * 2), "between 0 and 1")
  expect_error(gwas_ld(ld[, 1:2]), "square")
})

test_that("long regions are sampled, with a message, and keep the lead", {
  expect_message(gwas_ld(fto_locus$ld, max_snps = 20), "of 747")
  s <- gwasplot:::.spread(letters, 5, "k")
  expect_true("k" %in% s && length(s) <= 6 && !is.unsorted(s))
})

test_that("overlapping genes get separate rows", {
  expect_equal(gwasplot:::.gene_lanes(c(0, 1, 5), c(2, 3, 6)), c(1, 2, 1))
  expect_no_error(ggplot2::ggplotGrob(gwas_genes(
    data.frame(gene = c("A", "B"), start = c(1, 5e4), end = c(9e4, 2e5)))))
  expect_error(gwas_genes(data.frame(x = 1)), "needs the columns")
})

test_that("gwas_locus works with any combination of parts", {
  skip_if_not_installed("patchwork")
  g <- fto_locus$gwas
  w <- c(53.7e6, 53.85e6)
  n <- function(...) length(suppressMessages(gwas_locus(g, 16, w, ...))$patches$plots) + 1
  expect_equal(n(genome = gwas_example[gwas_example$CHR %in% 15:16, ],
                 genes = fto_locus$genes, ld = fto_locus$ld), 5)
  expect_no_error(patchwork::patchworkGrob(gwas_locus(g, "chr16")))
  # A window without genes, and SNPs without LD.
  expect_no_error(patchwork::patchworkGrob(gwas_locus(
    g, 16, w, genes = fto_locus$genes[fto_locus$genes$gene == "RBL2", ],
    ld = fto_locus$ld[300:360, 300:360],
    lead = colnames(fto_locus$ld)[330])))
  expect_error(gwas_locus(g, 3), "No markers")
  expect_error(gwas_locus(g, 16, w, lead = "nope"), "not in the region")
})

test_that("the new plots can be interactive", {
  skip_if_not_installed("ggiraph")
  skip_if_not_installed("patchwork")
  expect_s3_class(gwas_qq(gwas_example, interactive = TRUE), "girafe")
  expect_s3_class(gwas_genes(fto_locus$genes, interactive = TRUE), "girafe")
  g <- suppressMessages(gwas_locus(
    fto_locus$gwas, 16, c(53.7e6, 53.85e6), genes = fto_locus$genes,
    ld = fto_locus$ld, max_snps = 20, interactive = TRUE))
  expect_s3_class(g, "girafe")
  expect_match(g$x$html, "with lead")
})

test_that("qq_examples behave as the documentation says", {
  s <- split(qq_examples$P, qq_examples$trait)
  lam <- vapply(s, gwas_lambda, numeric(1))
  expect_equal(round(lam[c("Good", "In between", "Inflated", "Deflated")], 2),
               c(Good = 1, `In between` = 1.10, Inflated = 2.23, Deflated = 0.45))
  expect_equal(sum(s$Inflated < 5e-8), 3)
  expect_equal(sum(s$Deflated < 5e-8), 0)
})

test_that("gwas_qq draws one panel per trait", {
  p <- gwas_qq(qq_examples, panels = TRUE)
  b <- ggplot2::ggplot_build(p)
  expect_equal(nrow(b$layout$layout), 4)
  expect_equal(as.character(b$layout$layout$trait), unique(qq_examples$trait))
  expect_no_error(ggplot2::ggplotGrob(gwas_qq(gwas_example, panels = TRUE)))
  skip_if_not_installed("ggiraph")
  expect_s3_class(gwas_qq(gwas_multi, panels = TRUE, interactive = TRUE), "girafe")
})

test_that("ymax cuts a Q-Q plot without losing markers", {
  count <- function(p) sum(vapply(p$layers, function(l) {
    if (inherits(l$geom, "GeomPoint")) nrow(l$data) else 0L
  }, integer(1)))
  full <- gwas_qq(gwas_example)
  cut <- gwas_qq(gwas_example, ymax = 6)
  expect_equal(count(cut), count(full))
  expect_lte(max(ggplot2::layer_data(cut, length(cut$layers))$y), 6)
  expect_no_error(ggplot2::ggplotGrob(gwas_qq(gwas_multi, ymax = 6)))
  expect_no_error(ggplot2::ggplotGrob(gwas_qq(gwas_example, ymax = 6, threshold = NULL)))
  expect_error(gwas_qq(gwas_example, ymax = 0), "positive")
})
