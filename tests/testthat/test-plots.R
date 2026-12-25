test_that("gwas_manhattan returns a ggplot with expected layers", {
  data(gwas_example)
  p <- gwas_manhattan(gwas_example)
  expect_s3_class(p, "ggplot")
  # points + suggestive line + genome-wide line
  expect_gte(length(p$layers), 3)
})

test_that("gwas_manhattan accepts raw (unvalidated) input", {
  df <- data.frame(
    marker = paste0("rs", 1:50),
    chrom  = rep(1:2, each = 25),
    bp     = c(1:25, 1:25) * 1000,
    pvalue = runif(50)
  )
  expect_s3_class(gwas_manhattan(df), "ggplot")
})

test_that("highlight adds highlight + label layers", {
  data(gwas_example)
  p0 <- gwas_manhattan(gwas_example, highlight = NULL)
  p1 <- gwas_manhattan(gwas_example, highlight = highlight_top(top_n = 5))
  expect_gt(length(p1$layers), length(p0$layers))
})

test_that("highlight numeric shorthand equals top_n", {
  data(gwas_example)
  p1 <- gwas_manhattan(gwas_example, highlight = 5)
  p2 <- gwas_manhattan(gwas_example, highlight = highlight_top(top_n = 5))
  expect_equal(length(p1$layers), length(p2$layers))
})

test_that("gwas_chromosome subsets to one chromosome", {
  data(gwas_example)
  p <- gwas_chromosome(gwas_example, chr = 1)
  expect_s3_class(p, "ggplot")
  expect_true(all(as.character(p$data$CHR) == "1"))
})

test_that("gwas_chromosome errors on an absent chromosome", {
  data(gwas_example)
  expect_error(gwas_chromosome(gwas_example, chr = 999), "not found")
})

test_that("gwas_chromosome respects a base-pair window", {
  data(gwas_example)
  rng <- range(gwas_example$POS[gwas_example$CHR == "1"])
  mid <- mean(rng)
  p <- gwas_chromosome(gwas_example, chr = 1, xlim = c(rng[1], mid))
  expect_true(max(p$data$POS) <= mid)
})

test_that("highlight_top validates its input", {
  expect_error(highlight_top(), "at least one")
  expect_s3_class(highlight_top(top_n = 3), "gwas_highlight")
})

test_that(".select_top with by = 'CHR' picks one lead per chromosome", {
  data(gwas_example)
  v <- validate_gwas(gwas_example)
  sel <- gwasplot:::.select_top(v, top_n = 1, by = "CHR")
  expect_equal(nrow(sel), nlevels(droplevels(v$CHR)))
})

test_that("ymax cuts the axis, keeps every marker and labels the real value", {
  n_points <- function(p) nrow(ggplot2::layer_data(p, 1))
  full <- gwas_manhattan(gwas_bmi)
  hl <- highlight_top(genes = c("FTO", "TMEM18"))
  cut <- gwas_manhattan(gwas_bmi, ymax = 60, highlight = hl)
  over <- sum(-log10(gwas_bmi$P) > 60)
  expect_equal(n_points(cut) + over, n_points(full))
  expect_equal(nrow(ggplot2::layer_data(cut, 2)), over)
  expect_lte(max(ggplot2::layer_data(cut, 2)$y), 60)
  text <- Filter(function(l) inherits(l$geom, "GeomTextRepel"), cut$layers)
  skip_if(length(text) == 0)
  expect_setequal(text[[1]]$data$.label, c("FTO (158)", "TMEM18"))
})

test_that("ymax works with known loci, no threshold, raster and widgets", {
  draw <- function(...) {
    expect_no_error(ggplot2::ggplotGrob(gwas_manhattan(gwas_bmi, ymax = 40, ...)))
  }
  draw(known = bmi_known, highlight = highlight_top(genes = "FTO"))
  draw(threshold = NULL)
  draw(significant_color = NULL)
  expect_error(gwas_manhattan(gwas_example, ymax = -1), "positive")
  if (requireNamespace("scattermore", quietly = TRUE)) draw(big_data = TRUE)
  skip_if_not_installed("ggiraph")
  expect_s3_class(gwas_manhattan(gwas_example, ymax = 9, interactive = TRUE),
                  "girafe")
})

test_that("plots of clean data give no warnings", {
  hl <- highlight_top(genes = "FTO")
  win <- c(53.7e6, 53.85e6)
  expect_no_warning({
    gwas_manhattan(gwas_bmi, highlight = hl)
    gwas_manhattan(gwas_bmi, known = bmi_known, highlight = hl, label_by = "both")
    gwas_chromosome(gwas_bmi, 16, highlight = hl)
    gwas_circular(gwas_bmi, highlight = hl)
    gwas_ideogram(16)
    gwas_genes(fto_locus$genes)
    gwas_qq(gwas_example)
  })
  skip_if_not_installed("patchwork")
  expect_no_warning(suppressMessages({
    gwas_zoom(gwas_bmi)
    gwas_locus(fto_locus$gwas, 16, win, genes = fto_locus$genes,
               ld = fto_locus$ld, bands = hg38_bands, genome = gwas_bmi)
  }))
})
