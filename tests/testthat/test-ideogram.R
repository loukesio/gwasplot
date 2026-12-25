test_that("ideogram draws, marks its band and accepts bare lengths", {
  p <- gwas_ideogram("chr16", mark = c(53.69e6, 53.91e6))
  expect_no_error(ggplot2::ggplotGrob(p))
  text <- Filter(function(l) inherits(l$geom, "GeomText"), p$layers)[[1]]$data
  expect_equal(text$band[text$here], "q12.2")

  plain <- data.frame(chr = 4, start = 0, end = 250e6)
  expect_no_error(ggplot2::ggplotGrob(gwas_ideogram(4, bands = plain)))
  expect_error(gwas_ideogram("99"), "not in `bands`")
  expect_error(gwas_ideogram(1, bands = data.frame(chr = 1)), "columns")
})

test_that("every chromosome draws with every band inside the outline", {
  for (chr in unique(hg38_bands$chr)) {
    p <- gwas_ideogram(chr)
    b <- p$layers[[1]]$data
    o <- p$layers[[2]]$data
    expect_equal(range(b$x), range(o$x))
    edge <- stats::approx(o$x[o$y >= 0], o$y[o$y >= 0], abs(b$x), ties = max)$y
    expect_true(all(abs(b$y) <= edge + 1e-6))
  }
})

test_that("gwas_locus takes an ideogram with and without the genome", {
  skip_if_not_installed("patchwork")
  win <- c(53.7e6, 53.85e6)
  a <- gwas_locus(fto_locus$gwas, 16, win, bands = hg38_bands)
  b <- gwas_locus(fto_locus$gwas, 16, win, bands = hg38_bands, genome = gwas_bmi)
  expect_no_error(patchwork::patchworkGrob(a))
  expect_no_error(patchwork::patchworkGrob(b))
})

test_that("hovering a SNP reaches its line to the LD triangle", {
  skip_if_not_installed("patchwork")
  skip_if_not_installed("ggiraph")
  w <- suppressMessages(gwas_locus(
    fto_locus$gwas, 16, c(53.75e6, 53.78e6), ld = fto_locus$ld,
    lead = "rs1421085", interactive = TRUE))
  hits <- gregexpr("data-id=['\"]rs1421085['\"]", w$x$html)[[1]]
  expect_gte(sum(hits > 0), 2)
})

test_that("anchors match the coordinates drawn", {
  hl <- highlight_top(genes = c("FTO", "MC4R"))
  a <- gwas_anchors(gwas_bmi, hl, id = "gene")
  expect_setequal(a$id, c("FTO", "MC4R"))
  prep <- .prepare_manhattan(validate_gwas(gwas_bmi))
  expect_true(all(a$x %in% prep$cum_pos))
  z <- gwas_anchors(gwas_bmi, hl, "chromosome", id = "gene")
  expect_equal(z$x[z$id == "FTO"], gwas_bmi$POS[match("FTO", gwas_bmi$gene)] / 1e6)
  expect_error(gwas_anchors(gwas_bmi, hl, id = "nope"), "not in")
})
