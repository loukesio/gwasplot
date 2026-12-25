# Records the interactive plots as GIFs for the README: a real (headless) Chrome
# opens the widget and the mouse moves over it.
# Run from the package root: Rscript data-raw/make_gifs.R
# Needs chromote, ggiraph, htmlwidgets, scattermore and the ffmpeg program.
devtools::load_all(quiet = TRUE)

# `stops`: SNP ids (or gene names in a gene track) to visit in order.
record <- function(widget, stops, file, width, height, hold = 14, glide = 9,
                   fps = 10) {
  dir <- tempfile("gif")
  dir.create(dir)
  page <- file.path(dir, "widget.html")
  widget$sizingPolicy$browser$padding <- 0
  widget$sizingPolicy$browser$fill <- TRUE
  htmlwidgets::saveWidget(widget, page, selfcontained = FALSE)

  b <- chromote::ChromoteSession$new(width = width, height = height)
  on.exit(b$close())
  b$Page$navigate(paste0("file://", page))
  js <- function(code) b$Runtime$evaluate(code, returnByValue = TRUE)$result$value
  for (i in 1:60) {
    Sys.sleep(0.5)
    if (isTRUE(js("document.querySelectorAll('svg [data-id]').length > 0"))) break
  }
  Sys.sleep(1)
  # Fit the window to the plot, and film at double sharpness.
  height <- ceiling(js("document.querySelector('svg').getBoundingClientRect().bottom")) + 6
  b$Emulation$setDeviceMetricsOverride(width = width, height = height,
                                       deviceScaleFactor = 2, mobile = FALSE)
  # Headless Chrome shows no pointer, so draw one where the mouse is.
  js("(() => { const c = document.createElement('div'); c.id = 'ptr';
      c.style.cssText = 'position:fixed;z-index:99999;pointer-events:none;left:0;top:0';
      c.innerHTML = '<svg width=22 height=28 viewBox=\"0 0 22 28\"><path d=\"M2 2 L2 22 L7.5 17 L11 25.5 L15 24 L11.5 15.5 L19 15.5 Z\" fill=\"#25232A\" stroke=\"white\" stroke-width=\"1.6\"/></svg>';
      document.body.appendChild(c); document.body.style.background = 'white'; })()")

  where <- function(id) {
    out <- js(sprintf(
      "(() => { const e = [...document.querySelectorAll('svg [data-id=\"%s\"]')]
         .filter(x => x.tagName !== 'line').pop(); if (!e) return null;
         const r = e.getBoundingClientRect();
         return [r.x + r.width / 2, r.y + r.height / 2].join(','); })()", id))
    if (is.null(out)) stop("Not in the plot: ", id)
    as.numeric(strsplit(out, ",")[[1]])
  }
  n <- 0
  shoot <- function() {
    n <<- n + 1
    png <- b$Page$captureScreenshot(format = "png")$data
    writeBin(jsonlite::base64_dec(png), file.path(dir, sprintf("f%04d.png", n)))
  }
  move <- function(xy) {
    b$Input$dispatchMouseEvent(type = "mouseMoved", x = xy[1], y = xy[2])
    js(sprintf("document.getElementById('ptr').style.transform = 'translate(%fpx,%fpx)'",
               xy[1] - 2, xy[2] - 2))
  }
  at <- c(width * 0.5, height * 0.97)
  move(at)
  for (i in 1:5) shoot()
  for (id in stops) {
    to <- where(id)
    for (s in seq_len(glide) / glide) {
      ease <- s * s * (3 - 2 * s)
      move(at + (to - at) * ease)
      shoot()
    }
    at <- to
    # A hand is never perfectly still; tiny moves until the plot has answered.
    lit <- 0
    for (try in 1:20) {
      move(to + c(try %% 2, 0))
      Sys.sleep(0.15)
      lit <- js(sprintf(
        "[...document.querySelectorAll('svg [data-id=\"%s\"]')].filter(x => /hover/.test(x.getAttribute('class') || '')).length", id))
      if (lit > 0) break
    }
    if (lit == 0) stop("No hover at ", id)
    message(sprintf("%s: %d element(s) lit after %d move(s)", id, lit, try))
    Sys.sleep(0.3)
    for (i in seq_len(hold)) shoot()
  }
  # One palette for the whole film, no dithering: flat colours stay clean.
  status <- system2("ffmpeg", c(
    "-y", "-loglevel", "error", "-framerate", fps, "-i",
    shQuote(file.path(dir, "f%04d.png")), "-vf",
    shQuote(paste0("split[a][b];",
                   "[a]palettegen=stats_mode=full[p];",
                   "[b][p]paletteuse=dither=none:diff_mode=rectangle")),
    shQuote(file)))
  if (status != 0) stop("ffmpeg failed.")
  message(sprintf("%s: %d frames, %.1f MB", file, n, file.size(file) / 1e6))
}

lead <- function(gene) gwas_bmi$SNP[match(gene, gwas_bmi$gene)]
which <- commandArgs(trailingOnly = TRUE)
if (!length(which) || "manhattan" %in% which) {
  p <- gwas_manhattan(
    gwas_bmi, ymax = 65, big_data = TRUE, interactive = TRUE,
    highlight = highlight_top(genes = c("FTO", "MC4R", "TMEM18", "GNPDA2"))
  )
  record(p, lead(c("TMEM18", "GNPDA2", "FTO", "MC4R")),
         "man/figures/interactive-manhattan.gif", 760, 560)
}
if (!length(which) || "locus" %in% which) {
  p <- gwas_locus(
    fto_locus$gwas, chr = 16, xlim = c(53.74e6, 53.84e6), genes = fto_locus$genes,
    ld = fto_locus$ld, highlight_genes = "FTO", max_snps = 60, interactive = TRUE
  )
  # Visit SNPs that are also in the LD triangle: the lead, a close friend of it,
  # and one that is unrelated.
  html <- p$x$html
  line <- regmatches(html, gregexpr("<line [^>]*data-id=['\"]rs[0-9]+", html))[[1]]
  r2 <- fto_locus$ld["rs1421085", ][unique(sub(".*data-id=['\"]", "", line))]
  pos <- fto_locus$gwas$POS[match(names(r2), fto_locus$gwas$SNP)]
  friend <- names(which.max(ifelse(pos > 53.785e6 & r2 > 0.8, pos, NA)))
  stranger <- names(which.max(ifelse(r2 < 0.05 & pos < 53.83e6, pos, NA)))
  record(p, c("rs1421085", friend, stranger),
         "man/figures/interactive-locus.gif", 760, 900)
}
