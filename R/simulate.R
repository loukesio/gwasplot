#' Simulate a GWAS summary-statistics data frame
#'
#' Generates a reproducible, tidy GWAS-style data frame with a uniform
#' background of null p-values plus a handful of injected association peaks.
#' It is used to build the package's bundled example datasets and is handy for
#' examples, tests and quickly trying out the plotting functions.
#'
#' @param n_chr Number of chromosomes.
#' @param snps_per_chr Approximate number of SNPs per chromosome. Chromosome
#'   lengths (and hence SNP counts) taper for higher-numbered chromosomes, and
#'   each peak adds up to 46 linked markers.
#' @param n_peaks Number of association peaks to inject across the genome.
#' @param traits Optional character vector of trait names. When supplied
#'   (length > 1), the returned frame gains a `trait` column with independent
#'   peaks per trait --- suitable for multi-ring circular plots.
#' @param seed Optional integer seed for reproducibility.
#'
#' @return A [tibble][tibble::tibble] with columns `SNP`, `CHR`, `POS`, `P`,
#'   `gene`, and (when `traits` has length > 1) `trait`.
#' @export
#'
#' @examples
#' head(simulate_gwas(n_chr = 5, snps_per_chr = 200, seed = 1))
simulate_gwas <- function(n_chr = 22,
                          snps_per_chr = 1000,
                          n_peaks = 8,
                          traits = NULL,
                          seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  # Chromosome lengths taper roughly like the human autosomes.
  taper <- seq(1, 0.35, length.out = n_chr)
  chr_len <- pmax(round(snps_per_chr * taper), 50)
  chr_bp <- 2.4e8 * taper

  make_one <- function() {
    chr <- rep(seq_len(n_chr), times = chr_len)
    pos <- unlist(lapply(seq_len(n_chr), function(k) {
      sort(sample.int(chr_bp[k], chr_len[k]))
    }), use.names = FALSE)
    # Null background: p-values uniform on (0, 1].
    p <- stats::runif(length(chr))

    # Each peak is a lead marker plus linked neighbours. Their signal falls
    # with distance from the lead and varies from marker to marker, as linkage
    # disequilibrium does in a real locus.
    peaks <- lapply(sample.int(length(chr), n_peaks), function(i) {
      m <- 45
      d <- c(0, stats::rexp(m, 1 / 6e4) * sample(c(-1, 1), m, TRUE))
      r2 <- c(1, exp(-abs(d[-1]) / 1.2e5) * stats::rbeta(m, 2, 1.3))
      height <- stats::runif(1, 8, 24)
      data.frame(chr = chr[i], pos = round(pos[i] + d),
                 p = 10^(-height * r2) * c(1, stats::runif(m, 0.2, 1)))
    })
    peaks <- do.call(rbind, peaks)
    peaks <- peaks[peaks$pos > 0 & peaks$pos <= chr_bp[peaks$chr], ]

    chr <- c(chr, peaks$chr)
    pos <- c(pos, peaks$pos)
    p <- pmax(c(p, peaks$p), .Machine$double.xmin)
    o <- order(chr, pos)
    chr <- chr[o]
    pos <- pos[o]

    tibble::tibble(
      SNP = paste0("rs", seq_along(chr)),
      CHR = chr,
      POS = pos,
      P   = p[o],
      # One made-up gene name per 250 kb, so neighbours share a gene.
      gene = sprintf("GENE%05d", as.integer(chr * 1000 + pos %/% 2.5e5))
    )
  }

  if (is.null(traits) || length(traits) <= 1) {
    out <- make_one()
    if (!is.null(traits)) out$trait <- traits[1]
    return(out)
  }

  parts <- lapply(traits, function(tr) {
    df <- make_one()
    df$trait <- tr
    df
  })
  do.call(rbind, parts)
}
