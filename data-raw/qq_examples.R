# Builds qq_examples: four small simulated association studies whose truth is
# known. Genotypes are drawn, then every SNP is tested by linear regression.
# Run from the package root: Rscript data-raw/qq_examples.R
devtools::load_all(quiet = TRUE)
set.seed(2025)
n <- 4000L    # people
m <- 20000L   # independent SNPs

# Two populations whose allele frequencies differ slightly (Fst = 0.01).
pop <- rep(0:1, each = n / 2)
fst <- 0.01
base <- runif(m, 0.1, 0.9)
drift <- function() rbeta(m, base * (1 - fst) / fst, (1 - base) * (1 - fst) / fst)
draw <- function(f1, f2) {
  g <- matrix(0L, n, m)
  for (j in seq_len(m)) {
    g[, j] <- rbinom(n, 2, ifelse(pop == 0, f1[j], f2[j]))
  }
  g
}
# t-test of each SNP in a linear regression, optionally adjusted for `covar`.
test_all <- function(g, y, covar = NULL) {
  x <- cbind(rep(1, n), covar)
  q <- qr(x)
  y <- qr.resid(q, y)
  df <- n - ncol(x) - 1
  stat <- unlist(lapply(split(seq_len(m), ceiling(seq_len(m) / 1000)), function(j) {
    r <- qr.resid(q, g[, j] + 0)
    cors <- drop(crossprod(r, y)) / sqrt(colSums(r^2) * sum(y^2))
    cors * sqrt(df / (1 - cors^2))
  }), use.names = FALSE)
  2 * pt(-abs(stat), df)
}
unit <- function(x) as.numeric(scale(x))

# One population: a few strong loci, or thousands of tiny ones on top of them.
g <- draw(base, base)
strong <- sample(m, 25)
few <- unit(g[, strong] %*% (rnorm(25, 1, 0.25) / sqrt(2 * base * (1 - base))[strong]))
many <- unit(scale(g) %*% rnorm(m))
good <- test_all(g, sqrt(0.25) * few + rnorm(n, sd = sqrt(0.75)))
between <- test_all(g, sqrt(0.2) * few + sqrt(0.5) * many + rnorm(n, sd = sqrt(0.3)))

# Two populations with different trait averages. No SNP has any effect.
g <- draw(drift(), drift())
y <- 0.33 * pop + rnorm(n)
inflated <- test_all(g, y)
adjusted <- test_all(g, y, pop)
# Adjusted for population, then corrected again by the old lambda.
chi <- qchisq(adjusted, 1, lower.tail = FALSE) / gwas_lambda(inflated)
deflated <- pchisq(chi, 1, lower.tail = FALSE)

p <- list(Good = good, `In between` = between, Inflated = inflated,
          Deflated = deflated)
for (k in names(p)) {
  cat(sprintf("%-11s lambda %.3f, median p %.3f, significant %d, min p %.1e\n", k,
              gwas_lambda(p[[k]]), median(p[[k]]), sum(p[[k]] < 5e-8), min(p[[k]])))
}
cat(sprintf("Adjusted once: lambda %.3f, significant %d\n",
            gwas_lambda(adjusted), sum(adjusted < 5e-8)))
cat("Strong loci found, good:", sum(good[strong] < 5e-8), "of 25; false:",
    sum(good[-strong] < 5e-8), "\n")

chr <- rep(1:20, each = m / 20)
qq_examples <- tibble::tibble(
  SNP = rep(paste0("snp", seq_len(m)), 4), CHR = rep(chr, 4),
  POS = rep(rep(seq_len(m / 20) * 1e5, 20), 4),
  P = signif(unlist(p, use.names = FALSE), 4), trait = rep(names(p), each = m)
)
usethis::use_data(qq_examples, overwrite = TRUE, compress = "xz")
