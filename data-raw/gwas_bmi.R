# Builds gwas_bmi from the GIANT body-mass-index GWAS (Locke et al. 2015).
# Run from the package root: Rscript data-raw/gwas_bmi.R <input>
#
# <input> is a CSV with columns snp, chr, pos, p. The shipped version started
# from a table holding every autosomal SNP with p < 0.01 and a random 5% of
# the rest (193,831 of 2,549,297 SNPs), derived from the harmonised GWAS
# Catalog file for GCST002783 (GRCh38):
# https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST002001-GCST003000/GCST002783/harmonised/
devtools::load_all(quiet = TRUE)
snps <- read.csv(commandArgs(trailingOnly = TRUE)[1])

# Thin again to keep the package small. Every SNP with p < 0.001 stays.
set.seed(2026)
u <- runif(nrow(snps))
keep <- snps$p < 1e-3 | (snps$p < 1e-2 & u < 0.25) | (snps$p >= 1e-2 & u < 0.2)
snps <- snps[keep, ]

# Genes usually named for six well-known loci (not proven causal genes).
named <- c(rs1421085 = "FTO", rs6567160 = "MC4R", rs13021737 = "TMEM18",
           rs13130484 = "GNPDA2", rs543874 = "SEC16B", rs943005 = "TFAP2B")
stopifnot(names(named) %in% snps$snp)

gwas_bmi <- validate_gwas(data.frame(
  SNP = snps$snp, CHR = snps$chr, POS = snps$pos, P = snps$p,
  gene = unname(named[snps$snp])
))
attr(gwas_bmi, "thinned_from") <- 2549297L   # lets gwas_qq() warn
print(gwas_bmi)
cat(sum(gwas_bmi$P < 5e-8), "genome-wide significant\n")
usethis::use_data(gwas_bmi, overwrite = TRUE, compress = "xz")
