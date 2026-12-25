# Linkage disequilibrium from genotypes

Squared correlation between the allele counts of every pair of SNPs, the
usual composite estimate of \\r^2\\ for unphased genotypes. With phased
haplotypes coded 0/1 it is the haplotype \\r^2\\.

## Usage

``` r
ld_r2(genotypes)
```

## Arguments

- genotypes:

  Numeric matrix with samples (or haplotypes) in rows and SNPs in named
  columns, holding allele counts 0, 1, 2 (or 0, 1). `NA` is allowed.

## Value

A square matrix of \\r^2\\, named by SNP. SNPs that do not vary in these
samples get `NA`.

## See also

[`gwas_ld()`](https://loukesio.github.io/gwasplot/reference/gwas_ld.md),
[`gwas_locus()`](https://loukesio.github.io/gwasplot/reference/gwas_locus.md)

## Examples

``` r
g <- cbind(rs1 = c(0, 1, 2, 1, 0), rs2 = c(0, 1, 2, 2, 0),
           rs3 = c(2, 0, 1, 0, 1))
ld_r2(g)
#>           rs1       rs2       rs3
#> rs1 1.0000000 0.8035714 0.1836735
#> rs2 0.8035714 1.0000000 0.3571429
#> rs3 0.1836735 0.3571429 1.0000000
```
