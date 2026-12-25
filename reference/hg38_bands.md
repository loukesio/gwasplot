# Chromosome bands of the human genome (GRCh38)

Cytogenetic bands of chromosomes 1 to 22, X and Y, for
[`gwas_ideogram()`](https://loukesio.github.io/gwasplot/reference/gwas_ideogram.md)
and the `bands` argument of
[`gwas_locus()`](https://loukesio.github.io/gwasplot/reference/gwas_locus.md).
For other builds or species, read the matching UCSC cytoBand table, or
give one row per chromosome.

## Usage

``` r
hg38_bands
```

## Format

A data frame with one row per band: `chr`, `start` and `end` (base
pairs), `band` (such as `"q12.2"`) and `stain` (Giemsa stain).

## Source

UCSC Genome Browser, table `cytoBandIdeo` for hg38. See
`data-raw/hg38_bands.R`.
