# Body mass index loci known before 2015

Variants with `P < 5e-8` in the earlier GIANT study of body mass index
(Speliotes et al. 2010), as listed in the GWAS Catalog. Use it as the
`known` argument with
[gwas_bmi](https://loukesio.github.io/gwasplot/reference/gwas_bmi.md),
which comes from the larger 2015 study. It holds one study, not every
association reported by then.

## Usage

``` r
bmi_known
```

## Format

A [tibble](https://tibble.tidyverse.org/reference/tibble.html) with
columns `SNP`, `CHR`, `POS` (GRCh38) and `P`.

## Source

Speliotes EK, Willer CJ, Berndt SI, et al. (2010). Association analyses
of 249,796 individuals reveal 18 new loci associated with body mass
index. *Nature Genetics* 42, 937-948.
[doi:10.1038/ng.686](https://doi.org/10.1038/ng.686) . GWAS Catalog
accession GCST000830. See `data-raw/bmi_known.R`.
