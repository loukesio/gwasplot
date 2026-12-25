# Body mass index GWAS (GIANT, 2015)

Real association results for body mass index from the GIANT consortium's
meta-analysis of up to 339,224 people. The table is thinned for
plotting: it keeps every SNP with `P < 0.001`, about a quarter of those
between 0.001 and 0.01, and about 1% of the rest. All 2,042 genome-wide
significant autosomal SNPs are present.

## Usage

``` r
gwas_bmi
```

## Format

A [tibble](https://tibble.tidyverse.org/reference/tibble.html) with
58,406 rows, one per SNP:

- SNP:

  rs identifier (character).

- CHR:

  Chromosome 1 to 22 (factor in genomic order).

- POS:

  Base-pair position on GRCh38 (numeric).

- P:

  Association p-value (numeric).

- gene:

  Gene usually named for the locus, for six well-known lead SNPs; `NA`
  for all others. A nearby gene is not proof of a causal gene.

## Source

Locke AE, Kahali B, Berndt SI, et al. (2015). Genetic studies of body
mass index yield new insights for obesity biology. *Nature* 518,
197-206. [doi:10.1038/nature14177](https://doi.org/10.1038/nature14177)
. GWAS Catalog accession GCST002783. See `data-raw/gwas_bmi.R` for the
preparation.

## Details

Because weak associations were thinned, do not use this table for Q-Q
plots, genomic inflation or any other statistic that needs all p-values.
