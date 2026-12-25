# Triangle heat map of linkage disequilibrium

Shows \\r^2\\ between every pair of SNPs. SNPs are evenly spaced along
the top edge, and thin lines join each one to its true position. Dark
triangles are blocks of SNPs that are inherited together.

## Usage

``` r
gwas_ld(
  ld,
  data = NULL,
  lead = NULL,
  max_snps = 120,
  title = NULL,
  subtitle = NULL,
  interactive = FALSE
)
```

## Arguments

- ld:

  Square matrix of \\r^2\\ with SNP names, from
  [`ld_r2()`](https://loukesio.github.io/gwasplot/reference/ld_r2.md) or
  another program. It should come from a population that matches the
  GWAS.

- data:

  Optional GWAS table that gives the SNP positions. SNPs missing from
  either `ld` or `data` are left out. Without it, SNPs are drawn in
  matrix order and no position lines are shown.

- lead:

  Optional SNP id whose position line is drawn in black.

- max_snps:

  Largest number of SNPs to draw. Longer regions are sampled evenly, and
  a message says so.

- title, subtitle:

  Optional plot title and subtitle.

- interactive:

  Logical; if `TRUE`, hover a cell for its two SNPs and \\r^2\\
  (requires ggiraph).

## Value

A [ggplot2::ggplot](https://ggplot2.tidyverse.org/reference/ggplot.html)
object, or a
[`ggiraph::girafe()`](https://davidgohel.github.io/ggiraph/reference/girafe.html)
htmlwidget when `interactive = TRUE`.

## See also

[`gwas_locus()`](https://loukesio.github.io/gwasplot/reference/gwas_locus.md)
to stack it under the association plot and genes.

## Examples

``` r
gwas_ld(fto_locus$ld, fto_locus$gwas, lead = "rs1421085")
#> gwas_ld(): drawing 121 of 747 SNPs, evenly spread; see `max_snps`.
```
