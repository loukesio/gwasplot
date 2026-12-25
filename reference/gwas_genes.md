# Gene track

Draws the genes of a region: a line for the gene, boxes for its exons
and an arrow for its direction. Genes that would overlap go on separate
rows.

## Usage

``` r
gwas_genes(
  genes,
  xlim = NULL,
  highlight = NULL,
  title = NULL,
  subtitle = NULL,
  interactive = FALSE
)
```

## Arguments

- genes:

  Data frame with columns `gene`, `start` and `end` (base pairs), and
  optionally `strand` (`"+"` or `"-"`) and `type`. Rows with `type`
  `"gene"` give the gene; rows with `"exon"` give its boxes. Without
  exon rows a gene is one solid box. All rows must be on one chromosome.

- xlim:

  Base-pair window `c(start, end)`. Defaults to all genes.

- highlight:

  Names of genes to draw in the accent colour.

- title, subtitle:

  Optional plot title and subtitle.

- interactive:

  Logical; if `TRUE`, hover a gene for its coordinates (requires
  ggiraph).

## Value

A [ggplot2::ggplot](https://ggplot2.tidyverse.org/reference/ggplot.html)
object, or a
[`ggiraph::girafe()`](https://davidgohel.github.io/ggiraph/reference/girafe.html)
htmlwidget when `interactive = TRUE`.

## See also

[`gwas_locus()`](https://loukesio.github.io/gwasplot/reference/gwas_locus.md)

## Examples

``` r
gwas_genes(fto_locus$genes, highlight = "FTO")
```
