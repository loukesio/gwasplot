# Zoom into several loci at once

Draws the whole genome and, below it, one panel per chosen locus. A
shaded wedge opens from each peak onto its panel. Panels follow genome
order, so the wedges never cross, and they share one y axis, so peak
heights can be compared.

## Usage

``` r
gwas_zoom(
  data,
  highlight = 3,
  flank = 4e+05,
  threshold = 5e-08,
  label_by = c("gene", "SNP"),
  title = NULL,
  subtitle = NULL,
  interactive = FALSE,
  ymax = NULL
)
```

## Arguments

- data:

  A GWAS data frame. It is passed through
  [`validate_gwas()`](https://loukesio.github.io/gwasplot/reference/validate_gwas.md),
  so raw column names (e.g. `BP`, `pvalue`) are accepted.

- highlight:

  The loci to zoom into; see
  [`highlight_top()`](https://loukesio.github.io/gwasplot/reference/highlight_top.md).
  A single number means that many of the strongest loci. Up to about
  four stay readable.

- flank:

  Base pairs shown on each side of the lead SNP.

- threshold:

  Genome-wide significance p-value drawn as a dashed line (default
  `5e-8`) and written on the right-hand axis. Markers below this p-value
  get `significant_color`. Use `NULL` to omit both.

- label_by:

  Column used for labels, `"gene"` (default, falls back to `"SNP"` for
  markers without a gene name), `"SNP"`, or `"both"` (gene name above
  the SNP id).

- title, subtitle:

  Optional plot title and subtitle.

- interactive:

  Logical; if `TRUE`, hover the SNPs in the zoomed panels for details
  (requires ggiraph).

- ymax:

  Zoom in by cutting the y axis at this \\-\log\_{10}(P)\\. Markers
  beyond it are drawn as triangles at the top, and their labels give the
  real value. Useful when one huge locus flattens all the others.

## Value

A patchwork of ggplots (requires patchwork), or a
[`ggiraph::girafe()`](https://davidgohel.github.io/ggiraph/reference/girafe.html)
htmlwidget when `interactive = TRUE`.

## See also

[`gwas_locus()`](https://loukesio.github.io/gwasplot/reference/gwas_locus.md)
for one locus with its genes and LD.

## Examples

``` r
if (requireNamespace("patchwork", quietly = TRUE)) {
  gwas_zoom(gwas_bmi, highlight_top(genes = c("TMEM18", "FTO", "MC4R")))
}
```
