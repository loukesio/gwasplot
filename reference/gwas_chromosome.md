# Single-chromosome (regional) plot of GWAS results

Zooms into one chromosome (optionally a base-pair window), plotting
\\-\log\_{10}(P)\\ against position in megabases. Significance lines and
top-marker highlighting work as in
[`gwas_manhattan()`](https://loukesio.github.io/gwasplot/reference/gwas_manhattan.md).

## Usage

``` r
gwas_chromosome(
  data,
  chr,
  xlim = NULL,
  threshold = 5e-08,
  suggestive = NULL,
  highlight = NULL,
  label = TRUE,
  label_by = c("gene", "SNP", "both"),
  point_color = "#8F8A94",
  highlight_color = "#B4405F",
  point_size = NULL,
  point_alpha = 0.8,
  interactive = FALSE,
  title = NULL,
  subtitle = NULL,
  significant_color = "#B4405F",
  lead_window = 5e+05
)
```

## Arguments

- data:

  A GWAS data frame. It is passed through
  [`validate_gwas()`](https://loukesio.github.io/gwasplot/reference/validate_gwas.md),
  so raw column names (e.g. `BP`, `pvalue`) are accepted.

- chr:

  The chromosome to plot (matched against the `CHR` column, with or
  without a `"chr"` prefix).

- xlim:

  Optional numeric length-2 base-pair window `c(start, end)` to restrict
  the region shown.

- threshold:

  Genome-wide significance p-value drawn as a dashed line (default
  `5e-8`) and written on the right-hand axis. Markers below this p-value
  get `significant_color`. Use `NULL` to omit both.

- suggestive:

  Optional suggestive p-value, for example `1e-5`, drawn as a dotted
  grey line. `NULL` (default) draws none.

- highlight:

  A
  [`highlight_top()`](https://loukesio.github.io/gwasplot/reference/highlight_top.md)
  specification, a single number (shorthand for `top_n`), or `NULL` for
  no highlighting. Highlighted markers are drawn in `highlight_color`.

- label:

  Logical; label the highlighted markers (default `TRUE` when
  `highlight` is given). Requires the highlighted set to be non-empty.

- label_by:

  Column used for labels, `"gene"` (default, falls back to `"SNP"` for
  markers without a gene name), `"SNP"`, or `"both"` (gene name above
  the SNP id).

- point_color:

  Colour for the (non-highlighted) points.

- highlight_color:

  Colour for highlighted markers. Labels are always dark, so they stay
  readable.

- point_size, point_alpha:

  Size and alpha of the background points. The default size (`NULL`)
  shrinks as the number of markers grows.

- interactive:

  Logical; if `TRUE`, return an interactive `girafe` widget with hover
  tooltips (requires ggiraph).

- title, subtitle:

  Optional plot title and subtitle.

- significant_color:

  Colour for every marker that passes `threshold`. `NULL` leaves them in
  the background colour and marks no lead markers.

- lead_window:

  Distance in base pairs that separates two loci (default `5e5`). Within
  it only the strongest marker is a lead marker. This is a distance
  rule, not linkage-disequilibrium clumping. `NULL` marks no leads.

## Value

A [ggplot2::ggplot](https://ggplot2.tidyverse.org/reference/ggplot.html)
object, or a
[`ggiraph::girafe()`](https://davidgohel.github.io/ggiraph/reference/girafe.html)
htmlwidget when `interactive = TRUE`.

## See also

[`gwas_manhattan()`](https://loukesio.github.io/gwasplot/reference/gwas_manhattan.md),
[`highlight_top()`](https://loukesio.github.io/gwasplot/reference/highlight_top.md)

## Examples

``` r
data(gwas_example)
gwas_chromosome(gwas_example, chr = 1)

gwas_chromosome(gwas_example, chr = 1, highlight = highlight_top(top_n = 3))
```
