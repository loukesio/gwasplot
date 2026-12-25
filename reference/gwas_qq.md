# Q-Q plot of GWAS p-values

Compares the observed p-values with those expected if no marker were
associated. Dots on the diagonal are what chance gives; a tail that
lifts off is signal; a whole line that lifts off early points to
inflation. The genomic inflation factor is written in the subtitle.

## Usage

``` r
gwas_qq(
  data,
  threshold = 5e-08,
  ci = 0.95,
  lambda = TRUE,
  color = "#8F8A94",
  significant_color = "#B4405F",
  colors = NULL,
  point_size = 1.3,
  interactive = FALSE,
  title = NULL,
  subtitle = NULL,
  panels = FALSE,
  ymax = NULL
)
```

## Arguments

- data:

  A GWAS data frame. It is passed through
  [`validate_gwas()`](https://loukesio.github.io/gwasplot/reference/validate_gwas.md),
  so raw column names (e.g. `BP`, `pvalue`) are accepted.

- threshold:

  Genome-wide significance p-value. Markers below it are coloured.
  `NULL` colours none.

- ci:

  Width of the pointwise confidence band around the diagonal (default
  `0.95`). `NULL` draws none.

- lambda:

  Logical; write the genomic inflation factor (default `TRUE`).

- color:

  Colour of the markers that do not pass `threshold`.

- significant_color:

  Colour for every marker that passes `threshold`. `NULL` leaves them in
  the background colour and marks no lead markers.

- colors:

  Colours for the traits when the data has a `trait` column with more
  than one trait. Each trait is then one colour throughout.

- point_size:

  Size of the points.

- interactive:

  Logical; if `TRUE`, points carry hover tooltips (SNP, gene,
  chromosome, position, p-value) and the plot is returned as an
  interactive `girafe` widget. Requires the ggiraph package.

- title, subtitle:

  Optional plot title and subtitle.

- panels:

  Logical; if `TRUE` and the data has several traits, draw one panel per
  trait, each with its own lambda, instead of one colour per trait.

- ymax:

  Cut the y axis at this \\-\log\_{10}(P)\\. Markers beyond it are drawn
  as triangles at the edge. One huge locus otherwise hides the lower
  part of the curve, which is where inflation shows. Lambda still uses
  every marker.

## Value

A [ggplot2::ggplot](https://ggplot2.tidyverse.org/reference/ggplot.html)
object, or a
[`ggiraph::girafe()`](https://davidgohel.github.io/ggiraph/reference/girafe.html)
htmlwidget when `interactive = TRUE`.

## Details

Use *every* tested marker. A table that was filtered or thinned by
p-value, such as
[gwas_bmi](https://loukesio.github.io/gwasplot/reference/gwas_bmi.md),
gives a wrong plot and a wrong lambda.

## See also

[`gwas_lambda()`](https://loukesio.github.io/gwasplot/reference/gwas_lambda.md),
[`gwas_manhattan()`](https://loukesio.github.io/gwasplot/reference/gwas_manhattan.md)

## Examples

``` r
gwas_qq(gwas_example)

gwas_qq(gwas_multi)


# What good and bad look like
gwas_qq(qq_examples, panels = TRUE, ymax = 8)
```
