# Chromosome ideogram

Draws one chromosome with its bands, a waist at the centromere and an
optional mark for a locus.

## Usage

``` r
gwas_ideogram(
  chr,
  mark = NULL,
  bands = gwasplot::hg38_bands,
  title = NULL,
  subtitle = NULL,
  interactive = FALSE
)
```

## Arguments

- chr:

  Chromosome to draw, with or without a `"chr"` prefix.

- mark:

  Base-pair window `c(start, end)` to mark, such as the `xlim` of
  [`gwas_locus()`](https://loukesio.github.io/gwasplot/reference/gwas_locus.md).
  Its band is named in black. Very narrow windows are drawn a little
  wider so that they stay visible.

- bands:

  Data frame with columns `chr`, `start` and `end`, and optionally
  `band` and `stain`, like
  [hg38_bands](https://loukesio.github.io/gwasplot/reference/hg38_bands.md).
  With one row per chromosome the ideogram is a plain bar, which suits
  species without a band map.

- title, subtitle:

  Optional plot title and subtitle.

- interactive:

  Logical; if `TRUE`, hover a band for its name and coordinates
  (requires ggiraph).

## Value

A [ggplot2::ggplot](https://ggplot2.tidyverse.org/reference/ggplot.html)
object, or a
[`ggiraph::girafe()`](https://davidgohel.github.io/ggiraph/reference/girafe.html)
htmlwidget when `interactive = TRUE`.

## See also

[`gwas_locus()`](https://loukesio.github.io/gwasplot/reference/gwas_locus.md),
whose `bands` argument adds the ideogram to a locus.

## Examples

``` r
gwas_ideogram(16, mark = c(53.69e6, 53.91e6))


# A species without bands: chromosome lengths are enough
gwas_ideogram(4, mark = c(120e6, 124e6),
              bands = data.frame(chr = 4, start = 0, end = 250e6))
```
