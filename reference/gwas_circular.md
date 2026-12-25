# Circular (CMplot-style) plot of GWAS results, with multiple trait rings

Draws a circular Manhattan plot: chromosomes are arranged once around
the circle and each trait is shown as its own concentric ring, from the
outside in. Genome-wide significance rings and top-marker highlighting
are supported per trait. This is the multi-ring analogue of
[`gwas_manhattan()`](https://loukesio.github.io/gwasplot/reference/gwas_manhattan.md).

## Usage

``` r
gwas_circular(
  data,
  trait = "trait",
  threshold = 5e-08,
  highlight = NULL,
  label = TRUE,
  label_by = c("gene", "SNP", "both"),
  colors = NULL,
  highlight_color = NULL,
  ideogram = TRUE,
  point_size = NULL,
  point_alpha = 1,
  shared_scale = TRUE,
  ymax = NULL,
  r_inner = 0.38,
  ring_gap = 0.035,
  interactive = FALSE,
  big_data = FALSE,
  raster = NULL,
  max_points = NULL,
  title = NULL,
  subtitle = NULL,
  significant_color = "#B4405F",
  lead_window = 5e+05
)
```

## Arguments

- data:

  A GWAS data frame (passed through
  [`validate_gwas()`](https://loukesio.github.io/gwasplot/reference/validate_gwas.md)).
  For multiple rings it must contain a trait column, or you can bind
  several single-trait frames together and set `trait`.

- trait:

  Column that splits the data into rings (default `"trait"` when
  present, otherwise a single ring). Set `NULL` to force a single ring.

- threshold:

  Genome-wide significance p-value drawn as a ring per trait (default
  `5e-8`; `NULL` to omit).

- highlight:

  A
  [`highlight_top()`](https://loukesio.github.io/gwasplot/reference/highlight_top.md)
  spec, a single number (`top_n`), or `NULL`. Use `by = "trait"` in the
  spec to pick `top_n` per ring.

- label:

  Logical; label highlighted markers (default `TRUE`).

- label_by:

  Text for labels: `"gene"` (default; the SNP id where no gene is
  named), `"SNP"` or `"both"`.

- colors:

  Optional vector of ring colours (one per trait). With a single trait
  and two or more colours, they alternate by chromosome. Recycled /
  truncated as needed; defaults to a built-in palette.

- highlight_color:

  Colour for highlighted markers. By default they keep the colour of
  their ring's significant markers.

- ideogram:

  Logical; draw a central chromosome colour band (default `TRUE`).

- point_size, point_alpha:

  Size and alpha of points.

- shared_scale:

  Logical; if `TRUE` (default) all rings share one \\-\log\_{10}(P)\\
  scale so ring heights are comparable. If `FALSE` each ring is scaled
  to its own maximum.

- ymax:

  Optional cap on the \\-\log\_{10}(P)\\ scale of the rings. One very
  strong locus (for example FTO in a body-mass GWAS, at \\-\log\_{10}(P)
  \approx 158\\) otherwise squeezes every other signal into the bottom
  of the ring. Markers above the cap are drawn at the ring edge as
  triangles, so they are not mistaken for values at the cap.

- r_inner:

  Innermost radius of the ring stack (0-1); the space inside is used for
  the ideogram and labels.

- ring_gap:

  Radial gap between adjacent rings (0-1).

- interactive:

  Logical; if `TRUE`, return an interactive `girafe` widget with
  per-point hover tooltips (requires ggiraph).

- big_data:

  Logical; enable the large-GWAS pipeline — rasterise the rings for a
  static plot (all points kept, via scattermore) or thin to `max_points`
  for an interactive one. See
  [`gwas_manhattan()`](https://loukesio.github.io/gwasplot/reference/gwas_manhattan.md).

- raster:

  Logical or `NULL`; rasterise the point layer. `NULL` lets `big_data`
  decide. Requires scattermore.

- max_points:

  Optional integer; thin to about this many points with
  [`thin_gwas()`](https://loukesio.github.io/gwasplot/reference/thin_gwas.md)
  before plotting (all hits kept).

- title, subtitle:

  Optional title and subtitle.

- significant_color:

  Colour for markers that pass `threshold` in a single-ring plot. With
  several rings, significant markers take the ring's colour and the
  background a pale tint of it. `NULL` turns this off.

- lead_window:

  Distance in base pairs that separates two loci; see
  [`gwas_manhattan()`](https://loukesio.github.io/gwasplot/reference/gwas_manhattan.md).

## Value

A [ggplot2::ggplot](https://ggplot2.tidyverse.org/reference/ggplot.html)
object, or a
[`ggiraph::girafe()`](https://davidgohel.github.io/ggiraph/reference/girafe.html)
htmlwidget when `interactive = TRUE`.

## See also

[`gwas_manhattan()`](https://loukesio.github.io/gwasplot/reference/gwas_manhattan.md),
[`gwas_table()`](https://loukesio.github.io/gwasplot/reference/gwas_table.md),
[`highlight_top()`](https://loukesio.github.io/gwasplot/reference/highlight_top.md)

## Examples

``` r
data(gwas_multi)
gwas_circular(gwas_multi)                                   # 3 rings

gwas_circular(gwas_multi, highlight = highlight_top(top_n = 1, by = "trait"))


data(gwas_example)
gwas_circular(gwas_example)                                 # single ring
```
