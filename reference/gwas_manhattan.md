# Manhattan plot of GWAS results

Draws a classic linear Manhattan plot: \\-\log\_{10}(P)\\ against genome
position, with chromosomes laid end-to-end in two alternating greys.
Every marker above the genome-wide line is drawn in one accent colour,
and the lead marker of each locus is drawn larger with a white ring. Use
`highlight` to name the loci that matter.

## Usage

``` r
gwas_manhattan(
  data,
  threshold = 5e-08,
  suggestive = NULL,
  highlight = NULL,
  label = TRUE,
  label_by = c("gene", "SNP", "both"),
  colors = c("#8F8A94", "#C9C5CB"),
  highlight_color = "#B4405F",
  point_size = NULL,
  point_alpha = 1,
  ylim = NULL,
  interactive = FALSE,
  big_data = FALSE,
  raster = NULL,
  max_points = NULL,
  title = NULL,
  subtitle = NULL,
  significant_color = "#B4405F",
  lead_window = 5e+05,
  known = NULL,
  known_color = "#013D5A",
  ymax = NULL
)
```

## Arguments

- data:

  A GWAS data frame. It is passed through
  [`validate_gwas()`](https://loukesio.github.io/gwasplot/reference/validate_gwas.md),
  so raw column names (e.g. `BP`, `pvalue`) are accepted.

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

- colors:

  Length-2 vector of alternating chromosome-band colours.

- highlight_color:

  Colour for highlighted markers. Labels are always dark, so they stay
  readable.

- point_size, point_alpha:

  Size and alpha of the background points. The default size (`NULL`)
  shrinks as the number of markers grows.

- ylim:

  Optional numeric length-2 y-axis limit on the \\-\log\_{10}(P)\\
  scale.

- interactive:

  Logical; if `TRUE`, points carry hover tooltips (SNP, gene,
  chromosome, position, p-value) and the plot is returned as an
  interactive `girafe` widget. Requires the ggiraph package.

- big_data:

  Logical; enable the large-GWAS pipeline (millions of SNPs). The dense
  background is drawn as a rasterised bitmap layer — all points kept,
  via scattermore — instead of one grob per point. When combined with
  `interactive = TRUE`, only the significant and highlighted markers
  become interactive (the points worth hovering), so the widget stays
  light. Leaving `big_data = FALSE` uses the ordinary vector point layer
  and changes nothing.

- raster:

  Logical or `NULL`; draw the points as a rasterised bitmap layer (keeps
  all points, bounded render cost). `NULL` lets `big_data` decide.
  Requires scattermore.

- max_points:

  Optional integer; if set, the data is thinned to about this many
  points with
  [`thin_gwas()`](https://loukesio.github.io/gwasplot/reference/thin_gwas.md)
  before plotting (all hits kept).

- title, subtitle:

  Optional plot title and subtitle.

- significant_color:

  Colour for every marker that passes `threshold`. `NULL` leaves them in
  the background colour and marks no lead markers.

- lead_window:

  Distance in base pairs that separates two loci (default `5e5`). Within
  it only the strongest marker is a lead marker. This is a distance
  rule, not linkage-disequilibrium clumping. `NULL` marks no leads.

- known:

  Optional list of variants already reported, as a data frame with
  chromosome and position or a vector of SNP ids; see
  [`gwas_known()`](https://loukesio.github.io/gwasplot/reference/gwas_known.md).
  Loci near one of them are drawn in `known_color`, all others in
  `significant_color`, with a key that counts both. Labels are then
  boxed: filled for novel loci, outlined for known ones. Use
  `highlight_top(top_n = 3, by = "status")` to label the strongest of
  each.

- known_color:

  Colour for known loci.

- ymax:

  Zoom in by cutting the y axis at this \\-\log\_{10}(P)\\. Markers
  beyond it are drawn as triangles at the top, and their labels give the
  real value. Useful when one huge locus flattens all the others.

## Value

A [ggplot2::ggplot](https://ggplot2.tidyverse.org/reference/ggplot.html)
object, or a
[`ggiraph::girafe()`](https://davidgohel.github.io/ggiraph/reference/girafe.html)
htmlwidget when `interactive = TRUE`.

## See also

[`highlight_top()`](https://loukesio.github.io/gwasplot/reference/highlight_top.md),
[`gwas_chromosome()`](https://loukesio.github.io/gwasplot/reference/gwas_chromosome.md),
[`gwas_table()`](https://loukesio.github.io/gwasplot/reference/gwas_table.md),
[`theme_gwasplot()`](https://loukesio.github.io/gwasplot/reference/theme_gwasplot.md)

## Examples

``` r
data(gwas_example)
gwas_manhattan(gwas_example)

gwas_manhattan(gwas_example, highlight = highlight_top(top_n = 5),
               label_by = "both")
```
