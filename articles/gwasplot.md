# Getting started with gwasplot

``` r

library(gwasplot)
```

**gwasplot** turns a tidy table of GWAS summary statistics into
publication-ready and interactive figures. This vignette walks through
the data contract, the plot types, top-marker highlighting,
interactivity, and the top-hits table.

## The data contract

Every function expects the four canonical columns `SNP`, `CHR`, `POS`
and `P` (plus optional `gene` and `trait`). You rarely have to prepare
them by hand —
[`validate_gwas()`](https://loukesio.github.io/gwasplot/reference/validate_gwas.md)
auto-detects common column-name aliases and coerces types:

``` r

raw <- data.frame(
  marker = c("rs1", "rs2", "rs3"),
  chrom  = c(1, 1, 2),
  bp     = c(100, 200, 150),
  pvalue = c(1e-8, 0.2, 3e-3)
)
validate_gwas(raw)
#> # A tibble: 3 × 4
#>   SNP   CHR     POS          P
#>   <chr> <fct> <dbl>      <dbl>
#> 1 rs1   1       100 0.00000001
#> 2 rs2   1       200 0.2       
#> 3 rs3   2       150 0.003
```

All the plotting functions call
[`validate_gwas()`](https://loukesio.github.io/gwasplot/reference/validate_gwas.md)
internally, so you can pass raw data directly. Five datasets ship with
the package:

- `gwas_bmi`: real results for body mass index (Locke et al. 2015),
  thinned;
- `bmi_known`: loci an earlier study had reported;
- `fto_locus`: one locus of that study with its genes and LD;
- `gwas_example`: one simulated trait;
- `gwas_multi`: three simulated traits.

``` r

gwas_bmi
#> # A tibble: 58,406 × 5
#>    SNP        CHR       POS           P gene 
#>    <chr>      <fct>   <dbl>       <dbl> <chr>
#>  1 rs3753348  1     1208277 0.940       NA   
#>  2 rs12044597 1     1777362 0.00000101  NA   
#>  3 rs2272908  1     1790040 0.0000242   NA   
#>  4 rs3737628  1     1791493 0.000028    NA   
#>  5 rs9660180  1     1791592 0.000000581 NA   
#>  6 rs10907185 1     1801780 0.000153    NA   
#>  7 rs11585349 1     1806932 0.00104     NA   
#>  8 rs2180311  1     1817295 0.0000274   NA   
#>  9 rs6664664  1     1819825 0.0000274   NA   
#> 10 rs10907187 1     1827615 0.000306    NA   
#> # ℹ 58,396 more rows
```

## Manhattan plot

``` r

gwas_manhattan(gwas_bmi)
```

![Manhattan plot of body mass index with significant SNPs in magenta
above a dashed line and the rest in
grey.](gwasplot_files/figure-html/manhattan-1.png)

Chromosomes are laid end-to-end in two alternating greys. Every SNP
above the dashed genome-wide line (`5e-8`) is coloured, and the larger
ringed dots are lead SNPs: the strongest SNP within 500 kb. Add a
second, dotted line with `suggestive = 1e-5`.

## Q-Q plot

A Q-Q plot compares the p-values with what chance alone would give. The
grey band is a 95% pointwise interval and $`\lambda`$ is the genomic
inflation factor.

``` r

gwas_qq(gwas_example)
```

![Q-Q plot of the simulated study; the tail rises above the
diagonal.](gwasplot_files/figure-html/qq-1.png)

Use every tested marker. `gwas_bmi` is thinned by p-value, so
[`gwas_qq()`](https://loukesio.github.io/gwasplot/reference/gwas_qq.md)
warns if you try it there.

To learn what to look for, compare your plot with four simulated studies
whose truth is known. In a good study only the tail leaves the diagonal.
If the whole line lifts off, something affects every SNP, and the hits
cannot be trusted. See
[`?qq_examples`](https://loukesio.github.io/gwasplot/reference/qq_examples.md)
for how each study was made and
[`?gwas_lambda`](https://loukesio.github.io/gwasplot/reference/gwas_lambda.md)
for how to read $`\lambda`$.

``` r

gwas_qq(qq_examples, panels = TRUE, ymax = 8)
```

![](gwasplot_files/figure-html/qq-examples-1.png)

## Highlighting top markers

[`highlight_top()`](https://loukesio.github.io/gwasplot/reference/highlight_top.md)
bundles a selection rule that is shared by every plot *and* the table,
so a figure and its table always agree. Combine any of `top_n`,
`threshold`, `snps`, `genes`, and `by`:

``` r

gwas_manhattan(gwas_bmi, highlight = highlight_top(top_n = 6),
               label_by = "both",
               title = "FTO towers over the other body mass index loci")
```

![](gwasplot_files/figure-html/manhattan-highlight-1.png)

`top_n` counts loci: only the strongest SNP within `window` (500 kb) is
taken. Set `window = NULL` to count every SNP.

`by` groups before taking `top_n` — for example, the lead SNP on every
chromosome:

``` r

gwas_manhattan(gwas_example, highlight = highlight_top(top_n = 1, by = "CHR"),
               label = FALSE, highlight_color = "#013D5A")
```

![](gwasplot_files/figure-html/manhattan-bychr-1.png)

## Known and novel loci

`known` takes the variants that were already reported, as a data frame
with chromosome and position or as SNP ids. Here they come from an
earlier study of the same trait:

``` r

gwas_manhattan(gwas_bmi, known = bmi_known,
               highlight = highlight_top(top_n = 4, by = "status"))
```

![Manhattan plot with known loci in dark blue and novel loci in
magenta.](gwasplot_files/figure-html/known-1.png)

A locus is known when a listed variant lies within 500 kb of its lead
SNP. This is a distance rule, and “novel” depends on how complete your
list is.
[`gwas_known()`](https://loukesio.github.io/gwasplot/reference/gwas_known.md)
gives the details:

``` r

gwas_known(gwas_bmi, bmi_known)
#> # A tibble: 88 × 8
#>    SNP        gene   CHR         POS         P status known_snp  distance
#>    <chr>      <chr>  <fct>     <dbl>     <dbl> <chr>  <chr>         <dbl>
#>  1 rs1421085  FTO    16     53767042 2.17e-158 known  rs1558902      2620
#>  2 rs6567160  MC4R   18     60161902 6.68e- 59 known  rs571312      10634
#>  3 rs13021737 TMEM18 2        632348 5.44e- 54 known  rs2867125      9521
#>  4 rs13130484 GNPDA2 4      45173674 8.01e- 41 known  rs10938397     6836
#>  5 rs543874   SEC16B 1     177920345 2.29e- 40 known  rs543874          0
#>  6 rs943005   TFAP2B 6      50898107 4.52e- 31 known  rs987237      62770
#>  7 rs11030104 NA     11     27662970 6.66e- 30 known  rs10767664    41469
#>  8 rs7531118  NA     1      72371556 1.88e- 28 known  rs2815752     24799
#>  9 rs7138803  NA     12     49853685 5.11e- 26 known  rs7138803         0
#> 10 rs10182181 NA     2      24927427 8.07e- 26 known  rs713586       7712
#> # ℹ 78 more rows
```

## Zooming into one chromosome

``` r

gwas_chromosome(gwas_bmi, chr = 16, xlim = c(53.2e6, 54.4e6),
                highlight = highlight_top(genes = "FTO"), label_by = "both")
```

![](gwasplot_files/figure-html/chromosome-1.png)

## Genes and LD: one locus in full

Start with the association plot alone, and add the parts you have. Each
SNP takes the colour of its LD with the lead SNP, the black diamond.

``` r

gwas_locus(fto_locus$gwas, chr = 16, xlim = c(53.69e6, 53.91e6),
           genes = fto_locus$genes, bands = hg38_bands, ld = fto_locus$ld, genome = gwas_bmi,
           highlight_genes = "FTO", label_by = "both")
```

![Manhattan plot, SNPs, genes and LD triangle of the FTO locus on one
axis.](gwasplot_files/figure-html/locus-1.png)

The gene track and the LD triangle also work alone, with
[`gwas_genes()`](https://loukesio.github.io/gwasplot/reference/gwas_genes.md)
and
[`gwas_ld()`](https://loukesio.github.io/gwasplot/reference/gwas_ld.md).
If you have genotypes instead of $`r^2`$,
[`ld_r2()`](https://loukesio.github.io/gwasplot/reference/ld_r2.md)
computes it:

``` r

genotypes <- cbind(rs1 = c(0, 1, 2, 1, 0), rs2 = c(0, 1, 2, 2, 0),
                   rs3 = c(2, 0, 1, 0, 1))
round(ld_r2(genotypes), 2)
#>      rs1  rs2  rs3
#> rs1 1.00 0.80 0.18
#> rs2 0.80 1.00 0.36
#> rs3 0.18 0.36 1.00
```

## Circular plots with multiple rings

[`gwas_circular()`](https://loukesio.github.io/gwasplot/reference/gwas_circular.md)
arranges the chromosomes once around a circle and draws each trait as
its own concentric ring (outermost = first trait). This is the
CMplot-style view.

``` r

gwas_circular(gwas_multi, highlight = highlight_top(top_n = 1, by = "trait"))
```

![](gwasplot_files/figure-html/circular-1.png)

Useful options:

- `shared_scale = FALSE` scales each ring to its own maximum (peaks fill
  the ring) instead of a common scale.
- `ymax` caps the scale; markers beyond it become triangles at the edge.
- `ideogram = FALSE` drops the central chromosome band.
- `colors` sets one colour per ring.

``` r

gwas_circular(gwas_multi, shared_scale = FALSE, ideogram = FALSE,
              colors = c("#0b6e4f", "#e28413", "#8367c7"))
```

![](gwasplot_files/figure-html/circular-opts-1.png)

A single-trait frame collapses to one ring automatically:

``` r

gwas_circular(gwas_bmi, ymax = 60, highlight = highlight_top(top_n = 6))
```

![](gwasplot_files/figure-html/circular-single-1.png)

> **Tip.** When you highlight many loci (e.g. all of them via a
> `threshold`), set `label = FALSE` to avoid a wall of overlapping
> labels.

## Interactive plots

Pass `interactive = TRUE` to any plot to turn it into a
[ggiraph](https://davidgohel.github.io/ggiraph/) htmlwidget. Every point
then carries a hover tooltip with its **SNP, gene, chromosome, position
and p-value**; you can also **scroll to zoom** and **drag to pan**, and
hovering highlights the point. This works in HTML output such as this
vignette, an R Markdown / Quarto report, or a Shiny app.

### Interactive Manhattan

Hover any peak to read off the exact marker behind it — no need to
squint at labels or cross-reference a table. Because an interactive plot
turns every point into an SVG node, we first **thin** the data: keep all
the interesting hits plus a small random sample of the null background.
This keeps the widget snappy while leaving every peak intact.

``` r

set.seed(1)
keep <- gwas_example$P < 1e-3 | runif(nrow(gwas_example)) < 0.15
gwas_manhattan(gwas_example[keep, ], highlight = highlight_top(top_n = 6),
               interactive = TRUE)
```

### Interactive circular

The tooltips are per ring, so a hovered point also tells you **which
trait** it belongs to. Here we use a small simulated dataset so the
widget stays light — interactive SVGs grow with the number of points, so
prefer to thin very dense data first (see the note below).

``` r

demo <- simulate_gwas(n_chr = 12, snps_per_chr = 120,
                      traits = c("trait A", "trait B"), seed = 11)
gwas_circular(demo, highlight = highlight_top(top_n = 1, by = "trait"),
              interactive = TRUE)
```

### Interactive single chromosome

Zooming into a region and hovering is a quick way to inspect a locus:

``` r

gwas_chromosome(gwas_bmi, chr = 16, xlim = c(53.2e6, 54.4e6),
                highlight = highlight_top(genes = "FTO"), interactive = TRUE)
```

### Interactive locus

Hover a SNP for its p-value and its $`r^2`$ with the lead, or a cell of
the triangle for its two SNPs.

``` r

gwas_locus(fto_locus$gwas, chr = 16, xlim = c(53.74e6, 53.84e6),
           genes = fto_locus$genes, ld = fto_locus$ld, max_snps = 50,
           highlight_genes = "FTO", interactive = TRUE)
```

## Very large studies (millions of SNPs)

A genome-wide study can carry tens of millions of SNPs, which overwhelms
ggplot2 (one grob per point) and browsers (one SVG node per point). Set
`big_data = TRUE` to switch on a pipeline built for this:

- the dense **background is rasterised** into a bitmap layer (via
  [scattermore](https://github.com/exaexa/scattermore)) — *all* points
  are kept, but render time and file size stay bounded;
- the **significance line, significant markers and labels stay crisp
  vectors** on top;
- when combined with `interactive = TRUE`, only the **significant and
  highlighted markers** become interactive (the points worth hovering),
  so the widget never has to hold millions of nodes.

Here is a real example. `huge` has about a quarter of a million SNPs; on
your own data you would simply pass a much larger frame. Because the
background is a bitmap, the figure renders almost instantly and stays a
small PNG even though every point is drawn — the ten strongest loci sit
on top as crisp, labelled vector points.

``` r

huge <- simulate_gwas(n_chr = 22, snps_per_chr = 18000, n_peaks = 20, seed = 5)
nrow(huge)
#> [1] 268220
gwas_manhattan(huge, big_data = TRUE, highlight = highlight_top(top_n = 10))
```

![](gwasplot_files/figure-html/big-data-1.png)

For an interactive version, add `interactive = TRUE`: the background
stays a raster while only significant and highlighted markers carry
tooltips, so the widget never has to hold millions of nodes.

``` r

gwas_manhattan(huge, big_data = TRUE, interactive = TRUE,
               highlight = highlight_top(top_n = 10))
```

`big_data = FALSE` (the default) draws every point as a vector. If you
would rather reduce the data yourself — for a table, or to pass a
smaller frame around — \[thin_gwas()\] keeps every hit and grid-samples
the null background down to a target size:

``` r

small <- thin_gwas(huge, max_points = 5000)
nrow(small)
#> [1] 5000
```

## Top-markers table

[`gwas_top()`](https://loukesio.github.io/gwasplot/reference/gwas_top.md)
returns the selected markers as a plain tibble, and
[`gwas_table()`](https://loukesio.github.io/gwasplot/reference/gwas_table.md)
formats them as a [gt](https://gt.rstudio.com) table — positions with
thousands separators, p-values in scientific notation, and a
colour-scaled $`-\log_{10}(P)`$ column.

``` r

gwas_top(gwas_bmi, highlight = highlight_top(top_n = 5))
#> # A tibble: 5 × 6
#>   SNP        gene   CHR         POS         P neg_log10_p
#>   <chr>      <chr>  <fct>     <dbl>     <dbl>       <dbl>
#> 1 rs1421085  FTO    16     53767042 2.17e-158       158. 
#> 2 rs6567160  MC4R   18     60161902 6.68e- 59        58.2
#> 3 rs13021737 TMEM18 2        632348 5.44e- 54        53.3
#> 4 rs13130484 GNPDA2 4      45173674 8.01e- 41        40.1
#> 5 rs543874   SEC16B 1     177920345 2.29e- 40        39.6
```

``` r

gwas_table(gwas_bmi, highlight = highlight_top(top_n = 8),
           title = "Eight strongest loci for body mass index")
```

| Eight strongest loci for body mass index |  |  |  |  |  |
|----|----|----|----|----|----|
| SNP | Gene | Chr | Position | P-value | −log₁₀(P) |
| rs1421085 | FTO | 16 | 53,767,042 | 2.17 × 10⁻¹⁵⁸ | 157.7 |
| rs6567160 | MC4R | 18 | 60,161,902 | 6.68 × 10⁻⁵⁹ | 58.2 |
| rs13021737 | TMEM18 | 2 | 632,348 | 5.44 × 10⁻⁵⁴ | 53.3 |
| rs13130484 | GNPDA2 | 4 | 45,173,674 | 8.01 × 10⁻⁴¹ | 40.1 |
| rs543874 | SEC16B | 1 | 177,920,345 | 2.29 × 10⁻⁴⁰ | 39.6 |
| rs943005 | TFAP2B | 6 | 50,898,107 | 4.52 × 10⁻³¹ | 30.3 |
| rs11030104 | — | 11 | 27,662,970 | 6.66 × 10⁻³⁰ | 29.2 |
| rs7531118 | — | 1 | 72,371,556 | 1.88 × 10⁻²⁸ | 27.7 |

Because the table and the plot share
[`highlight_top()`](https://loukesio.github.io/gwasplot/reference/highlight_top.md),
you can highlight the same markers in both:

``` r

hl <- highlight_top(top_n = 8)
gwas_manhattan(gwas_bmi, highlight = hl)   # figure
gwas_table(gwas_bmi, highlight = hl)       # matching table
```
