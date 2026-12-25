# gwasplot

<!-- badges: start -->
[![R-CMD-check](https://github.com/loukesio/gwasplot/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/loukesio/gwasplot/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/loukesio/gwasplot/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/loukesio/gwasplot/actions/workflows/pkgdown.yaml)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE.md)
<!-- badges: end -->

**gwasplot** turns a table of GWAS results into Manhattan, regional and circular
plots where the signal is easy to see: the genome in grey, everything above the
significance line in colour, and one label per locus. Every static plot is a
ggplot, so you can keep adding layers, labels and themes.

![Manhattan plot of body mass index: grey dots along chromosomes 1 to 22, with SNPs above a dashed line at 5e-8 in magenta. The tallest tower, FTO on chromosome 16, reaches about 158; MC4R, TMEM18, GNPDA2, SEC16B and TFAP2B are also named.](man/figures/manhattan.png)

## Install

```r
# install.packages("pak")
pak::pak("loukesio/gwasplot")
```

## Start with one line

The package ships with real results for body mass index
([Locke et al. 2015](https://doi.org/10.1038/nature14177)), thinned to 58,406 SNPs.

```r
library(gwasplot)

gwas_manhattan(gwas_bmi)
```

![The same Manhattan plot without title or gene names.](man/figures/manhattan-quick.png)

Without any settings you get:

- SNPs that pass 5 × 10⁻⁸ in colour, and the rest in two greys by chromosome;
- a larger, ringed dot on the **lead SNP** of each locus, the strongest within 500 kb;
- the threshold written next to its line.

## Name the loci that matter

`highlight_top()` chooses what to label. This is the code for the figure at the top:

```r
six <- highlight_top(genes = c("FTO", "MC4R", "TMEM18",
                               "GNPDA2", "SEC16B", "TFAP2B"))

gwas_manhattan(
  gwas_bmi,
  highlight = six,
  label_by  = "both",   # gene name and SNP id
  title     = "Dozens of loci are linked to body mass index, and FTO towers over them",
  subtitle  = "Each dot is one SNP. Coloured dots pass the dashed line; ringed dots lead their locus."
)
```

| To label | Use |
|---|---|
| the six strongest loci | `highlight_top(top_n = 6)` |
| every locus above the line | `highlight_top(threshold = 5e-8)` |
| the best locus on each chromosome | `highlight_top(top_n = 1, by = "CHR")` |
| SNPs or genes you choose | `highlight_top(snps = "rs1421085", genes = "MC4R")` |

`top_n` counts loci, not SNPs, so six labels never pile up on one peak. Loci are
separated by distance (`window = 5e5`), not by linkage disequilibrium.

## Zoom into one locus

```r
gwas_chromosome(
  gwas_bmi, chr = 16, xlim = c(53.2e6, 54.4e6),
  highlight = highlight_top(genes = "FTO"), label_by = "both",
  title = "The FTO signal is one narrow block"
)
```

![Regional plot of chromosome 16 from 53.2 to 54.4 Mb. Magenta SNPs form one narrow tower near 53.8 Mb, topped by rs1421085 at FTO.](man/figures/chromosome.png)

## Go around a circle

One strong locus can flatten all the others. `ymax` caps the scale, and anything
beyond it becomes a triangle at the edge.

```r
gwas_circular(gwas_bmi, ymax = 60, highlight = six)
```

<img src="man/figures/circular-single.png" width="620" alt="Circular Manhattan plot of body mass index. Magenta towers rise outwards from a grey ring of chromosomes; FTO is a triangle at the outer edge because it exceeds the cap of 60.">

With a `trait` column, each trait gets its own ring and colour:

```r
gwas_circular(gwas_multi, highlight = highlight_top(top_n = 1, by = "trait"))
```

<img src="man/figures/circular-multi.png" width="660" alt="Circular plot with three rings, one per simulated trait. Each ring has a pale background, a dashed threshold and full-colour peaks, with the strongest locus per trait named.">

`gwas_multi` is simulated.

## Make a matching table

`gwas_table()` takes the same `highlight` as the plots, so the figure and the
table always agree. `gwas_top()` returns the same rows as a plain tibble.

```r
gwas_table(gwas_bmi, highlight = highlight_top(top_n = 8),
           title = "Eight strongest loci for body mass index")
```

<img src="man/figures/table.png" width="480" alt="Table of the eight strongest loci with SNP, gene, chromosome, position and p-value, led by rs1421085 at FTO.">

## Hover, or plot millions of SNPs

```r
# Hover for SNP, gene, position and p-value (needs ggiraph)
gwas_manhattan(gwas_example, interactive = TRUE)

# Draw the background as one bitmap; significant SNPs stay sharp (needs scattermore)
gwas_manhattan(my_gwas, big_data = TRUE)

# Both: only the significant and highlighted SNPs respond to the mouse
gwas_manhattan(my_gwas, big_data = TRUE, interactive = TRUE)
```

Try the interactive plots in the
[Get started guide](https://loukesio.github.io/gwasplot/articles/gwasplot.html).

## Use your own data

You need a chromosome, a position and a p-value for each SNP. Common column
names such as `BP`, `chrom` or `pvalue` are recognised. For others, say which is which:

```r
my_gwas <- validate_gwas(results, chr = "chromosome_id", p = "P_BOLT_LMM")
```

Optional columns: a SNP id, `gene` for labels and `trait` for rings.

## Change the look

```r
gwas_manhattan(gwas_bmi,
               colors = c("#7A8FA6", "#BFCBD8"),   # chromosome shades
               significant_color = "#013D5A",      # above the line
               highlight_color = "#B26A00",        # highlighted loci
               suggestive = 1e-5)                  # add a second line

options(gwasplot.family = "Roboto Condensed")      # one font for every plot
```

## More

- [Documentation](https://loukesio.github.io/gwasplot/) and [changes](NEWS.md)
- [Report a problem](https://github.com/loukesio/gwasplot/issues)
- [ggvolc](https://github.com/loukesio/ggvolc), the sister package for volcano plots

Body mass index data: GIANT consortium, Locke et al. (2015), *Nature* 518,
197–206, GWAS Catalog GCST002783.

MIT © gwasplot authors
