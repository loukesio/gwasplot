# gwasplot

<!-- badges: start -->
[![R-CMD-check](https://github.com/loukesio/gwasplot/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/loukesio/gwasplot/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/loukesio/gwasplot/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/loukesio/gwasplot/actions/workflows/pkgdown.yaml)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE.md)
<!-- badges: end -->

**gwasplot** turns a table of GWAS results into Manhattan, Q-Q, regional, LD and
circular plots where the signal is easy to see: the genome in grey, everything above the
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

## Check the p-values

```r
gwas_qq(my_gwas)
```

<img src="man/figures/qq.png" width="430" alt="Q-Q plot of 2.5 million body mass index p-values. Observed values rise far above the dashed diagonal; lambda is 1.11.">

The dashed diagonal is what chance gives. λ is the genomic inflation factor, also
available from `gwas_lambda()`. A Q-Q plot needs **every** p-value, so this figure
uses the full study, not the thinned `gwas_bmi`.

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

## Separate known from novel loci

Give `known` a list of variants already reported, such as a GWAS Catalog download.
Loci within 500 kb of one of them are **known**; the rest are **novel**.

```r
gwas_manhattan(gwas_bmi, known = bmi_known,
               highlight = highlight_top(top_n = 4, by = "status"))
```

![Manhattan plot of body mass index with 29 known loci in dark blue, including the tallest towers, and 59 novel loci in magenta, all of them much lower. Known loci have outlined labels and novel loci have filled labels.](man/figures/known.png)

`bmi_known` holds the 32 loci of the
[2010 study](https://doi.org/10.1038/ng.686). "Novel" means only that nothing in
your list is close by, so use a complete and recent list for real claims.
`gwas_known(gwas_bmi, bmi_known)` returns the same result as a table, with the
nearest known variant and its distance.

## Zoom into one locus

```r
gwas_chromosome(
  gwas_bmi, chr = 16, xlim = c(53.2e6, 54.4e6),
  highlight = highlight_top(genes = "FTO"), label_by = "both",
  title = "The FTO signal is one narrow block"
)
```

![Regional plot of chromosome 16 from 53.2 to 54.4 Mb. Magenta SNPs form one narrow tower near 53.8 Mb, topped by rs1421085 at FTO.](man/figures/chromosome.png)

## Tell the whole story of a locus

`gwas_locus()` puts the genome, the chromosome, the SNPs, the genes and the linkage disequilibrium
(LD) on one page. SNPs are coloured by their LD with the lead SNP, on the same scale
as the triangle.

```r
gwas_locus(
  fto_locus$gwas, chr = 16, xlim = c(53.69e6, 53.91e6),
  genes  = fto_locus$genes,   # gene track
  ld     = fto_locus$ld,      # LD triangle
  genome = gwas_bmi,          # Manhattan plot on top
  bands  = hg38_bands,        # chromosome ideogram
  highlight_genes = "FTO", label_by = "both"
)
```

<img src="man/figures/locus.png" width="760" alt="Five stacked panels for FTO: a genome-wide Manhattan plot with a wedge opening from chromosome 16; an ideogram of that chromosome with band q12.2 marked; the SNPs near 53.8 Mb, dark where they are in strong LD with rs1421085; a gene track with RPGRIP1L and FTO; and an LD triangle whose darkest block sits under the signal.">

Leave out any part you do not have, or draw one part alone:

| Plot | Function | You need |
|---|---|---|
| Ideogram | `gwas_ideogram(16, mark = c(53.69e6, 53.91e6))` | nothing for human GRCh38; else chromosome lengths or a UCSC band table |
| Gene track | `gwas_genes(genes)` | `gene`, `start`, `end`; optional `strand` and exon rows |
| LD triangle | `gwas_ld(ld, data)` | an r² matrix, for example `ld_r2(genotypes)` |

Use LD from a population that matches your study. `fto_locus` has the LD of 503
European samples from the 1000 Genomes Project.

Add `interactive = TRUE` and the panels answer each other: hover a SNP and its line
to the LD triangle lights up too.

## Tie peaks to other plots

`gwas_anchors()` tells you where a marker sits in a plot. Hand the positions to
[ggweave](https://github.com/loukesio/ggweave) and it draws a thread from each peak
to any ggplot that shows the same gene: a zoom, a network, an expression plot.

```r
# pak::pak("loukesio/ggweave")
library(ggweave)
fto <- highlight_top(genes = "FTO")

canvas("AAB") |>
  place("A", gwas_manhattan(gwas_bmi, highlight = fto),
        anchors = gwas_anchors(gwas_bmi, fto, id = "gene")) |>
  place("B", gwas_chromosome(gwas_bmi, chr = 16, xlim = c(53.4e6, 54.2e6), highlight = fto),
        anchors = gwas_anchors(gwas_bmi, fto, plot = "chromosome", id = "gene")) |>
  connect("A", "B") |>
  draw_canvas()
```

The same idea with three genes ([code](data-raw/make_figures.R)):

![A Manhattan plot of body mass index above three regional plots. Blue threads join the TMEM18, FTO and MC4R peaks to their own zoomed panels.](man/figures/weave.png)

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
gwas_locus(fto_locus$gwas, chr = 16, ld = fto_locus$ld, interactive = TRUE)

# Draw the background as one bitmap; significant SNPs stay sharp (needs scattermore)
gwas_manhattan(my_gwas, big_data = TRUE)

# Both: only the significant and highlighted SNPs respond to the mouse
gwas_manhattan(my_gwas, big_data = TRUE, interactive = TRUE)
```

Try the interactive plots in the
[Get started guide](https://loukesio.github.io/gwasplot/articles/gwasplot.html).

## How it compares

Most of these plots exist somewhere in R. gwasplot puts them in one package, in one
style, from one table.

| | gwasplot | [qqman](https://cran.r-project.org/package=qqman) | [CMplot](https://cran.r-project.org/package=CMplot) | [topr](https://cran.r-project.org/package=topr) | [locuszoomr](https://cran.r-project.org/package=locuszoomr) | [karyoploteR](https://bioconductor.org/packages/karyoploteR) |
|---|:-:|:-:|:-:|:-:|:-:|:-:|
| Manhattan plot | ✓ | ✓ | ✓ | ✓ | in its browser app | ✓ |
| Q-Q plot | ✓ | ✓ | ✓ | ✓ | – | – |
| Circular, several traits | ✓ | – | ✓ | – | – | – |
| Known and novel loci, coloured and counted | ✓ | – | – | – | – | – |
| Locus with gene track | ✓ | – | – | ✓ | ✓ | ✓ |
| SNPs coloured by LD | ✓ | – | – | ✓ | ✓ | – |
| LD triangle under the locus | ✓ | – | – | – | – | – |
| Chromosome ideogram | ✓ | – | – | – | – | ✓ |
| Interactive | ✓ | – | – | – | ✓ | – |

A dash means that we did not find it as a built-in feature in the package's reference
manual in December 2026. Please [open an issue](https://github.com/loukesio/gwasplot/issues)
if we missed something.

**Choose another package when** you want LD, genes and recombination rates fetched for
you (locuszoomr), many kinds of genomic tracks along chromosomes (karyoploteR), or a
stable, long-established tool for a quick look (qqman). gwasplot is young, and you
supply the LD and the genes yourself. For LD triangles alone there is also
[LDheatmap](https://cran.r-project.org/package=LDheatmap), and for interactive
Manhattan and Q-Q plots
[manhattanly](https://cran.r-project.org/package=manhattanly).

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
197–206, GWAS Catalog GCST002783. LD: 1000 Genomes Project 30x data,
[Byrska-Bishop et al. (2022)](https://doi.org/10.1016/j.cell.2022.08.004). Genes: Ensembl.

MIT © gwasplot authors
