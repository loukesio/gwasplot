# gwasplot

**gwasplot** turns a table of GWAS results into Manhattan, Q-Q,
regional, LD and circular plots where the signal is easy to see: the
genome in grey, everything above the significance line in colour, and
one label per locus. Every static plot is a ggplot, so you can keep
adding layers, labels and themes.

## Install

``` r

# install.packages("pak")
pak::pak("loukesio/gwasplot")
```

![Manhattan plot of body mass index: grey dots along chromosomes 1 to
22, with SNPs above a dashed line at 5e-8 in magenta. The axis is cut at
65, and FTO on chromosome 16 is a triangle marked 158; MC4R, TMEM18,
GNPDA2 and TFAP2B are also named.](reference/figures/manhattan.png)

Manhattan plot of body mass index: grey dots along chromosomes 1 to 22,
with SNPs above a dashed line at 5e-8 in magenta. The axis is cut at 65,
and FTO on chromosome 16 is a triangle marked 158; MC4R, TMEM18, GNPDA2
and TFAP2B are also named.

## What you need

**One table, one row per SNP, three columns:** chromosome, position and
p-value. A SNP name is useful, and `gene` is optional: fill it in for
the SNPs you want to name.

This is `gwas_bmi`, the real data behind most plots on this page:

| SNP        | **CHR** |  **POS** |     **P** | gene   |
|------------|--------:|---------:|----------:|--------|
| rs3753348  |       1 |  1208277 |      0.94 |        |
| rs12044597 |       1 |  1777362 |  1.01e-06 |        |
| rs13021737 |       2 |   632348 |  5.44e-54 | TMEM18 |
| rs1421085  |      16 | 53767042 | 2.17e-158 | FTO    |
| …          |         |          |           |        |

**From your file to a plot takes three lines:**

``` r

library(gwasplot)

my_gwas <- data.table::fread("my_results.txt")   # or read.csv(), readr::read_tsv(), ...
gwas_manhattan(my_gwas)
```

You rarely need to rename columns. Result files from PLINK, REGENIE,
SAIGE, BOLT-LMM, GCTA, GEMMA, GAPIT, TASSEL and the GWAS Catalog are
recognised. For anything else, say which column is which:

``` r

my_gwas <- validate_gwas(my_gwas, chr = "chromosome_id", p = "my_pvalue")
```

Every section below starts with the table its function needs. Columns in
**bold** are required. Positions in all tables must come from the same
genome build; the examples use GRCh38.

| Function | Tables you give it |
|----|----|
| [`gwas_manhattan()`](https://loukesio.github.io/gwasplot/reference/gwas_manhattan.md), [`gwas_qq()`](https://loukesio.github.io/gwasplot/reference/gwas_qq.md), [`gwas_chromosome()`](https://loukesio.github.io/gwasplot/reference/gwas_chromosome.md), [`gwas_zoom()`](https://loukesio.github.io/gwasplot/reference/gwas_zoom.md), [`gwas_circular()`](https://loukesio.github.io/gwasplot/reference/gwas_circular.md), [`gwas_table()`](https://loukesio.github.io/gwasplot/reference/gwas_table.md) | [GWAS](#what-you-need) |
| `gwas_manhattan(known = )`, [`gwas_known()`](https://loukesio.github.io/gwasplot/reference/gwas_known.md) | GWAS + [known loci](#separate-known-from-novel-loci) |
| [`gwas_locus()`](https://loukesio.github.io/gwasplot/reference/gwas_locus.md) | GWAS + any of [genes](#genes), [LD](#linkage-disequilibrium), [bands](#chromosome-bands) |
| [`gwas_genes()`](https://loukesio.github.io/gwasplot/reference/gwas_genes.md) | [genes](#genes) |
| [`gwas_ld()`](https://loukesio.github.io/gwasplot/reference/gwas_ld.md) | [LD](#linkage-disequilibrium) |
| [`gwas_ideogram()`](https://loukesio.github.io/gwasplot/reference/gwas_ideogram.md) | [bands](#chromosome-bands); human bands are included |

## Start with one line

**Data:** the GWAS table. Without a `SNP` column, SNPs are named by
position, such as `16:53767042`.

| SNP       | **CHR** |  **POS** |     **P** | gene |
|-----------|--------:|---------:|----------:|------|
| rs1421085 |      16 | 53767042 | 2.17e-158 | FTO  |
| rs6567160 |      18 | 60161902 |  6.68e-59 | MC4R |

The package ships with real results for body mass index ([Locke et
al. 2015](https://doi.org/10.1038/nature14177)), thinned to 58,406 SNPs.

``` r

library(gwasplot)

gwas_manhattan(gwas_bmi)
```

![The same Manhattan plot without title or gene
names.](reference/figures/manhattan-quick.png)

The same Manhattan plot without title or gene names.

Without any settings you get:

- SNPs that pass 5 × 10⁻⁸ in colour, and the rest in two greys by
  chromosome;
- a larger, ringed dot on the **lead SNP** of each locus, the strongest
  within 500 kb;
- the threshold written next to its line.

## Check the p-values

**Data:** the GWAS table, with **all** SNPs of the study and not only
the significant ones.

| SNP        | **CHR** | **POS** |    **P** |
|------------|--------:|--------:|---------:|
| rs3753348  |       1 | 1208277 |     0.94 |
| rs12044597 |       1 | 1777362 | 1.01e-06 |

``` r

gwas_qq(my_gwas)
```

![Q-Q plot of 2.5 million body mass index p-values. Observed values rise
far above the dashed diagonal; lambda is
1.11.](reference/figures/qq.png)

The dashed diagonal is what chance gives. λ is the genomic inflation
factor, also available from
[`gwas_lambda()`](https://loukesio.github.io/gwasplot/reference/gwas_lambda.md).
A Q-Q plot needs **every** p-value, so this figure uses the full study,
not the thinned `gwas_bmi`.

### Is my Q-Q plot good or bad?

Compare it with these four. We simulated them, so we know the truth:

``` r

gwas_qq(qq_examples, panels = TRUE, ymax = 8)
```

![Four Q-Q plots. Good: dots follow the diagonal and only the tail
rises, lambda 1.00. In between: dots leave the diagonal a little early,
lambda 1.10. Inflated: the whole line rises from the start, lambda 2.23.
Deflated: the whole line stays below the diagonal, lambda
0.45.](reference/figures/qq-examples.png)

`ymax` cuts the axis, and SNPs beyond it become triangles. It shows the
lower part of the curve, where inflation starts, that one huge locus
would otherwise squash.

|  | What you see | What it means | What to do |
|----|----|----|----|
| **Good** | On the diagonal, then a tail that lifts off | Most SNPs do nothing and a few have a real effect | Go on to the Manhattan plot |
| **In between** | Leaves the diagonal a little early. Easy to miss by eye; λ shows it | Many tiny real effects, **or** mild confounding. The plot cannot tell which | Check your covariates; LD score regression can separate the two |
| **Inflated** | Leaves the diagonal from the start | Something affects every SNP: population structure, relatives, batch effects | Do not trust the hits. Add principal components or use a mixed model |
| **Deflated** | Stays below the diagonal | The test is too strict, for example corrected twice | Check the model; you are missing real loci |

In the inflated study **no SNP has any effect**, yet three pass 5 ×
10⁻⁸. We mixed two populations and ignored it. After adjusting for
population, λ falls from 2.23 to 1.00 and all three disappear.

### What is λ?

λ asks whether the **middle SNP** of your study behaves as chance
predicts. Most SNPs have no effect, so the middle one should have a
p-value of 0.5.

1.  Take the median p-value.
2.  Turn it into a χ² statistic. A p-value of 0.5 gives 0.455.
3.  Divide by 0.455. The result is λ.

| Study      | Median p | Median χ² | λ = χ² / 0.455 |
|------------|---------:|----------:|---------------:|
| Good       |    0.500 |     0.455 |           1.00 |
| In between |    0.478 |     0.502 |           1.10 |
| Inflated   |    0.314 |     1.014 |           2.23 |
| Deflated   |    0.651 |     0.205 |           0.45 |

λ looks only at the middle, so a few strong loci do not change it. There
is no fixed cut-off: with many tiny real effects, λ grows as the study
gets larger. The body mass index study above has λ = 1.11 with up to
339,224 people. Read λ together with the shape of the plot. ([Devlin &
Roeder 1999](https://doi.org/10.1111/j.0006-341x.1999.00997.x);
[Bulik-Sullivan et al. 2015](https://doi.org/10.1038/ng.3211))

## Name the loci that matter

[`highlight_top()`](https://loukesio.github.io/gwasplot/reference/highlight_top.md)
chooses what to label. This is the code for the figure at the top:

``` r

five <- highlight_top(genes = c("FTO", "MC4R", "TMEM18", "GNPDA2", "TFAP2B"))

gwas_manhattan(
  gwas_bmi,
  highlight = five,
  ymax      = 65,       # zoom in: cut the axis here
  title     = "Dozens of loci are linked to body mass index",
  subtitle  = "Each dot is one SNP. Coloured dots pass the dashed line.\nThe axis is cut at 65; the triangle is FTO, at 158."
)
```

| To label | Use |
|----|----|
| the six strongest loci | `highlight_top(top_n = 6)` |
| every locus above the line | `highlight_top(threshold = 5e-8)` |
| the best locus on each chromosome | `highlight_top(top_n = 1, by = "CHR")` |
| SNPs or genes you choose | `highlight_top(snps = "rs1421085", genes = "MC4R")` |

**Zoom in with `ymax`.** One huge locus flattens all the others. `ymax`
cuts the axis, and anything taller becomes a triangle labelled with its
real value.

Add `label_by = "both"` to write the SNP name under the gene.

`top_n` counts loci, not SNPs, so six labels never pile up on one peak.
Loci are separated by distance (`window = 5e5`), not by linkage
disequilibrium.

## Separate known from novel loci

**Data:** the GWAS table, plus a table of the loci already reported, one
row each:

| SNP       | **CHR** |  **POS** |
|-----------|--------:|---------:|
| rs2867125 |       2 |   622827 |
| rs1558902 |      16 | 53769662 |
| rs571312  |      18 | 60172536 |

A plain list of names, `known = c("rs2867125", "rs1558902")`, also works
for SNPs that are in your GWAS table.

Give `known` a list of variants already reported, such as a GWAS Catalog
download. Loci within 500 kb of one of them are **known**; the rest are
**novel**.

``` r

gwas_manhattan(
  gwas_bmi, known = bmi_known, ymax = 65,
  highlight = highlight_top(genes = c("FTO", "MC4R", "TMEM18"),
                            snps  = c("rs7550711", "rs12286929", "rs12429545"))
)
```

To name the strongest loci of each kind instead, use
`highlight_top(top_n = 3, by = "status")`.

![Manhattan plot of body mass index with 29 known loci in dark blue,
including the tallest towers, and 59 novel loci in magenta, all of them
much lower. Known loci have outlined labels and novel loci have filled
labels.](reference/figures/known.png)

Manhattan plot of body mass index with 29 known loci in dark blue,
including the tallest towers, and 59 novel loci in magenta, all of them
much lower. Known loci have outlined labels and novel loci have filled
labels.

`bmi_known` holds the 32 loci of the [2010
study](https://doi.org/10.1038/ng.686). “Novel” means only that nothing
in your list is close by, so use a complete and recent list for real
claims. `gwas_known(gwas_bmi, bmi_known)` returns the same result as a
table, with the nearest known variant and its distance.

## Zoom into one locus

**Data:** the GWAS table. You add the chromosome and, if you like, a
window in base pairs.

| SNP       | **CHR** |  **POS** |     **P** | gene |
|-----------|--------:|---------:|----------:|------|
| rs9940700 |      16 | 53761497 |     0.151 |      |
| rs1421085 |      16 | 53767042 | 2.17e-158 | FTO  |

``` r

gwas_chromosome(
  gwas_bmi, chr = 16, xlim = c(53.65e6, 53.95e6),
  highlight = highlight_top(genes = "FTO"), label_by = "both",
  title = "The FTO signal is one narrow block"
)
```

![Regional plot of chromosome 16 from 53.65 to 53.95 Mb. Magenta SNPs
form one narrow tower near 53.8 Mb, topped by rs1421085 at
FTO.](reference/figures/chromosome.png)

Regional plot of chromosome 16 from 53.65 to 53.95 Mb. Magenta SNPs form
one narrow tower near 53.8 Mb, topped by rs1421085 at FTO.

## Tell the whole story of a locus

**Data:** the GWAS table of the region. Add any of the three tables
[below](#genes); each one adds a panel.

[`gwas_locus()`](https://loukesio.github.io/gwasplot/reference/gwas_locus.md)
puts the genome, the chromosome, the SNPs, the genes and the linkage
disequilibrium (LD) on one page. SNPs are coloured by their LD with the
lead SNP, on the same scale as the triangle.

``` r

gwas_locus(
  fto_locus$gwas, chr = 16, xlim = c(53.69e6, 53.91e6),
  genes  = fto_locus$genes,   # gene track
  ld     = fto_locus$ld,      # LD triangle
  genome = gwas_bmi,          # Manhattan plot on top
  bands  = hg38_bands,        # chromosome ideogram
  highlight_genes = "FTO", label_by = "both"
)
```

![Five stacked panels for FTO: a genome-wide Manhattan plot with a wedge
opening from chromosome 16; an ideogram of that chromosome with band
q12.2 marked; the SNPs near 53.8 Mb, dark where they are in strong LD
with rs1421085; a gene track with RPGRIP1L and FTO; and an LD triangle
whose darkest block sits under the signal.](reference/figures/locus.png)

Use LD from a population that matches your study. `fto_locus` has the LD
of 503 European samples from the 1000 Genomes Project.

### Genes

One row per gene. Extra rows with type `exon` draw the exons, and
`strand` draws the arrow. This is `fto_locus$genes`; draw it alone with
`gwas_genes(fto_locus$genes)`.

| **gene** | **start** |  **end** | strand | type |
|----------|----------:|---------:|:------:|------|
| FTO      |  53701692 | 54158512 |   \+   | gene |
| FTO      |  53704156 | 53704229 |   \+   | exon |
| FTO      |  53810140 | 53810217 |   \+   | exon |

### Linkage disequilibrium

A matrix of r² between 0 and 1, with the SNP names on both sides. They
must match the `SNP` column of the GWAS table. This is `fto_locus$ld`;
draw it alone with `gwas_ld(fto_locus$ld)`.

|                | rs1421085 | rs9939609 | rs17192524 |
|----------------|----------:|----------:|-----------:|
| **rs1421085**  |      1.00 |      0.92 |       0.00 |
| **rs9939609**  |      0.92 |      1.00 |       0.00 |
| **rs17192524** |      0.00 |      0.00 |       1.00 |

No matrix yet?
[`ld_r2()`](https://loukesio.github.io/gwasplot/reference/ld_r2.md)
computes it from genotypes: one row per sample, one column per SNP,
counting alleles as 0, 1 or 2.

| rs1 | rs2 |
|----:|----:|
|   0 |   0 |
|   1 |   1 |
|   2 |   2 |
|   1 |   2 |

### Chromosome bands

Human bands are included as `hg38_bands`; draw one chromosome with
`gwas_ideogram(16)`.

| **chr** | **start** |  **end** | band  | stain  |
|---------|----------:|---------:|-------|--------|
| 16      |  47000000 | 52600000 | q12.1 | gneg   |
| 16      |  52600000 | 56000000 | q12.2 | gpos50 |

For other species, one row per chromosome with its length is enough:

| **chr** | **start** |   **end** |
|---------|----------:|----------:|
| 4       |         0 | 250000000 |

Add `interactive = TRUE` and the panels answer each other; see [Hover
for details](#hover-for-details).

## Zoom into several loci at once

**Data:** the GWAS table. `gene` gives each panel its name; without it
you get the SNP name.

| SNP        | **CHR** |  **POS** |    **P** | gene   |
|------------|--------:|---------:|---------:|--------|
| rs13021737 |       2 |   632348 | 5.44e-54 | TMEM18 |
| rs6567160  |      18 | 60161902 | 6.68e-59 | MC4R   |

Each peak opens onto its own panel below. The panels follow genome order
and share one y axis, so you can compare them directly.

``` r

gwas_zoom(
  gwas_bmi, highlight_top(genes = c("TMEM18", "GNPDA2", "MC4R")), ymax = 65,
  title = "Three strong loci for body mass index, up close"
)
```

![A Manhattan plot of body mass index with shaded wedges opening from
the TMEM18, GNPDA2 and MC4R peaks onto three zoomed panels
below.](reference/figures/zoom.png)

A Manhattan plot of body mass index with shaded wedges opening from the
TMEM18, GNPDA2 and MC4R peaks onto three zoomed panels below.

`gwas_zoom(gwas_bmi)` picks the three strongest loci for you.

## Go around a circle

**Data:** the GWAS table. For several rings, stack the studies on top of
each other and say in `trait` which rows belong to which. This is
`gwas_multi`:

| SNP    | **CHR** |  **POS** |    **P** | gene      | trait   |
|--------|--------:|---------:|---------:|-----------|---------|
| rs4052 |      17 | 85127067 | 7.22e-19 | GENE17340 | height  |
| rs3623 |      15 | 87869323 | 2.71e-17 | GENE15351 | bmi     |
| rs801  |       3 | 92086227 | 2.35e-22 | GENE03368 | glucose |

One strong locus can flatten all the others. `ymax` caps the scale, and
anything beyond it becomes a triangle at the edge.

``` r

gwas_circular(gwas_bmi, ymax = 60, highlight = five)
```

![Circular Manhattan plot of body mass index. Magenta towers rise
outwards from a grey ring of chromosomes; FTO is a triangle at the outer
edge because it exceeds the cap of
60.](reference/figures/circular-single.png)

With a `trait` column, each trait gets its own ring and colour:

``` r

gwas_circular(gwas_multi, highlight = highlight_top(top_n = 1, by = "trait"))
```

![Circular plot with three rings, one per simulated trait. Each ring has
a pale background, a dashed threshold and full-colour peaks, with the
strongest locus per trait named.](reference/figures/circular-multi.png)

`gwas_multi` is simulated.

## Make a matching table

**Data:** the GWAS table.

| SNP       | **CHR** |  **POS** |     **P** | gene |
|-----------|--------:|---------:|----------:|------|
| rs1421085 |      16 | 53767042 | 2.17e-158 | FTO  |
| rs6567160 |      18 | 60161902 |  6.68e-59 | MC4R |

[`gwas_table()`](https://loukesio.github.io/gwasplot/reference/gwas_table.md)
takes the same `highlight` as the plots, so the figure and the table
always agree.
[`gwas_top()`](https://loukesio.github.io/gwasplot/reference/gwas_top.md)
returns the same rows as a plain tibble.

``` r

gwas_table(gwas_bmi, highlight = highlight_top(top_n = 8),
           title = "Eight strongest loci for body mass index")
```

![Table of the eight strongest loci with SNP, gene, chromosome, position
and p-value, led by rs1421085 at FTO.](reference/figures/table.png)

## Plot millions of SNPs

Drawing millions of separate dots is slow and makes huge files. With
`big_data = TRUE`, gwasplot draws the grey background as **one image**
and keeps the lines, the labels and the significant SNPs as sharp shapes
on top. **No SNP is dropped.**

``` r

# install.packages("scattermore")
gwas_manhattan(my_gwas, big_data = TRUE)   # the figure adds ymax = 65
```

![Manhattan plot of all 2.5 million SNPs of the body mass index study.
The grey background is one image; the magenta significant SNPs are sharp
dots.](reference/figures/big-data.png)

Manhattan plot of all 2.5 million SNPs of the body mass index study. The
grey background is one image; the magenta significant SNPs are sharp
dots.

This is the full body mass index study, 2.5 million SNPs. Time to draw
and save it, and file size:

|                    |          PNG |              PDF |
|--------------------|-------------:|-----------------:|
| Every SNP as a dot | 30 s, 0.1 MB | 76 s, **119 MB** |
| `big_data = TRUE`  |  6 s, 0.1 MB |  6 s, **0.2 MB** |

Measured once on a Mac, at 11 × 4.2 inches; your times will differ.

- It works in
  [`gwas_manhattan()`](https://loukesio.github.io/gwasplot/reference/gwas_manhattan.md)
  and
  [`gwas_circular()`](https://loukesio.github.io/gwasplot/reference/gwas_circular.md).
- For a sharper background in large prints, raise the image size in
  pixels: `options(gwasplot.raster_pixels = c(6000, 2500))`.
- If you need a smaller **table** instead,
  [`thin_gwas()`](https://loukesio.github.io/gwasplot/reference/thin_gwas.md)
  keeps every SNP with p ≤ 0.01 and samples the rest. Do not use a
  thinned table for a Q-Q plot.

## Hover for details

``` r

# SNP, gene, position and p-value under the mouse (needs ggiraph)
gwas_manhattan(gwas_example, interactive = TRUE)
gwas_locus(fto_locus$gwas, chr = 16, ld = fto_locus$ld, interactive = TRUE)

# Millions of SNPs: only the significant and highlighted ones respond
gwas_manhattan(my_gwas, big_data = TRUE, interactive = TRUE)
```

![A mouse moves over the Manhattan plot. A box with the gene, SNP,
position and p-value opens at TMEM18, GNPDA2, FTO and
MC4R.](reference/figures/interactive-manhattan.gif)

A mouse moves over the Manhattan plot. A box with the gene, SNP,
position and p-value opens at TMEM18, GNPDA2, FTO and MC4R.

In
[`gwas_locus()`](https://loukesio.github.io/gwasplot/reference/gwas_locus.md),
the panels answer each other. Hover a SNP, and its line to the LD
triangle lights up too:

![A mouse moves over three SNPs near FTO. Each opens a box with its
p-value and its LD with the lead SNP, and its line down to the LD
triangle turns black.](reference/figures/interactive-locus.gif)

A mouse moves over three SNPs near FTO. Each opens a box with its
p-value and its LD with the lead SNP, and its line down to the LD
triangle turns black.

Try the interactive plots yourself in the [Get started
guide](https://loukesio.github.io/gwasplot/articles/gwasplot.html).

## How it compares

Most of these plots exist somewhere in R. gwasplot puts them in one
package, in one style, from one table.

|  | gwasplot | [qqman](https://cran.r-project.org/package=qqman) | [CMplot](https://cran.r-project.org/package=CMplot) | [topr](https://cran.r-project.org/package=topr) | [locuszoomr](https://cran.r-project.org/package=locuszoomr) | [karyoploteR](https://bioconductor.org/packages/karyoploteR) |
|----|:--:|:--:|:--:|:--:|:--:|:--:|
| Manhattan plot | ✓ | ✓ | ✓ | ✓ | in its browser app | ✓ |
| Q-Q plot | ✓ | ✓ | ✓ | ✓ | – | – |
| Circular, several traits | ✓ | – | ✓ | – | – | – |
| Known and novel loci, coloured and counted | ✓ | – | – | – | – | – |
| Locus with gene track | ✓ | – | – | ✓ | ✓ | ✓ |
| SNPs coloured by LD | ✓ | – | – | ✓ | ✓ | – |
| LD triangle under the locus | ✓ | – | – | – | – | – |
| Chromosome ideogram | ✓ | – | – | – | – | ✓ |
| Interactive | ✓ | – | – | – | ✓ | – |

A dash means that we did not find it as a built-in feature in the
package’s reference manual in December 2026. Please [open an
issue](https://github.com/loukesio/gwasplot/issues) if we missed
something.

**Choose another package when** you want LD, genes and recombination
rates fetched for you (locuszoomr), many kinds of genomic tracks along
chromosomes (karyoploteR), or a stable, long-established tool for a
quick look (qqman). gwasplot is young, and you supply the LD and the
genes yourself. For LD triangles alone there is also
[LDheatmap](https://cran.r-project.org/package=LDheatmap), and for
interactive Manhattan and Q-Q plots
[manhattanly](https://cran.r-project.org/package=manhattanly).

## Change the look

``` r

gwas_manhattan(gwas_bmi,
               colors = c("#7A8FA6", "#BFCBD8"),   # chromosome shades
               significant_color = "#013D5A",      # above the line
               highlight_color = "#B26A00",        # highlighted loci
               suggestive = 1e-5)                  # add a second line

options(gwasplot.family = "Roboto Condensed")      # one font for every plot
```

## More

- [Documentation](https://loukesio.github.io/gwasplot/) and
  [changes](https://loukesio.github.io/gwasplot/NEWS.md)
- [Report a problem](https://github.com/loukesio/gwasplot/issues)
- [ggvolc](https://github.com/loukesio/ggvolc), the sister package for
  volcano plots

Body mass index data: GIANT consortium, Locke et al. (2015), *Nature*
518, 197–206, GWAS Catalog GCST002783. LD: 1000 Genomes Project 30x
data, [Byrska-Bishop et
al. (2022)](https://doi.org/10.1016/j.cell.2022.08.004). Genes: Ensembl.

Logo: inspired by the New York artist [Jean-Michel
Basquiat](https://en.wikipedia.org/wiki/Jean-Michel_Basquiat), with the
skyline of Manhattan standing in for a Manhattan plot.

MIT © gwasplot authors
