# Package index

## Plots

The whole genome, one chromosome, and the check of the p-values.

- [`gwas_manhattan()`](https://loukesio.github.io/gwasplot/reference/gwas_manhattan.md)
  : Manhattan plot of GWAS results
- [`gwas_chromosome()`](https://loukesio.github.io/gwasplot/reference/gwas_chromosome.md)
  : Single-chromosome (regional) plot of GWAS results
- [`gwas_circular()`](https://loukesio.github.io/gwasplot/reference/gwas_circular.md)
  : Circular (CMplot-style) plot of GWAS results, with multiple trait
  rings
- [`gwas_qq()`](https://loukesio.github.io/gwasplot/reference/gwas_qq.md)
  : Q-Q plot of GWAS p-values

## One locus

Association, genes and linkage disequilibrium on one axis.

- [`gwas_zoom()`](https://loukesio.github.io/gwasplot/reference/gwas_zoom.md)
  : Zoom into several loci at once
- [`gwas_locus()`](https://loukesio.github.io/gwasplot/reference/gwas_locus.md)
  : One locus in full: association, genes and LD
- [`gwas_ideogram()`](https://loukesio.github.io/gwasplot/reference/gwas_ideogram.md)
  : Chromosome ideogram
- [`gwas_genes()`](https://loukesio.github.io/gwasplot/reference/gwas_genes.md)
  : Gene track
- [`gwas_ld()`](https://loukesio.github.io/gwasplot/reference/gwas_ld.md)
  : Triangle heat map of linkage disequilibrium

## Top markers and tables

Select, tabulate and highlight the strongest associations.

- [`highlight_top()`](https://loukesio.github.io/gwasplot/reference/highlight_top.md)
  : Specify which top markers to highlight
- [`gwas_top()`](https://loukesio.github.io/gwasplot/reference/gwas_top.md)
  : Extract the top GWAS markers as a tidy table
- [`gwas_table()`](https://loukesio.github.io/gwasplot/reference/gwas_table.md)
  : A formatted table of the top GWAS markers
- [`gwas_known()`](https://loukesio.github.io/gwasplot/reference/gwas_known.md)
  : Split loci into known and novel

## Large studies

Helpers for genome-wide data with millions of SNPs (see the “big_data”
argument on the plots).

- [`thin_gwas()`](https://loukesio.github.io/gwasplot/reference/thin_gwas.md)
  : Thin a large GWAS data frame for plotting

## Statistics

- [`gwas_lambda()`](https://loukesio.github.io/gwasplot/reference/gwas_lambda.md)
  : Genomic inflation factor
- [`ld_r2()`](https://loukesio.github.io/gwasplot/reference/ld_r2.md) :
  Linkage disequilibrium from genotypes

## Data contract and helpers

- [`validate_gwas()`](https://loukesio.github.io/gwasplot/reference/validate_gwas.md)
  : Validate and standardise a GWAS data frame
- [`order_chromosomes()`](https://loukesio.github.io/gwasplot/reference/order_chromosomes.md)
  : Order chromosome labels in natural genomic order
- [`simulate_gwas()`](https://loukesio.github.io/gwasplot/reference/simulate_gwas.md)
  : Simulate a GWAS summary-statistics data frame
- [`theme_gwasplot()`](https://loukesio.github.io/gwasplot/reference/theme_gwasplot.md)
  : A clean theme for gwasplot figures

## Example datasets

- [`gwas_bmi`](https://loukesio.github.io/gwasplot/reference/gwas_bmi.md)
  : Body mass index GWAS (GIANT, 2015)
- [`bmi_known`](https://loukesio.github.io/gwasplot/reference/bmi_known.md)
  : Body mass index loci known before 2015
- [`fto_locus`](https://loukesio.github.io/gwasplot/reference/fto_locus.md)
  : The FTO locus: association, linkage disequilibrium and genes
- [`gwas_example`](https://loukesio.github.io/gwasplot/reference/gwas_example.md)
  : Example single-trait GWAS results
- [`gwas_multi`](https://loukesio.github.io/gwasplot/reference/gwas_multi.md)
  : Example multi-trait GWAS results
- [`hg38_bands`](https://loukesio.github.io/gwasplot/reference/hg38_bands.md)
  : Chromosome bands of the human genome (GRCh38)
- [`qq_examples`](https://loukesio.github.io/gwasplot/reference/qq_examples.md)
  : Good and bad Q-Q plots
