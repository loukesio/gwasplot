# One locus in full: association, genes and LD

Stacks up to five views: the whole genome, the chromosome with its
bands, the SNPs of the locus, the genes, and the LD triangle. The last
three share one position axis. Give only what you have; each part is
optional except the association plot.

## Usage

``` r
gwas_locus(
  data,
  chr,
  xlim = NULL,
  genes = NULL,
  ld = NULL,
  genome = NULL,
  bands = NULL,
  lead = NULL,
  highlight_genes = NULL,
  threshold = 5e-08,
  max_snps = 120,
  label_by = c("SNP", "gene", "both"),
  interactive = FALSE,
  title = NULL,
  subtitle = NULL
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

  Base-pair window `c(start, end)`. By default 250 kb either side of the
  lead SNP.

- genes:

  Optional gene table; see
  [`gwas_genes()`](https://loukesio.github.io/gwasplot/reference/gwas_genes.md).

- ld:

  Optional square matrix of \\r^2\\; see
  [`gwas_ld()`](https://loukesio.github.io/gwasplot/reference/gwas_ld.md).

- genome:

  Optional GWAS table for the whole genome. When given, a Manhattan plot
  goes on top, with lines that open out onto the locus.

- bands:

  Optional chromosome bands, such as
  [hg38_bands](https://loukesio.github.io/gwasplot/reference/hg38_bands.md).
  Adds an ideogram with the locus marked; see
  [`gwas_ideogram()`](https://loukesio.github.io/gwasplot/reference/gwas_ideogram.md).

- lead:

  SNP id of the lead SNP. By default the strongest SNP in the window.

- highlight_genes:

  Names of genes to draw in the accent colour.

- threshold:

  Genome-wide significance p-value drawn as a dashed line (default
  `5e-8`) and written on the right-hand axis. Markers below this p-value
  get `significant_color`. Use `NULL` to omit both.

- max_snps:

  Largest number of SNPs in the LD triangle; see
  [`gwas_ld()`](https://loukesio.github.io/gwasplot/reference/gwas_ld.md).

- label_by:

  Text for the lead SNP: `"SNP"` (default), `"gene"` or `"both"`.

- interactive:

  Logical; if `TRUE`, return a ggiraph widget. Hover a SNP for its
  details, and its line to the LD triangle lights up with it.

- title, subtitle:

  Optional plot title and subtitle.

## Value

A patchwork object, or a
[`ggiraph::girafe()`](https://davidgohel.github.io/ggiraph/reference/girafe.html)
htmlwidget when `interactive = TRUE`. Requires the patchwork package.

## Details

With `ld`, SNPs are coloured by their \\r^2\\ with the lead SNP, on the
same scale as the triangle. SNPs without an LD value are drawn as
crosses.

## See also

[`gwas_chromosome()`](https://loukesio.github.io/gwasplot/reference/gwas_chromosome.md),
[`gwas_genes()`](https://loukesio.github.io/gwasplot/reference/gwas_genes.md),
[`gwas_ld()`](https://loukesio.github.io/gwasplot/reference/gwas_ld.md)

## Examples

``` r
if (requireNamespace("patchwork", quietly = TRUE)) {
  gwas_locus(fto_locus$gwas, chr = 16, genes = fto_locus$genes,
             ld = fto_locus$ld, bands = hg38_bands, highlight_genes = "FTO")
}
#> gwas_locus(): LD triangle shows 121 of 517 SNPs, evenly spread; see `max_snps`.
```
