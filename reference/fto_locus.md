# The FTO locus: association, linkage disequilibrium and genes

Everything needed to draw one locus with
[`gwas_locus()`](https://loukesio.github.io/gwasplot/reference/gwas_locus.md):
chromosome 16, 53.45 to 54.15 Mb (GRCh38), around the strongest signal
for body mass index.

## Usage

``` r
fto_locus
```

## Format

A list with three elements:

- gwas:

  Tibble of all SNPs tested in the region (`SNP`, `CHR`, `POS`, `P`,
  `gene`), from the same study as
  [gwas_bmi](https://loukesio.github.io/gwasplot/reference/gwas_bmi.md)
  but not thinned.

- ld:

  Matrix of \\r^2\\ between those SNPs, rounded to two decimals, from
  the phased haplotypes of the 503 European-ancestry samples of the 1000
  Genomes Project. A few tested SNPs have no match and are absent.

- genes:

  Data frame of protein-coding genes (`type` `"gene"`) and the exons of
  their canonical transcripts (`type` `"exon"`).

## Source

Association: Locke et al. (2015)
[doi:10.1038/nature14177](https://doi.org/10.1038/nature14177) . LD:
1000 Genomes 30x data, Byrska-Bishop et al. (2022)
[doi:10.1016/j.cell.2022.08.004](https://doi.org/10.1016/j.cell.2022.08.004)
. Genes: Ensembl. See `data-raw/fto_locus.R`.
