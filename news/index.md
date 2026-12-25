# Changelog

## gwasplot 0.0.0.9000

### New plots

- [`gwas_qq()`](https://loukesio.github.io/gwasplot/reference/gwas_qq.md)
  draws a Q-Q plot with a confidence band and the genomic inflation
  factor, which
  [`gwas_lambda()`](https://loukesio.github.io/gwasplot/reference/gwas_lambda.md)
  also returns on its own. `panels = TRUE` gives each trait its own
  panel, and `ymax` cuts the axis to show where inflation starts.
- New dataset `qq_examples`: four simulated studies that show what good,
  in-between and bad Q-Q plots look like.
- [`gwas_genes()`](https://loukesio.github.io/gwasplot/reference/gwas_genes.md)
  draws a gene track with exons and direction.
- [`gwas_ld()`](https://loukesio.github.io/gwasplot/reference/gwas_ld.md)
  draws a triangle heat map of linkage disequilibrium, and
  [`ld_r2()`](https://loukesio.github.io/gwasplot/reference/ld_r2.md)
  computes r2 from genotypes.
- [`gwas_locus()`](https://loukesio.github.io/gwasplot/reference/gwas_locus.md)
  stacks the genome, the SNPs of one locus, its genes and its LD on one
  axis. SNPs are coloured by their LD with the lead SNP.
- [`gwas_ideogram()`](https://loukesio.github.io/gwasplot/reference/gwas_ideogram.md)
  draws a chromosome with its bands and marks a locus. In
  [`gwas_locus()`](https://loukesio.github.io/gwasplot/reference/gwas_locus.md),
  `bands = hg38_bands` adds it between the genome and the SNPs.
- These plots can be interactive, with larger text and tooltips than
  before. In
  [`gwas_locus()`](https://loukesio.github.io/gwasplot/reference/gwas_locus.md),
  hovering a SNP also lights up its line to the LD triangle.
- [`gwas_zoom()`](https://loukesio.github.io/gwasplot/reference/gwas_zoom.md)
  opens several peaks at once: a shaded wedge leads from each peak to
  its own panel below the genome.
- New dataset `hg38_bands`: chromosome bands of the human genome.
- [`gwas_manhattan()`](https://loukesio.github.io/gwasplot/reference/gwas_manhattan.md)
  gains `known`: give it the variants already reported, and known and
  novel loci get their own colours, boxed labels and a key with counts.
  [`gwas_known()`](https://loukesio.github.io/gwasplot/reference/gwas_known.md)
  returns the same result as a table.
- New dataset `fto_locus` with real association, LD and genes around
  FTO.
- [`gwas_manhattan()`](https://loukesio.github.io/gwasplot/reference/gwas_manhattan.md)
  and
  [`gwas_zoom()`](https://loukesio.github.io/gwasplot/reference/gwas_zoom.md)
  gain `ymax`, which zooms in by cutting the y axis. Taller peaks become
  triangles labelled with their real value.
- New dataset `bmi_known`: loci reported for body mass index in 2010.

### New look

- [`gwas_manhattan()`](https://loukesio.github.io/gwasplot/reference/gwas_manhattan.md),
  [`gwas_chromosome()`](https://loukesio.github.io/gwasplot/reference/gwas_chromosome.md)
  and
  [`gwas_circular()`](https://loukesio.github.io/gwasplot/reference/gwas_circular.md)
  now draw the background in greys and every marker above the
  genome-wide line in one accent colour. The lead marker of each locus
  is larger, with a white ring. See the new `significant_color` and
  `lead_window` arguments.
- The genome-wide line is dashed and its p-value is written on the
  right-hand axis. The suggestive line is off by default; use
  `suggestive = 1e-5` to add it.
- Labels are dark, sit above their peak, and can show the gene and the
  SNP id together with `label_by = "both"`. Markers without a gene show
  their SNP id.
- In multi-ring circular plots each trait’s background is a pale tint of
  its colour.

### Changed behaviour

- [`highlight_top()`](https://loukesio.github.io/gwasplot/reference/highlight_top.md)
  gains `window` (default 500 kb), so `top_n` and `threshold` return one
  marker per locus. This also affects
  [`gwas_top()`](https://loukesio.github.io/gwasplot/reference/gwas_top.md)
  and
  [`gwas_table()`](https://loukesio.github.io/gwasplot/reference/gwas_table.md).
  Use `window = NULL` for the previous behaviour.
- [`simulate_gwas()`](https://loukesio.github.io/gwasplot/reference/simulate_gwas.md)
  makes peaks that look like real loci, so `gwas_example` and
  `gwas_multi` have new values.

### Other

- New dataset `gwas_bmi`: real body-mass-index results from Locke et
  al. (2015).
- Static plots of large studies build faster: hover text is no longer
  prepared when nothing will show it.
- [`thin_gwas()`](https://loukesio.github.io/gwasplot/reference/thin_gwas.md)
  no longer mixes up bins of neighbouring chromosomes for positions
  beyond 100 Mb.

### Reading data

- [`validate_gwas()`](https://loukesio.github.io/gwasplot/reference/validate_gwas.md)
  now recognises files from REGENIE, SAIGE, BOLT-LMM and the GWAS
  Catalog, and reads `LOG10P` columns when there is no p-value column.
