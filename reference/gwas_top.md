# Extract the top GWAS markers as a tidy table

Returns the top hits selected by a
[`highlight_top()`](https://loukesio.github.io/gwasplot/reference/highlight_top.md)
specification, ordered by p-value, with a `neg_log10_p` column added.
This is the data behind
[`gwas_table()`](https://loukesio.github.io/gwasplot/reference/gwas_table.md)
and uses the same selection logic as the plots' `highlight` argument, so
a table and a figure can be kept perfectly in sync.

## Usage

``` r
gwas_top(data, highlight = highlight_top(top_n = 10), columns = NULL)
```

## Arguments

- data:

  A GWAS data frame (passed through
  [`validate_gwas()`](https://loukesio.github.io/gwasplot/reference/validate_gwas.md)).

- highlight:

  A
  [`highlight_top()`](https://loukesio.github.io/gwasplot/reference/highlight_top.md)
  spec, or a single number (`top_n`). Defaults to the 10 strongest loci,
  one marker each.

- columns:

  Optional character vector of columns to keep (and order). By default
  keeps `SNP`, `gene`, `trait`, `CHR`, `POS`, `P`, `neg_log10_p` when
  present.

## Value

A [tibble](https://tibble.tidyverse.org/reference/tibble.html) of the
selected markers.

## See also

[`gwas_table()`](https://loukesio.github.io/gwasplot/reference/gwas_table.md),
[`highlight_top()`](https://loukesio.github.io/gwasplot/reference/highlight_top.md)

## Examples

``` r
data(gwas_example)
gwas_top(gwas_example, highlight = highlight_top(top_n = 5))
#> # A tibble: 5 × 6
#>   SNP    gene      CHR         POS        P neg_log10_p
#>   <chr>  <chr>     <fct>     <dbl>    <dbl>       <dbl>
#> 1 rs5541 GENE17449 17    112375191 2.00e-22        21.7
#> 2 rs2371 GENE06795 6     198922203 6.41e-22        21.2
#> 3 rs819  GENE03030 3       7600347 4.20e-19        18.4
#> 4 rs4066 GENE11556 11    139061014 1.09e-17        17.0
#> 5 rs3307 GENE09340 9      85014077 1.44e-14        13.8
```
