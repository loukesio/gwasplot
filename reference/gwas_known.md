# Split loci into known and novel

Finds the lead marker of every locus that passes `threshold` and checks
whether a variant you already know about lies within `window` base
pairs. If so the locus is `"known"`, otherwise `"novel"`.

## Usage

``` r
gwas_known(data, known, window = 5e+05, threshold = 5e-08)
```

## Arguments

- data:

  A GWAS data frame. It is passed through
  [`validate_gwas()`](https://loukesio.github.io/gwasplot/reference/validate_gwas.md),
  so raw column names (e.g. `BP`, `pvalue`) are accepted.

- known:

  The variants already reported: a data frame with chromosome and
  position (column names are detected as in
  [`validate_gwas()`](https://loukesio.github.io/gwasplot/reference/validate_gwas.md),
  no p-value needed), or a character vector of SNP ids that occur in
  `data`. Positions must be on the same genome build as `data`.

- window:

  Largest distance in base pairs to a known variant (default `5e5`).
  Also separates loci from each other.

- threshold:

  Genome-wide significance p-value drawn as a dashed line (default
  `5e-8`) and written on the right-hand axis. Markers below this p-value
  get `significant_color`. Use `NULL` to omit both.

## Value

A [tibble](https://tibble.tidyverse.org/reference/tibble.html) with one
row per locus, strongest first: the lead marker, its `status`, the
nearest known variant on the chromosome (`known_snp`) and the `distance`
to it in base pairs.

## Details

"Novel" only means that nothing in *your* list is close by, so the
answer is as good as the list. It is a distance rule: a new, independent
signal next to a known variant still counts as known.

## See also

[`gwas_manhattan()`](https://loukesio.github.io/gwasplot/reference/gwas_manhattan.md),
whose `known` argument draws the result.

## Examples

``` r
loci <- gwas_known(gwas_bmi, bmi_known)
table(loci$status)
#> 
#> known novel 
#>    29    59 
subset(loci, status == "novel")
#> # A tibble: 59 × 8
#>    SNP        gene  CHR         POS        P status known_snp  distance
#>    <chr>      <chr> <fct>     <dbl>    <dbl> <chr>  <chr>         <dbl>
#>  1 rs7550711  NA    1     109540264 5.06e-14 novel  rs1555543  13061023
#>  2 rs657452   NA    1      49124175 2.12e-13 novel  rs2815752  23222582
#>  3 rs12429545 NA    13     53528071 3.15e-13 novel  rs4771122  26082028
#>  4 rs12286929 NA    11    115151684 5.44e-13 novel  rs3817334  67522243
#>  5 rs7903146  NA    10    112998590 1.10e-12 novel  NA               NA
#>  6 rs2060604  NA    8      75738099 9.46e-12 novel  NA               NA
#>  7 rs10132280 NA    14     25458973 1.40e-11 novel  rs11847697  4586933
#>  8 rs17094222 NA    10    100635683 2.19e-11 novel  NA               NA
#>  9 rs4130548  NA    1      77998184 2.45e-11 novel  rs1514175   3472224
#> 10 rs12448257 NA    16      3549655 3.90e-11 novel  rs12444979 16372623
#> # ℹ 49 more rows
```
