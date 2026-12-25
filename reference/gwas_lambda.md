# Genomic inflation factor

The median chi-squared statistic of the study divided by its expected
value under no association, 0.455 (Devlin and Roeder, 1999). It asks one
question: is the *middle* SNP of the study, which should show nothing,
behaving as chance predicts?

## Usage

``` r
gwas_lambda(p)
```

## Arguments

- p:

  Numeric vector of p-values from *all* tested markers.

## Value

A single number.

## Reading lambda

- **Close to 1**: the middle SNP has a p-value near 0.5, as chance
  gives.

- **Above 1**: p-values are smaller than expected across the genome. The
  cause can be a problem, such as population structure, relatedness or a
  batch effect. It can also be real: thousands of tiny effects in a
  large study. Lambda cannot tell these apart; LD score regression can
  help (Bulik-Sullivan et al., 2015).

- **Below 1**: p-values are larger than expected. The test is too
  strict, for example because a correction was applied twice, and real
  loci are missed.

There is no universal cut-off, because lambda from real effects grows
with the sample size. Always look at the shape of the Q-Q plot as well:
see
[qq_examples](https://loukesio.github.io/gwasplot/reference/qq_examples.md).

## References

Devlin B, Roeder K (1999). Genomic control for association studies.
*Biometrics* 55, 997-1004.
[doi:10.1111/j.0006-341x.1999.00997.x](https://doi.org/10.1111/j.0006-341x.1999.00997.x)

Bulik-Sullivan BK et al. (2015). LD Score regression distinguishes
confounding from polygenicity in genome-wide association studies.
*Nature Genetics* 47, 291-295.
[doi:10.1038/ng.3211](https://doi.org/10.1038/ng.3211)

## See also

[`gwas_qq()`](https://loukesio.github.io/gwasplot/reference/gwas_qq.md)

## Examples

``` r
gwas_lambda(gwas_example$P)
#> [1] 1.201242
```
