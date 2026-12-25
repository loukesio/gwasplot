# Good and bad Q-Q plots

Four small simulated association studies whose truth is known, for
learning to read a Q-Q plot. Each has 4,000 people and 20,000
independent SNPs, tested one by one with linear regression.

## Usage

``` r
qq_examples
```

## Format

A data frame with 80,000 rows and the columns `SNP`, `CHR`, `POS`, `P`
and `trait` (the name of the study). Positions are placeholders.

## Source

Simulated; see `data-raw/qq_examples.R`.

## Details

- **Good**: 25 SNPs have a clear effect and the rest have none.

- **In between**: 25 SNPs have a clear effect and all SNPs have a tiny
  one, as in a highly polygenic trait. Nothing is wrong, but the plot
  alone cannot show that.

- **Inflated**: *no* SNP has an effect. The people come from two
  populations that differ in allele frequencies and in the average of
  the trait, and the test ignores this. Every SNP that passes the
  threshold is a false positive.

- **Deflated**: the same people, adjusted for population and then
  corrected a second time by dividing by the old lambda. The test is now
  too strict.

## See also

[`gwas_qq()`](https://loukesio.github.io/gwasplot/reference/gwas_qq.md),
[`gwas_lambda()`](https://loukesio.github.io/gwasplot/reference/gwas_lambda.md)
