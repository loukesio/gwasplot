# A clean theme for gwasplot figures

White background, no grid, light axis lines, and a bold left-aligned
title over a grey subtitle. Used by default in the linear plots; add or
override it like any ggplot2 theme.

## Usage

``` r
theme_gwasplot(base_size = 12, base_family = getOption("gwasplot.family", ""))
```

## Arguments

- base_size:

  Base font size, passed to
  [`ggplot2::theme_classic()`](https://ggplot2.tidyverse.org/reference/ggtheme.html).

- base_family:

  Base font family. Defaults to the option `gwasplot.family`, so
  `options(gwasplot.family = "Roboto Condensed")` sets the font of every
  gwasplot figure, including point labels.

## Value

A ggplot2 theme object.

## Examples

``` r
library(ggplot2)
ggplot(mtcars, aes(wt, mpg)) + geom_point() + theme_gwasplot()
```
