# Rounds proportions to significant digits both near 0 and 1, then converts to percentiles

Rounds proportions to significant digits both near 0 and 1, then
converts to percentiles

## Usage

``` r
proportion2percentile(
  p,
  digits = 2,
  remove_leading_zero = TRUE,
  add_percent_character = FALSE
)
```

## Arguments

- p:

  probability

- digits:

  rounding digits. Defaults to 2

- remove_leading_zero:

  Remove leading zero for small percentiles, Defaults to TRUE

- add_percent_character:

  Append percent character. Defaults to FALSE

## Value

character vector

## Examples

``` r
proportion2percentile(0.01111)
#> [1] "1"
```
