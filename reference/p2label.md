# Descriptive range label associated with a proportion

Converts the proportion of a normal distribution that falls below a
score (e.g., `dCM_p`, or
[`pnorm()`](https://rdrr.io/r/stats/Normal.html) of a z-score) to the
descriptive range that the score falls in. The ranges are defined on the
standard-score metric (mean 100, SD 15):

## Usage

``` r
p2label(p)
```

## Arguments

- p:

  Numeric vector of proportions between 0 and 1. `NA` values are
  returned as `NA`.

## Value

A character vector of labels, the same length as `p`.

## Details

|                        |                |
|------------------------|----------------|
| Standard score         | Label          |
| 60 or lower            | Extremely Low  |
| Above 60 to 70         | Very Low       |
| Above 70 to 80         | Low            |
| Above 80 to 90         | Low Average    |
| Above 90 and below 110 | Average        |
| 110 to below 120       | High Average   |
| 120 to below 130       | High           |
| 130 to below 140       | Very High      |
| 140 or higher          | Extremely High |

## Examples

``` r
p2label(c(0.01, 0.25, 0.5, 0.9, 0.999))
#> [1] "Very Low"       "Low Average"    "Average"        "High Average"  
#> [5] "Extremely High"

# A standard score of 115
p2label(pnorm(115, mean = 100, sd = 15))
#> [1] "High Average"
```
