# Plot the variables from the results of the cond_maha function.

Plot the variables from the results of the cond_maha function.

## Usage

``` r
# S3 method for class 'cond_maha'
plot(
  x,
  ...,
  p_tail = 0,
  family = "sans",
  score_digits = ifelse(min(x$sigma) >= 10, 0, 2)
)
```

## Arguments

- x:

  The results of the cond_maha function.

- ...:

  Not used.

- p_tail:

  The proportion of the tail to shade

- family:

  Font family.

- score_digits:

  Number of decimal places shown in the score labels. By default, 0 if
  every standard deviation in `sigma` is at least 10 (e.g., index scores
  or T scores), and 2 otherwise (e.g., z-scores).

## Value

A ggplot2-object
