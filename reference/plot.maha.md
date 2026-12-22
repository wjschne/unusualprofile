# Plot objects of the maha class (i.e, the results of the cond_maha function using dependent variables only).

Plot objects of the maha class (i.e, the results of the cond_maha
function using dependent variables only).

## Usage

``` r
# S3 method for class 'maha'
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

  Proportion in violin tail (defaults to 0).

- family:

  Font family.

- score_digits:

  Number of decimal places shown in the score labels. By default, 0 if
  every standard deviation in `sigma` is at least 10 (e.g., index scores
  or T scores), and 2 otherwise (e.g., z-scores).

## Value

A ggplot2-object
