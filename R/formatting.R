# Rounding proportions and percentiles ----

#' Rounds proportions to significant digits both near 0 and 1
#'
#' @param p probability
#' @param digits rounding digits
#'
#' @return numeric vector
#' @export
#'
#' @examples
#' proportion_round(0.01111)

proportion_round <- function(p, digits = 2) {
  lower_limit <- 0.95 * 10 ^ (-1 * digits)
  upper_limit <- 1 - lower_limit

  # 1 - p carries floating-point error (e.g., 1 - 0.99999 is
  # 9.99999999995e-06), which can push it just below a power of 10 and add
  # a spurious decimal place. Rounding to 15 decimals removes the error.
  p1 <- dplyr::if_else(p < 0.5, p, round(1 - p, 15))

  r <-
    dplyr::if_else(
      p <= 0 | p >= 1 | p > lower_limit & p < upper_limit,
      true = digits,
      false = -floor(log10(abs(p1))) + (p < lower_limit)
    )
  r <- dplyr::if_else(r > 1 & p < 1 & p > 0 & !is.na(p), r, digits)

  p2 <- sub(
    pattern = "^0\\.",
    replacement = ".",
    x = purrr::map2_chr(p, r, formatC, format = "f")
  )
  dplyr::if_else(is.na(p), NA_character_, p2)

}

#' Rounds proportions to significant digits both near 0 and 1,
#' then converts to percentiles
#'
#' @param p probability
#' @param digits rounding digits. Defaults to 2
#' @param remove_leading_zero Remove leading zero for small percentiles,
#' Defaults to TRUE
#' @param add_percent_character Append percent character. Defaults to FALSE
#' @return character vector
#' @export
#'
#' @examples
#' proportion2percentile(0.01111)

proportion2percentile <- function(p,
                                  digits = 2,
                                  remove_leading_zero = TRUE,
                                  add_percent_character = FALSE) {
  p1 <- as.character(100 * as.numeric(proportion_round(as.numeric(p),
                                                       digits = digits)))
  if (remove_leading_zero) {
    p1 <- gsub(pattern = "^0\\.",
               replacement = ".",
               x = p1)
  }

  if (add_percent_character) {
    p1 <- paste0(p1, "%")
  }

  p1

}

# Descriptive range labels ----

#' Descriptive range label associated with a proportion
#'
#' Converts the proportion of a normal distribution that falls below a score
#' (e.g., `dCM_p`, or `pnorm()` of a z-score) to the descriptive range that
#' the score falls in. The ranges are defined on the standard-score metric
#' (mean 100, SD 15):
#'
#' | Standard score | Label |
#' |---|---|
#' | 60 or lower | Extremely Low |
#' | Above 60 to 70 | Very Low |
#' | Above 70 to 80 | Low |
#' | Above 80 to 90 | Low Average |
#' | Above 90 and below 110 | Average |
#' | 110 to below 120 | High Average |
#' | 120 to below 130 | High |
#' | 130 to below 140 | Very High |
#' | 140 or higher | Extremely High |
#'
#' @export
#' @param p Numeric vector of proportions between 0 and 1. `NA` values are
#' returned as `NA`.
#' @return A character vector of labels, the same length as `p`.
#' @examples
#' p2label(c(0.01, 0.25, 0.5, 0.9, 0.999))
#'
#' # A standard score of 115
#' p2label(pnorm(115, mean = 100, sd = 15))
p2label <- function(p) {
  thresholds <- purrr::map_int(p, function(x) {
    sum(x > stats::pnorm(seq(60, 90, 10), 100, 15)) +
      sum(x >= stats::pnorm(seq(110, 140, 10), 100, 15)) + 1L
  })
  vlabels <- c(
    "Extremely Low",
    "Very Low",
    "Low",
    "Low Average",
    "Average",
    "High Average",
    "High",
    "Very High",
    "Extremely High"
  )
  vlabels[thresholds]
}
