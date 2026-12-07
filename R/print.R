# Printing cond_maha and maha objects ----

#' Format cond_maha class
#'
#' @param x Object of cond_maha class
#' @noRd
#' @keywords internal
#' @export
format.cond_maha <- function(x, ...) {
  paste0(
    "Conditional Mahalanobis Distance = ",
    formatC(x$dCM, 4, format = "f"),
    ", df = ",
    x$dCM_df,
    ", p = ",
    formatC(x$dCM_p, 4, format = "f")
  )
}

#' Print cond_maha class
#'
#' @param x Object of cond_maha class
#' @noRd
#' @keywords internal
#' @export
print.cond_maha <- function(x, ...) {
  cat(format(x, ...), "\n")
}


#' Format maha class
#'
#' @param x Object of maha class
#' @noRd
#' @keywords internal
#' @export
format.maha <- function(x, ...) {
  paste0(
    "Mahalanobis Distance = ",
    formatC(x$dM_dep, 4, format = "f"),
    ", df = ",
    x$dM_dep_df,
    ", p = ",
    formatC(x$dM_dep_p, 4, format = "f")
  )
}

#' Print maha class
#'
#' @param x Object of maha class
#' @noRd
#' @keywords internal
#' @export
print.maha <- function(x, ...) {
  cat(format(x, ...))
}
