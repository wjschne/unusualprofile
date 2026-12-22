# Changelog

## unusualprofile (development version)

- `is_singular()` is no longer exported. It is a one-line check used
  inside
  [`cond_maha()`](https://wjschne.github.io/unusualprofile/reference/cond_maha.md)
  and was marked internal; scripts that call it can use
  `unusualprofile:::is_singular()` or `det(x) < .Machine$double.eps`.
- [`p2label()`](https://wjschne.github.io/unusualprofile/reference/p2label.md)
  is now documented as a public function, with the standard-score ranges
  behind each label and examples.
- [`proportion_round()`](https://wjschne.github.io/unusualprofile/reference/proportion_round.md),
  [`proportion2percentile()`](https://wjschne.github.io/unusualprofile/reference/proportion2percentile.md),
  and the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  methods no longer fail when stringr is not installed.
  [`proportion_round()`](https://wjschne.github.io/unusualprofile/reference/proportion_round.md)
  used
  [`stringr::str_replace()`](https://stringr.tidyverse.org/reference/str_replace.html)
  although stringr was only a suggested package; it now uses base R.
  Output is unchanged.
- [`proportion_round()`](https://wjschne.github.io/unusualprofile/reference/proportion_round.md)
  and
  [`proportion2percentile()`](https://wjschne.github.io/unusualprofile/reference/proportion2percentile.md)
  no longer add a trailing zero to some proportions near 1.
  Floating-point error in `1 - p` added a decimal place, so 0.99999 gave
  “.999990” (now “.99999”); 0.9999, 0.9999999, and 0.999999999 were
  affected the same way, and plot labels with these values change
  accordingly.
- The
  [`cond_maha()`](https://wjschne.github.io/unusualprofile/reference/cond_maha.md)
  help page now names the output elements `d_ind_p`, `d_predicted`, and
  `d_deviations` as the function returns them (it said `d_inp_p`,
  `d_dep_predicted`, and `d_dep_deviations`), and documents `d_score`
  and the `maha` list returned when there are no independent variables.
  The plot methods’ help pages no longer say `...` is passed on; it is
  not used.
- The
  [`cond_maha()`](https://wjschne.github.io/unusualprofile/reference/cond_maha.md)
  example and the tests no longer fail when simstandard (a suggested
  package) is not installed. The example runs only when simstandard is
  available, and the tests build their data in base R.
- The vignettes are now Quarto documents, with a table of contents and
  numbered, cross-referenced figures and tables. The tutorial,
  *Introduction to the unusualprofile package*, is now installed as a
  vignette
  ([`vignette("tutorial_unusualprofile", package = "unusualprofile")`](https://wjschne.github.io/unusualprofile/articles/tutorial_unusualprofile.md));
  before, it was only on the package website. Its path diagrams are
  drawn with ggdiagram, and its figures are rendered at 96 dpi (they
  were 300 dpi), which cuts its size from 13 MB to under 4 MB.
- New suggested packages for the vignettes: arrowheadr, ggdiagram,
  quarto, and signs. bookdown, extrafont, lifecycle, roxygen2, and
  sysfonts are no longer suggested, because nothing in the package uses
  them.
- unusualprofile now requires R 4.1.0 or later (it said R 3.1). Current
  versions of dplyr, ggplot2, purrr, and tidyr already need R 4.1, so
  the old requirement could not be met.

## unusualprofile 0.1.4 *2024-02-14*

CRAN release: 2024-02-14

- Added `zSEE` to output list from `cond_maha`. It contains the
  standardized standard error of the estimate.
- Fixed bug where `SEE` slot in output lists from `cond_maha` was
  incorrectly reporting standardized standard error of the estimate—what
  is now `zSEE`. The `SEE` slot now reports the (unstandardized)
  standard error of the estimate.

## unusualprofile 0.1.3 *2023-08-27*

- Minor fixes

## unusualprofile 0.1.2 *2022-12-07*

CRAN release: 2022-12-13

- Fixed plot.cond_maha bugs related to having scores with different
  means and standard deviations

## unusualprofile 0.1.1 *2022-12-01*

CRAN release: 2022-11-29

- Fixed a bug that prevented independent variables and independent
  composites to be used together as predictors
- removed reduction statistics in plot.cond_maha

## unusualprofile 0.1.0 *2021-05-12*

CRAN release: 2021-05-13

- First submission to CRAN
