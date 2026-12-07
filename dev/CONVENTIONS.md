# unusualprofile Conventions

The rules unusualprofile follows, so that new functions look and behave like
the existing ones. Each rule has an ID (e.g., ARG-2) that commits, NEWS
entries, and reviews can refer to.

**Keeping this document current**

* A change that sets or changes a convention updates this file in the same
  commit.
* Rules marked *Checked* are enforced by
  `tests/testthat/test-conventions.R`. Others rely on review. No rule is
  checked yet (adding the file is in `dev/priorities.md`); prefer adding a
  check over adding prose.
* Before each CRAN release, review this file against the code (see
  `dev/priorities.md`).
* Known departures from a rule are listed under [Open
  inconsistencies](#open-inconsistencies) until they are fixed or accepted
  as exceptions.

## New-function checklist

For a new exported function (or a new method of an existing generic):

- [ ] Arguments follow [ARG](#arguments): first argument, shared names, defaults
- [ ] Input checks come first and fail with messages that name the argument and the offending values ([ARG-5](#arguments), [CODE-2](#code))
- [ ] Returns what [RET](#return-values) says for its kind of function, with every element documented under `@return`
- [ ] Packages it calls are in Imports, or in Suggests and checked before use ([CODE-3](#code))
- [ ] Help page: description, every argument, return value, and examples that run ([DOC](#documentation))
- [ ] Listed in `_pkgdown.yml` if the reference index is ever grouped
- [ ] Tests, including the error messages of its input checks ([TEST](#tests))
- [ ] NEWS entry under the development version ([NEWS](#news))

---

## Arguments

**ARG-1: The first argument names what the function takes.**
`data` for a data frame, matrix, or named vector of scores (one row per
person); `x` for an object of class `cond_maha` or `maha` (S3 methods) or a
matrix; `p` for a vector of proportions. *Why:* the name tells users what to
pipe in.

**ARG-2: The same idea has the same name, and the same default, everywhere.**

| Idea | Name | Default |
|---|---|---|
| Correlation matrix of all variables | `R` | (required) |
| Names of the dependent (profile) variables | `v_dep` | (required) |
| Names of the independent variables | `v_ind` | `NULL` |
| Names of independent variables that are composites of the dependent variables | `v_ind_composites` | `NULL` |
| Means of the variables (one value, or one per variable) | `mu` | `0` |
| Standard deviations of the variables (one value, or one per variable) | `sigma` | `1` |
| Estimate `R`, `mu`, and `sigma` from `data` | `use_sample_stats` | `FALSE` |
| Label carried into the output | `label` | `NA` |
| Rounding of proportions and percentiles | `digits` | `2` |
| Rounding of scores in plots | `score_digits` | `0` if every `sigma` is at least 10, else `2` |
| Font family of plots | `family` | `"sans"` |
| Proportion of a distribution's tail to shade in plots | `p_tail` | `0` |

**ARG-3: Variable sets are character vectors of column names** prefixed
`v_` (`v_dep`, `v_ind`, `v_ind_composites`). Their names must appear in
both `colnames(data)` and `dimnames(R)`, and the sets must not overlap.

**ARG-4: Scores are z-scores unless `mu` and `sigma` say otherwise.**
`mu` and `sigma` take one value for every variable, or a vector named by
variable (unnamed vectors are matched to the variables in the order of the
columns of `data`). Results that are standardized are prefixed `z`
(e.g., `zSEE`); unprefixed results are in the metric of the data (e.g.,
`SEE`).

**ARG-5: Input checks run before any computation** and stop with a message
that names the argument and lists the offending values (e.g., "Some
variables in v_dep are not in data: ..."). A check is added for any input
that would otherwise produce a wrong answer silently.

**ARG-6: Argument names are snake_case.** Statistical symbols keep their
conventional case where the literature uses it (`R`, `mu`, `sigma`).

## Return values

**RET-1: `cond_maha()` returns an S3 list.** With independent variables,
its class is `c("cond_maha", "list")`; without them, `c("maha", "list")`,
holding the subset of elements that do not need predictors. Each class has
`format()`, `print()`, and `plot()` methods.

**RET-2: Element names follow one scheme.** Distances start with `dCM`
(conditional Mahalanobis distance) or `dM_dep` / `dM_ind` (Mahalanobis
distance of the dependent or independent variables), with `_df` and `_p`
suffixes for degrees of freedom and the proportion from the χ²
distribution. Data elements start with `d_` (e.g., `d_dep`, `d_ind_p`).
Per-person summaries go in `d_person` (one row per person, with `id`),
per-variable summaries in `d_variable`, and the long data used by the plot
methods in `d_score`.

**RET-3: Data elements are tibbles**; matrices are kept only for
covariance and correlation matrices (`ConditionalCovariance`).

**RET-4: Formatting helpers return character vectors** the same length as
their input, with `NA` kept as `NA` (`proportion_round()`,
`proportion2percentile()`, `p2label()`).

**RET-5: Plot methods return a ggplot2 object** and do not print it.

## Plots

**PLOT-1: Plots show one case at a time.** A plot method given more than
one row stops with an error.

**PLOT-2: Plots use ggplot2 with `theme_light()`, grey colors, and the
`family` argument for every text layer**, so that a document's font can be
set in one place.

**PLOT-3: Distributions are drawn with `ggnormalviolin`**, centered on each
variable's predicted value (dependent variables) or mean, with a width set
by its conditional or unconditional standard deviation.

## Documentation

**DOC-1: Every argument is documented** with its accepted values and
default.

**DOC-2: `@return` lists every element of a returned list**, in the order
the code builds it, with the names the code uses.

**DOC-3: Examples run.** Packages in Suggests used in examples (e.g.,
`simstandard`) are named with `pkg::fun()`, and the example is guarded with
`@examplesIf requireNamespace("pkg", quietly = TRUE)`. Examples have no
`library()` calls.

**DOC-4: Non-ASCII characters are written as `\u` escapes in R code**
(R CMD check warns otherwise). Roxygen comments and vignettes may contain
UTF-8.

**DOC-5: Methods are cited in APA style with a DOI** where one exists, in
DESCRIPTION as `<doi:...>` and in vignettes through
`vignettes/bibliography.bib`.

**DOC-6: Vignettes are Quarto documents** (`.qmd`) with frozen output in
`vignettes/_freeze`.

## Tests

**TEST-1: Each input check has a test** that the error is raised
(`expect_error()`), and each documented example has a test that it runs
silently.

**TEST-2: Numerical results are tested against an independent
calculation**, such as a simulation with `simstandard` or a hand
calculation from the same correlation matrix, and against the invariance
the method promises (e.g., the metric of the scores does not change
`dCM`).

**TEST-3: Suggested packages are skipped when missing**
(`skip_if_not_installed()`). Test data are built without them (base R in
`tests/testthat/helper-data.R`), so that most tests still run; a test that
compares those data with a suggested package (e.g., simstandard) is the one
that skips. Test files use `pkg::fun()`, not `library()`.

**TEST-4: Check cadence.** Targeted tests after each change; the full
`R CMD check --as-cran` before a push or a CRAN submission.

## Code

**CODE-1:** tidyverse style (lines up to 120 characters, per `.lintr`),
roxygen2 with markdown, and `pkg::fun()` for every function from another
package. `%>%` (re-exported from magrittr) and `.data` (from rlang) are the
only imports.

**CODE-2: Errors use `stop()`** with a message built by `paste0()` that
names the argument and the values at fault (see ARG-5).

**CODE-3:** Packages used in `R/` are in Imports. Packages used only in
examples, tests, or vignettes are in Suggests, and are checked with
`requireNamespace()` or `skip_if_not_installed()` where they are used.

**CODE-4: Each file in `R/` is organized under descriptive headings**,
written as RStudio sections (`# Heading ----`), with exported functions
before the internal functions they use. Files group functions by purpose:
`cond_maha.R` (the calculation), `print.R` and `plot.R` (methods for its
results), and `formatting.R` (helpers for reporting proportions). A commit
that only moves or reformats code changes nothing else and is listed in
`.git-blame-ignore-revs`.

## NEWS

**NEWS-1:** The development version is `x.y.z.9000` with a heading
`# unusualprofile (development version)`; at release the heading gets the
version number and date (`# unusualprofile 0.1.5 _2027-01-15_`).

**NEWS-2:** An entry says what changed, what happened before, and how to
get the old behavior if it changed. Changes that can alter existing
results come first.

---

## Open inconsistencies

Each needs a decision: fix it, or record it as an exception to the rule.
Found while drafting this document on 2026-12-05.

Resolved on 2026-12-05: 1 (`proportion_round()` called
`stringr::str_replace()` with stringr only in Suggests; now base `sub()`).

Resolved on 2026-12-06: 2 (the `cond_maha()` `@return` list now uses the
names the code returns, in its order, and documents `d_score` and the
`maha` list) and 3 (`...` in both plot methods documented as not used).

Resolved on 2026-12-06: 5 (the `cond_maha()` example uses `@examplesIf
requireNamespace("simstandard")` and no `library()` calls) and 6 (the
tests build their correlation matrix and cases in base R in
`tests/testthat/helper-data.R`, with one test, skipped without
simstandard, checking the matrix against
`simstandard::sim_standardized_matrices()`; recorded under TEST-3).

Resolved on 2026-12-06: 4 (`p2label()` kept public, with its ranges,
argument, and examples documented; `is_singular()`, used only inside
`cond_maha()`, no longer exported).

Resolved on 2026-12-06: 8 (NEWS entries for the work between 0.1.4 and
2026-12-05: Quarto vignettes, the tutorial installed as a vignette, and
new suggested packages; the rest of that work did not affect users).

Resolved on 2026-12-06: 7 (`R/main.R` split into `R/cond_maha.R`,
`R/print.R`, `R/plot.R`, and `R/formatting.R` in 30996e7, which changes
nothing else and is listed in `.git-blame-ignore-revs`).

No inconsistencies are open.

| # | Rule | Departure | Suggested resolution |
|---|---|---|---|