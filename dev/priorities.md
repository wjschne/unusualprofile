# unusualprofile Development Priorities

Working checklist for unusualprofile development. Check items off (`- [x]`) as they are finished, and add new items under the right section. Keep finished items in place until the next release, then move them to the **Done** section (and to NEWS.md).

Last reviewed: 2026-12-05

## Before the next CRAN release

- [ ] Review `dev/CONVENTIONS.md` against the code, and decide or fix its open inconsistencies (every release). Drafted 2026-12-05 with eight open inconsistencies; all eight resolved by 2026-12-06.
- [x] Move `stringr::str_replace()` out of `proportion_round()` (CONVENTIONS open inconsistency 1). stringr is in Suggests, so the formatting helpers and both plot methods failed without it. Done 2026-12-05 with base `sub()`; stringr stays in Suggests for the vignettes.
- [x] `proportion_round(0.99999)` returned `".999990"` (a trailing zero; floating-point error put `1 - p` just below 1e-5). Done 2026-12-05: `1 - p` is rounded to 15 decimals before its digits are counted; .9999, .99999, .9999999, and .999999999 were affected, values near 0 were not. Regression test added.
- [x] Fix the `cond_maha()` `@return` names (`d_ind_p`, `d_predicted`, `d_deviations`) and document `d_score` (open inconsistency 2; done 2026-12-06, also documents the `maha` list)
- [x] Guard Suggests in examples and tests: `simstandard` in the `cond_maha()` example and in `tests/testthat/test-main.R` (open inconsistencies 5 and 6; done 2026-12-06: `@examplesIf` for the example, base-R test data in `helper-data.R`, and one skippable test comparing it with simstandard; verified with simstandard hidden)
- [x] Add NEWS entries for the work since 0.1.4 (Quarto vignettes, figure and doc fixes) (open inconsistency 8; the version bump to 0.1.4.9000 and the development heading were done 2026-12-05, the entries on 2026-12-06; the new suggested packages arrowheadr, ggdiagram, quarto, and signs are all on CRAN)
- [ ] Check that the tutorial vignette, now in the built package, builds within CRAN's time limits and that its ggdiagram figures render in `R CMD check` (it was build-ignored in 0.1.4)
- [ ] Check `Depends: R (>= 3.1)` against what the Imports now require (e.g., current tidyr, dplyr, and ggplot2 need a much newer R), and raise it to match
- [ ] Clean up `.Rbuildignore`: `^vignettes/*_files$`, `*_cache$`, and `*_freeze$` are regexes where `*` repeats the `/`, so they likely never match (should be `^vignettes/.*_files$`, etc.); `^vignettes/tutorial_unusualprofile.Rmd$` and `^R/oldfunctions\.R$` name files that no longer exist; `README.qmd` is unanchored
- [ ] Prune Suggests to what the vignettes, examples, and tests use (e.g., `bookdown`, `extrafont`, `kableExtra`, `sysfonts`, `lifecycle`, `roxygen2`)
- [ ] Run `R CMD check --as-cran` locally with 0 errors, 0 warnings, and 0 notes, then win-builder (release and devel) and R-hub
- [ ] Run `spelling::spell_check_package()` and `urlchecker::url_check()`
- [ ] Rebuild the pkgdown site and the frozen vignettes
- [ ] Update `cran-comments.md` (its test environments are from 0.1.4)

## Documentation

- [x] Fix the `...` description of both plot methods (open inconsistency 3; done 2026-12-06)
- [x] Decide whether `p2label()` and `is_singular()` are public (open inconsistency 4; decided and done 2026-12-06: `p2label()` public and documented, `is_singular()` internal)
- [ ] Describe `score_digits`' default (0 when every `sigma` is at least 10) in the plot methods' help
- [ ] Fix the comment typo "nonsingluar" in `R/cond_maha.R`

## Code

- [ ] Add `tests/testthat/test-conventions.R` and mark the rules it checks as *Checked* in `dev/CONVENTIONS.md` (candidates: every exported function has examples, every `@return` element name exists in the output, no Suggests package is called from `R/`)
- [x] Split `R/main.R` into files by purpose (open inconsistency 7), in a commit that changes nothing else; list it in `.git-blame-ignore-revs` (done 2026-12-06 in 30996e7)
- [ ] Add a GitHub Actions workflow for `R CMD check` (`.github/` is empty; `codecov.yml` and `covr` remain from an earlier setup) or remove the leftovers

## Ideas / backlog

- [ ] Errors with cli (`cli::cli_abort()`) instead of `stop(paste0(...))`, which would change CODE-2 and add an Import
- [ ] Replace `%>%` with the native pipe once `Depends` is at least R 4.1

<!-- New ideas go here until they get a priority -->

## Done

<!-- Move finished items here at release time -->

### 0.1.4 (on CRAN, 2024-02-14)

- [x] Added `zSEE` to the output of `cond_maha()`; `SEE` now reports the unstandardized standard error of the estimate
