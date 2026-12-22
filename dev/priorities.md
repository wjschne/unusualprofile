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
- [x] Check that the tutorial vignette, now in the built package, builds within CRAN's time limits and that its ggdiagram figures render in `R CMD check` (it was build-ignored in 0.1.4). Checked 2026-12-06 (R 4.6.2, Quarto 1.11.9): it builds and re-builds (69 s for both vignettes; whole check 3.6 min), but see the size item below.
- [x] **Shrink the tutorial vignette (release blocker).** Its HTML was 13.1 MB, so the tarball was 9.6 MB (CRAN's limit is 10 MB, and its policy asks for documentation under 5 MB) and the installed `doc/` was 12.9 MB. Cause: the setup chunk of `vignettes/tutorial_unusualprofile.qmd` set `dpi = 300` with 7.3 × 7.3 in figures, which Quarto doubles for high-DPI screens, so its 17 embedded PNGs were 4375 × 4375 px each (12.7 MB of the 13.1). Done 2026-12-06: `dpi = 96` (Quarto's HTML default; figures are 1400 × 1400 px, still sharp at their roughly 700 px display width). Tutorial HTML 3.6 MB, tarball 3.1 MB, installed size check OK. `vignettes/_freeze` re-rendered (12 MB to 4.3 MB), and a stale frozen figure from a renamed chunk (`show-profile-1.png`) removed.
- [x] Check `Depends: R (>= 3.1)` against what the Imports now require, and raise it to match. Done 2026-12-06: raised to `R (>= 4.1.0)`, the highest floor among the direct Imports on CRAN (dplyr 1.2.1, ggplot2 4.0.5, purrr 1.2.2, tidyr 1.3.2). Through ggplot2 4.x, S7 needs R 4.2, so on R 4.1 users need ggplot2 3.5.x; the package code itself uses nothing newer than R 4.1. Not tested on R 4.1 (only 4.6.2); R-hub or an old-release check would confirm.
- [x] Clean up `.Rbuildignore`. Done 2026-12-07. Quarto's local cache `vignettes/.quarto/` (a second frozen copy, session temp files) was not ignored and made the source tarball 11.7 MB; it is now ignored. The `_files`/`_cache` patterns now match `<name>_files`, `README.qmd` is anchored, and entries for files that no longer exist were dropped (`README.Rmd`, `.travis.yml`, `R/oldfunctions.R`, `vignettes/tutorial_unusualprofile.Rmd`, a duplicate `.Rproj.user`). Vignette files no vignette uses are ignored: the diagrams' LaTeX sources and PDFs, `logo.*`, `reading_tutorial.svg`, and `rm_model.svg` (the README uses `man/figures/`). The tarball keeps only the two `.qmd` files, `_quarto.yaml`, `apa.csl`, `bibliography.bib`, `One_dimensional.svg`, and `Reading.svg`. Built tarball 2.9 MB (was 3.1 MB with a clean `vignettes/`); both vignettes build with every image embedded.
- [ ] `R CMD check --as-cran` (2026-12-06, R 4.6.2 on Windows): 0 errors, 0 warnings, 1 NOTE ("Version contains large components (0.1.4.9000)", which goes away at release). Tests, examples, both vignettes, and the PDF and HTML manuals pass. Rechecked after the vignette size fix (2.7 min, vignettes re-built in 44 s): same result, and the installed size check is now OK. Still to do before release: win-builder (release and devel) and R-hub.
- [x] Prune Suggests to what the vignettes, examples, and tests use. Done 2026-12-22: removed `bookdown`, `extrafont`, `lifecycle`, `roxygen2`, and `sysfonts` (unused; `lifecycle` was only a README badge link and `sysfonts` only a commented-out line). Kept `kableExtra` (tutorial tables), `ragg` (the vignettes' graphics device), and `rmarkdown` (Quarto needs it to run R code). Checked with `_R_CHECK_SUGGESTS_ONLY_=true`, so only declared packages were visible: 0 errors, 0 warnings, 1 NOTE (development version number).
- [ ] Run `R CMD check --as-cran` locally with 0 errors, 0 warnings, and 0 notes, then win-builder (release and devel) and R-hub
- [x] Run `spelling::spell_check_package()` and `urlchecker::url_check()` (repeat just before submission). Done 2026-12-22: all URLs are correct; the only words flagged were package names in NEWS.md, now in `inst/WORDLIST`. `spell_check_package()` reads the `.qmd` vignettes but cannot catch doubled words; a search for them found four, three in the tutorial and one in NEWS.md, now fixed along with two slips in the README.
- [x] Rebuild the pkgdown site and the frozen vignettes. Done 2026-12-22. Since then, GitHub Actions (`.github/workflows/pkgdown.yaml`) builds the site on every push to `main` and deploys it to the `gh-pages` branch, so `docs/` is no longer tracked. The workflow installs Quarto for the vignettes and uses `clean: true` so that pages for removed functions (e.g., `is_singular`) go away. `CLAUDE.md` lives in `.claude/`, because pkgdown turns every top-level `.md` file into a page. The frozen vignettes are still rendered locally: re-render them at release with the development version installed, because they call `library(unusualprofile)`.
- [ ] Confirm that the first pkgdown workflow run succeeds after the push, and that the live site has no Codecov badge or `is_singular` page
- [ ] Add alt text to the README's example plot (`README-example-1.png`); pkgdown reports it as missing
- [ ] Update `cran-comments.md` (its test environments are from 0.1.4)

## Documentation

- [x] Fix the `...` description of both plot methods (open inconsistency 3; done 2026-12-06)
- [x] Decide whether `p2label()` and `is_singular()` are public (open inconsistency 4; decided and done 2026-12-06: `p2label()` public and documented, `is_singular()` internal)
- [x] Describe `score_digits`' default (0 when every `sigma` is at least 10) in the plot methods' help (done 2026-12-22)
- [x] Fix the comment typo "nonsingluar" in `R/cond_maha.R` (done 2026-12-22; it was in two comments)

## Code

- [ ] Add `tests/testthat/test-conventions.R` and mark the rules it checks as *Checked* in `dev/CONVENTIONS.md` (candidates: every exported function has examples, every `@return` element name exists in the output, no Suggests package is called from `R/`)
- [x] Split `R/main.R` into files by purpose (open inconsistency 7), in a commit that changes nothing else; list it in `.git-blame-ignore-revs` (done 2026-12-06 in 30996e7)
- [ ] Add a GitHub Actions workflow for `R CMD check` (only the pkgdown workflow exists so far). The Codecov leftovers from an earlier setup were removed on 2026-12-06: the README badge, `codecov.yml`, `covr` in Suggests, and its `.Rbuildignore` line. The rebuilt site (2026-12-22) no longer shows the badge.

## Ideas / backlog

- [ ] Errors with cli (`cli::cli_abort()`) instead of `stop(paste0(...))`, which would change CODE-2 and add an Import
- [ ] Replace `%>%` with the native pipe (possible now that `Depends` is R 4.1.0; would also let magrittr leave Imports)

<!-- New ideas go here until they get a priority -->

## Done

<!-- Move finished items here at release time -->

### 0.1.4 (on CRAN, 2024-02-14)

- [x] Added `zSEE` to the output of `cond_maha()`; `SEE` now reports the unstandardized standard error of the estimate
