# Changelog

## validatoR 0.0.11

### New features

- added
  [`read_solani()`](https://bonifazi.github.io/validatoR/reference/read_solani.md)
  to read the solutions of the animals written by MiXBLUP (`Solani.out`,
  and `ValSolaniPartial.txt` and `ValSolaniWhole.txt` of MiXValidate)

### Improvements

- named the path to the file in the error messages of
  [`read_mixvalidate()`](https://bonifazi.github.io/validatoR/reference/read_mixvalidate.md)
  and
  [`read_solani()`](https://bonifazi.github.io/validatoR/reference/read_solani.md),
  so that a file read in a loop can be found

### Documentation

- added a section on reading MiXBLUP output to the “Getting started”
  vignette, and the two readers to its table of functions

### Internal

- added the partial and whole solutions of the MiXValidate subset to
  `inst/extdata/mixvalidate/`, built by `data-raw/solani_subset.R`, for
  the example and the tests

## validatoR 0.0.10

### Breaking changes

- renamed `average_F` to `average_inbreeding` in
  [`validate_lr()`](https://bonifazi.github.io/validatoR/reference/validate_lr.md),
  also in its `stats` table

### New features

- added
  [`read_mixvalidate()`](https://bonifazi.github.io/validatoR/reference/read_mixvalidate.md)
  to read the `LogValidationData.txt` file of MiXValidate
- added
  [`validate_lr_by_group()`](https://bonifazi.github.io/validatoR/reference/validate_lr_by_group.md)
  to validate several groups of animals in one call
- added `group` and `plot_subgroups` to
  [`validate_prediction()`](https://bonifazi.github.io/validatoR/reference/validate_prediction.md)

### Improvements

- standardised the error messages: argument name first, then “must”
- added dotted lines at the means of the original and the rebased EBVs
  to the plots of
  [`rebase_ebv()`](https://bonifazi.github.io/validatoR/reference/rebase_ebv.md)

### Bug fixes

- fixed
  [`validate_prediction()`](https://bonifazi.github.io/validatoR/reference/validate_prediction.md)
  so that it gives its own error message when `h2` is `NA`
- stopped rounding the count `n` when a `stats` table is printed

### Documentation

- documented `inc_acc` as in Bonifazi et al. (2022), with the percentage
  conversion
- explained why validatoR and how to install a specific release in the
  README
- listed
  [`rebase_ebv()`](https://bonifazi.github.io/validatoR/reference/rebase_ebv.md)
  before the validation functions in the README and the vignette
- documented validating groups of animals in the README and the vignette
- added a website with the guide, the help pages and the news, at
  <https://bonifazi.github.io/validatoR/>
- added alt-text to the figures in the README and the vignette
- clarified in the vignette what each statistic is expected to be
- added the formulas of the LR statistics to the vignette, with the
  formula of the accuracy of the partial EBVs as in Bonifazi et
  al. (2022)
- added the logo to the README and the website

### Internal

- added tests for error messages and `ncpus`
- added tests for the by-group functions
- added GitHub issue templates
- added a subset of a MiXValidate run in `inst/extdata/mixvalidate/`,
  built by `data-raw/mixvalidate_subset.R`, for the example and the
  tests

## validatoR 0.0.9

First beta version. Functions, arguments and results can change between
versions.

### New features

- added
  [`rebase_ebv()`](https://bonifazi.github.io/validatoR/reference/rebase_ebv.md),
  [`validate_lr()`](https://bonifazi.github.io/validatoR/reference/validate_lr.md),
  [`validate_prediction()`](https://bonifazi.github.io/validatoR/reference/validate_prediction.md)
  and `toy_validation`
- added the “Getting started” vignette
