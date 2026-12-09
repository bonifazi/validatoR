# Read the validation data written by MiXValidate

Reads the `LogValidationData.txt` file from MiXValidate and returns the
partial and whole EBV of the validation animals in one long data frame.

## Usage

``` r
read_mixvalidate(file)
```

## Arguments

- file:

  Character string with the path to the `LogValidationData.txt` file.

## Value

A data frame with one row per validation animal, effect and trait, in
the order of the file, and the columns `effect` (character, the
validated genetic effect), `trait` (character), `id` (character),
`n_records` (integer, the number of data records of the animal),
`partial` (numeric, EBV from the partial evaluation) and `whole`
(numeric, EBV from the whole evaluation).

## Details

### Layout

The file has one block per effect and trait. Each block starts with a
header line (the effect and the trait joined by an underscore) and is
followed by one line per animal with six fields. The function stops if
the file does not have this layout.

### Records

`n_records` is the number of records of the animal itself for individual
validation. Note that animals without records are kept in the output. If
you want to reproduce the first table in `MiXBLUP.log` you will need to
keep the rows with `n_records >= 1`.

## Examples

``` r
# read the subset of a MiXValidate run that ships with the package
file <- system.file(
  "extdata", "mixvalidate", "LogValidationData.txt",
  package = "validatoR"
)
ebv <- read_mixvalidate(file)
head(ebv)
#>   effect   trait      id n_records  partial    whole
#> 1 animID ww_pop1 1226829         1 151.3546 136.5423
#> 2 animID ww_pop1 1226893         1 146.1756 143.9653
#> 3 animID ww_pop1 1226914         1 150.2996 142.6763
#> 4 animID ww_pop1 1227024         1 110.2726 127.4673
#> 5 animID ww_pop1 1227026         1 149.6046 161.8613
#> 6 animID ww_pop1 1227067         1 146.4916 148.4833

# validate the animals with records of one trait
rows <- ebv[ebv$trait == "ww_pop1" & ebv$n_records >= 1L, ]
res <- validate_lr(
  rows[, c("id", "partial")],
  rows[, c("id", "whole")],
  var_a = 300,
  average_inbreeding = 0
)
res$stats
#>                        value
#> n                        150
#> level_bias           -0.5129
#> level_bias_in_GSD   -0.02961
#> dispersion_bias       0.4657
#> accuracy_partial      0.4232
#> average_inbreeding         0
#> var_a                    300
#> rho                   0.5211
#> inc_acc                1.919
```
