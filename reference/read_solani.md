# Read the solutions of the animals written by MiXBLUP

Reads a MiXBLUP file with the solutions of the animals, such as
`Solani.out`, or `ValSolaniPartial.txt` and `ValSolaniWhole.txt` from
MiXValidate, and returns the EBVs in a data frame with one row per
animal.

## Usage

``` r
read_solani(file, traits = NULL)
```

## Arguments

- file:

  Character string with the path to the file.

- traits:

  Optional character vector with one name per EBV column of the file, in
  the order of the file, used as the names of the EBV columns. Defaults
  to `NULL`, which names them `ebv_1`, `ebv_2`, and so on.

## Value

A data frame with one row per animal, in the order of the file, and the
columns `id` (character) and one numeric column of EBVs per trait, named
by `traits`.

## Details

### Layout

The solani file has no header and one line per animal: the ID, two dummy
columns and one column of EBVs per trait. The function drops the two
dummy columns. It stops if the lines do not all have the same number of
fields, if a line has fewer than 4 fields, or if an EBV is not a number.

### Traits

The file has no names for its columns. MiXBLUP prints their order in
`MiXBLUP.log`, under "Order of solutions in Solani file", for example
`4. ww_pop1 and animID` and `5. ww_pop2 and animID`. Provide `traits` in
that order, here `c("ww_pop1", "ww_pop2")`. With a model that has more
than one genetic effect, each effect has its own columns, and `traits`
names all of them.

### IDs

The IDs are read as text, so that leading zeros are kept and they match
the IDs of other files. Each animal must appear once: the function stops
if an ID appears more than once.

## Examples

``` r
# read the partial and whole solutions of the subset of a MiXValidate run
# that ships with the validatoR package:
# two traits (ww_pop1 and ww_pop2) were used in the run.
folder <- system.file("extdata", "mixvalidate", package = "validatoR")
partial <- read_solani(
  file.path(folder, "ValSolaniPartial.txt"),
  traits = c("ww_pop1", "ww_pop2")
)
whole <- read_solani(
  file.path(folder, "ValSolaniWhole.txt"),
  traits = c("ww_pop1", "ww_pop2")
)
head(partial)
#>        id  ww_pop1  ww_pop2
#> 1 1226829 151.3546  83.6927
#> 2 1226893 146.1756  90.9031
#> 3 1226914 150.2996  88.6220
#> 4 1227024 110.2726 133.5623
#> 5 1227026 149.6046  80.5705
#> 6 1227067 146.4916  83.4204

# find the validation animals with a record for the first trait
ebv <- read_mixvalidate(file.path(folder, "LogValidationData.txt"))
ids <- ebv$id[ebv$trait == "ww_pop1" & ebv$n_records >= 1L]

# validate the EBVs of the first trait for these animals
res <- validate_lr(
  partial[partial$id %in% ids, c("id", "ww_pop1")],
  whole[whole$id %in% ids, c("id", "ww_pop1")],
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
