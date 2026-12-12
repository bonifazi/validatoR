# write the lines to a temporary file and return its path
write_log <- function(lines) {
  # note: the `tempfile()` will be deleted when the R session ends, so the file will not remain on disk
  file <- tempfile(fileext = ".txt")
  writeLines(lines, file)
  return(file)
}

# --------------------------------------------------------------------------
# Block 1. Reading the file
# Tests: A file with two trait blocks is read into one long data frame.
# --------------------------------------------------------------------------

test_that("the blocks are read into one long data frame", {
  # create a file with one block per trait, separated by an empty line
  file <- write_log(c(
    " animID_ww_pop1      ",
    "animID ww_pop1 A1     1    148.60760    144.25030",
    "animID ww_pop1 A2     0    116.50960    136.03530",
    " ",
    " animID_ww_pop2      ",
    "animID ww_pop2 A1     2     90.42530     92.51030"
  ))
  out <- read_mixvalidate(file)

  expect_named(
    out,
    c("effect", "trait", "id", "n_records", "partial", "whole")
  )
  expect_equal(nrow(out), 3L)
  expect_equal(out$trait, c("ww_pop1", "ww_pop1", "ww_pop2"))
  expect_equal(out$id, c("A1", "A2", "A1"))
  expect_equal(out$n_records, c(1L, 0L, 2L))
  expect_equal(out$partial, c(148.6076, 116.5096, 90.4253))
  expect_equal(out$whole, c(144.2503, 136.0353, 92.5103))
})

# --------------------------------------------------------------------------
# Block 2. Errors
# Tests: Files that do not have the layout of LogValidationData.txt.
# --------------------------------------------------------------------------

test_that("a wrong or missing file gives an error", {
  expect_error(read_mixvalidate(1), "single path")
  expect_error(read_mixvalidate(NA_character_), "single path")
  expect_error(read_mixvalidate("no_such_file.txt"), "existing file")
  expect_error(
    read_mixvalidate("no_such_file.txt"),
    "no_such_file.txt was not found",
    fixed = TRUE
  )
})

test_that("a file without data gives an error that names the file", {
  file <- write_log(c(" animID_ww_pop1      ", " "))
  expect_error(read_mixvalidate(file), "does not contain any validation data")
  expect_error(read_mixvalidate(file), basename(file), fixed = TRUE)
})

test_that("lines with the wrong number of fields give an error", {
  file <- write_log(c(
    " animID_ww_pop1      ",
    "animID ww_pop1 A1     1    148.60760    144.25030",
    "animID ww_pop1 A2     0    116.50960"
  ))
  expect_error(read_mixvalidate(file), "layout")
})

test_that("a file that does not start with a header gives an error", {
  # create a file whose first line is a data line
  file <- write_log(c(
    "animID ww_pop1 A1     1    148.60760    144.25030",
    " animID_ww_pop1      "
  ))
  expect_error(read_mixvalidate(file), "layout")
})

test_that("a header that does not match the lines gives an error", {
  file <- write_log(c(
    " animID_ww_pop2      ",
    "animID ww_pop1 A1     1    148.60760    144.25030"
  ))
  expect_error(read_mixvalidate(file), "header of a block")
})

test_that("values that are not numbers give an error", {
  file <- write_log(c(
    " animID_ww_pop1      ",
    "animID ww_pop1 A1     1    abc    144.25030"
  ))
  expect_error(read_mixvalidate(file), "not numbers")
})

# --------------------------------------------------------------------------
# Block 3. Statistics of the subset
# Tests: validate_lr() on the data read from a subset of a MiXValidate run
# gives the statistics computed in base R, built by data-raw/mixvalidate_subset.R.
# --------------------------------------------------------------------------

test_that("validate_lr() reproduces the statistics of the subset", {
  # read the subset and the expected statistics stored with the package
  folder <- system.file("extdata", "mixvalidate", package = "validatoR")
  out <- read_mixvalidate(file.path(folder, "LogValidationData.txt"))
  expected <- read.csv(file.path(folder, "expected_statistics.csv"))

  # check that the subset has animals without records for the filter
  expect_true(any(out$n_records == 0L))

  # check that the expected statistics cover every trait in the subset
  expect_setequal(expected$trait, unique(out$trait))

  # compare the statistics of each trait for the animals with records
  for (trait in expected$trait) {
    rows <- out[out$trait == trait & out$n_records >= 1L, ]
    target <- expected[expected$trait == trait, ]
    res <- validate_lr(
      rows[, c("id", "partial")],
      rows[, c("id", "whole")],
      var_a = target$var_a,
      average_inbreeding = target$average_inbreeding
    )

    expect_equal(res$stats["n", "value"], target$n)
    expect_equal(res$stats["level_bias", "value"], target$level_bias)
    expect_equal(res$stats["dispersion_bias", "value"], target$dispersion_bias)
    expect_equal(res$stats["rho", "value"], target$rho)
    expect_equal(
      res$stats["accuracy_partial", "value"],
      target$accuracy_partial
    )
  }
})
