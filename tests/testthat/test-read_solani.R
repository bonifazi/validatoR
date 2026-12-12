# write the lines to a temporary file and return its path
write_solani <- function(lines) {
  # note: the `tempfile()` will be deleted when the R session ends, so the file will not remain on disk
  file <- tempfile(fileext = ".txt")
  writeLines(lines, file)
  return(file)
}

# --------------------------------------------------------------------------
# Block 1. Reading the file
# Tests: A file with two traits is read into one row per animal, with the
# names of the traits provided or the default names.
# --------------------------------------------------------------------------

test_that("the solutions are read into one row per animal", {
  # create a file with the layout of MiXBLUP: ID, two dummy columns, two EBVs
  file <- write_solani(c(
    "791751                     0        0     -17.0747     -13.2618",
    "791752                     0        0     -0.94489      -1.3136",
    "791753                     0        0       2.4388       1.7517"
  ))
  out <- read_solani(file, traits = c("ww_pop1", "ww_pop2"))

  expect_named(out, c("id", "ww_pop1", "ww_pop2"))
  expect_equal(nrow(out), 3L)
  expect_type(out$id, "character")
  expect_equal(out$id, c("791751", "791752", "791753"))
  expect_equal(out$ww_pop1, c(-17.0747, -0.94489, 2.4388))
  expect_equal(out$ww_pop2, c(-13.2618, -1.3136, 1.7517))
})

test_that("the EBV columns get default names without traits", {
  file <- write_solani(c(
    "A1 0 0 1.5 2.5",
    "A2 0 0 3.5 4.5"
  ))
  out <- read_solani(file)

  expect_named(out, c("id", "ebv_1", "ebv_2"))
})

test_that("a file with one trait and empty lines is read", {
  # create a file with one EBV column, an empty line and a line with spaces only
  file <- write_solani(c(
    "007 0 0 1.5",
    "",
    "   ",
    "008 0 0 -2.5"
  ))
  out <- read_solani(file, traits = "ww")

  expect_named(out, c("id", "ww"))
  expect_equal(out$id, c("007", "008"))
  expect_equal(out$ww, c(1.5, -2.5))
})

test_that("an ID written as NA is kept as text", {
  file <- write_solani(c(
    "NA 0 0 1.5",
    "A2 0 0 2.5"
  ))
  out <- read_solani(file, traits = "ww")

  expect_equal(out$id, c("NA", "A2"))
})

# --------------------------------------------------------------------------
# Block 2. Errors
# Tests: Wrong arguments and files that do not have the layout of a Solani
# file.
# --------------------------------------------------------------------------

test_that("a wrong or missing file gives an error", {
  expect_error(read_solani(1), "single path")
  expect_error(read_solani(NA_character_), "single path")
  expect_error(read_solani("no_such_file.txt"), "existing file")
  expect_error(
    read_solani("no_such_file.txt"),
    "no_such_file.txt was not found",
    fixed = TRUE
  )
})

test_that("wrong names of the traits give an error", {
  file <- write_solani("A1 0 0 1.5 2.5")
  expect_error(read_solani(file, traits = 1), "unique, non-empty names")
  expect_error(
    read_solani(file, traits = character(0)),
    "unique, non-empty names"
  )
  expect_error(
    read_solani(file, traits = c("a", NA)),
    "unique, non-empty names"
  )
  expect_error(
    read_solani(file, traits = c("a", "")),
    "unique, non-empty names"
  )
  expect_error(
    read_solani(file, traits = c("a", "a")),
    "unique, non-empty names"
  )
  expect_error(
    read_solani(file, traits = c("id", "a")),
    "unique, non-empty names"
  )
})

test_that("a number of traits that does not match the file gives an error", {
  file <- write_solani("A1 0 0 1.5 2.5")
  expect_error(read_solani(file, traits = "ww_pop1"), "one name per EBV column")
})

test_that("a file without solutions gives an error that names the file", {
  file <- write_solani(c("", "  "))
  expect_error(read_solani(file), "does not contain any solutions")
  expect_error(read_solani(file), basename(file), fixed = TRUE)
})

test_that("lines with different numbers of fields give an error", {
  file <- write_solani(c(
    "A1 0 0 1.5 2.5",
    "A2 0 0 3.5"
  ))
  expect_error(read_solani(file), "layout of a Solani file")
})

test_that("lines with fewer than 4 fields give an error", {
  file <- write_solani(c("A1 0 0", "A2 0 0"))
  expect_error(read_solani(file), "layout of a Solani file")
})

test_that("values that are not numbers give an error", {
  file <- write_solani(c(
    "A1 0 0 1.5 2.5",
    "A2 0 0 3.5 abc"
  ))
  expect_error(
    read_solani(file),
    "not numbers in the EBV columns: the first one is abc, on line 2"
  )
})

test_that("EBVs written as NA or NaN give an error", {
  file <- write_solani(c(
    "A1 0 0 1.5 NA",
    "A2 0 0 3.5 4.5"
  ))
  expect_error(read_solani(file), "not numbers")

  file <- write_solani(c(
    "A1 0 0 1.5 NaN",
    "A2 0 0 3.5 4.5"
  ))
  expect_error(read_solani(file), "not numbers")
})

test_that("an animal that appears more than once gives an error", {
  file <- write_solani(c(
    "A1 0 0 1.5",
    "A2 0 0 2.5",
    "A1 0 0 3.5"
  ))
  expect_error(read_solani(file), "more than once: A1")
})

# --------------------------------------------------------------------------
# Block 3. Solutions of the subset
# Tests: The solutions of the subset of a MiXValidate run, built by
# data-raw/solani_subset.R, give the same EBVs as LogValidationData.txt for the
# validation animals.
# --------------------------------------------------------------------------

test_that("the Solani files agree with LogValidationData.txt", {
  # read the partial and whole solutions and the validation data of the subset
  folder <- system.file("extdata", "mixvalidate", package = "validatoR")
  traits <- c("ww_pop1", "ww_pop2")
  partial <- read_solani(
    file.path(folder, "ValSolaniPartial.txt"),
    traits = traits
  )
  whole <- read_solani(file.path(folder, "ValSolaniWhole.txt"), traits = traits)
  ebv <- read_mixvalidate(file.path(folder, "LogValidationData.txt"))

  # check that the two Solani files have the same animals, in the same order
  expect_equal(partial$id, whole$id)

  # check that every validation animal of the subset is in the Solani files
  expect_setequal(partial$id, unique(ebv$id))

  # compare the EBVs of each trait, matched by ID
  for (trait in traits) {
    rows <- ebv[ebv$trait == trait, ]
    position <- match(rows$id, partial$id)
    expect_equal(partial[[trait]][position], rows$partial)
    expect_equal(whole[[trait]][position], rows$whole)
  }
})
