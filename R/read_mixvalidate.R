#' Read the validation data written by MiXValidate
#'
#' Reads the `LogValidationData.txt` file from MiXValidate and
#' returns the partial and whole EBV of the validation
#' animals in one long data frame.
#'
#' @param file Character string with the path to the `LogValidationData.txt`
#'   file.
#'
#' @returns A data frame with one row per validation animal, effect and trait,
#'   in the order of the file, and the columns `effect` (character, the
#'   validated genetic effect), `trait` (character), `id` (character),
#'   `n_records` (integer, the number of data records of the animal),
#'   `partial` (numeric, EBV from the partial evaluation) and `whole`
#'   (numeric, EBV from the whole evaluation).
#'
#' @details
#' ## Layout
#'
#' The file has one block per effect and trait. Each block starts with a
#' header line (the effect and the trait joined by an underscore) and is
#' followed by one line per animal with six fields. The function stops if the
#' file does not have this layout.
#'
#' ## Records
#'
#' `n_records` is the number of records of the animal itself for individual
#' validation. Note that animals without records are kept in the output.
#' If you want to reproduce the first table in `MiXBLUP.log` you will need to
#' keep the rows with `n_records >= 1`.
#'
#' @examples
#' # read the subset of a MiXValidate run that ships with the package
#' file <- system.file(
#'   "extdata", "mixvalidate", "LogValidationData.txt",
#'   package = "validatoR"
#' )
#' ebv <- read_mixvalidate(file)
#' head(ebv)
#'
#' # validate the animals with records of one trait
#' rows <- ebv[ebv$trait == "ww_pop1" & ebv$n_records >= 1L, ]
#' res <- validate_lr(
#'   rows[, c("id", "partial")],
#'   rows[, c("id", "whole")],
#'   var_a = 300,
#'   average_inbreeding = 0
#' )
#' res$stats
#'
#' @export
read_mixvalidate <- function(file) {
  # check the path to the file
  if (!is.character(file) || length(file) != 1L || is.na(file)) {
    stop("`file` must be a single path to a file.", call. = FALSE)
  }
  if (!file.exists(file)) {
    stop(
      "`file` must be the path to an existing file: ",
      file,
      " was not found.",
      call. = FALSE
    )
  }

  # write the path to the file in the error messages, so that the file is known when several files are read in a loop
  file_label <- paste0("`file` (", file, ")")

  # read the lines of the file
  lines <- trimws(readLines(file, warn = FALSE))
  # drop empty lines
  lines <- lines[nzchar(lines)]

  # split the lines into fields and find the header and data lines
  fields <- strsplit(
    lines,
    "[[:space:]]+", # split on one or more spaces
    perl = TRUE
  ) # perl = TRUE is faster than the default
  n_fields <- lengths(fields)
  is_header <- n_fields == 1L
  is_data <- n_fields == 6L
  if (!any(is_data)) {
    stop(file_label, " does not contain any validation data.", call. = FALSE)
  }
  if (!all(is_header | is_data) || !is_header[1L]) {
    stop(
      file_label,
      " does not have the layout of a LogValidationData.txt file: ",
      "each block must start with a header line followed by lines with ",
      "6 fields.",
      call. = FALSE
    )
  }

  # append all data lines into one matrix
  values <- do.call(rbind, fields[is_data])
  # create a data frame with all columns from the matrix
  # and convert
  # number of records to integer
  # and EBV to numeric
  out <- data.frame(
    effect = values[, 1L],
    trait = values[, 2L],
    id = values[, 3L],
    n_records = suppressWarnings(as.integer(values[, 4L])), # stronger warning checks are done below
    partial = suppressWarnings(as.numeric(values[, 5L])),
    whole = suppressWarnings(as.numeric(values[, 6L])),
    stringsAsFactors = FALSE
  )
  if (anyNA(out$n_records) || anyNA(out$partial) || anyNA(out$whole)) {
    stop(
      file_label,
      " has values that are not numbers in the fields for the number ",
      "of records and the EBV.",
      call. = FALSE
    )
  }

  # check that the header of each block matches the effect and trait
  block_header <- lines[is_header][cumsum(is_header)[is_data]]
  if (any(block_header != paste(out$effect, out$trait, sep = "_"))) {
    stop(
      file_label,
      " does not have the layout of a LogValidationData.txt file: ",
      "the header of a block must be the effect and the trait joined by an ",
      "underscore.",
      call. = FALSE
    )
  }

  return(out)
}
