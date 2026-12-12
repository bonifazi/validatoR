#' Read the solutions of the animals written by MiXBLUP
#'
#' Reads a MiXBLUP file with the solutions of the animals, such as
#' `Solani.out`, or `ValSolaniPartial.txt` and `ValSolaniWhole.txt` from
#' MiXValidate, and returns the EBVs in a data frame with one row per animal.
#'
#' @param file Character string with the path to the file.
#' @param traits Optional character vector with one name per EBV column of the
#'   file, in the order of the file, used as the names of the EBV columns.
#'   Defaults to `NULL`, which names them `ebv_1`, `ebv_2`, and so on.
#'
#' @returns A data frame with one row per animal, in the order of the file,
#'   and the columns `id` (character) and one numeric column of EBVs per trait,
#'   named by `traits`.
#'
#' @details
#' ## Layout
#'
#' The solani file has no header and one line per animal: the ID, two dummy columns
#' and one column of EBVs per trait. The function drops the two dummy columns.
#' It stops if the lines do not all have the same number of fields, if a line
#' has fewer than 4 fields, or if an EBV is not a number.
#'
#' ## Traits
#'
#' The file has no names for its columns. MiXBLUP prints their order in
#' `MiXBLUP.log`, under "Order of solutions in Solani file", for example
#' `4. ww_pop1 and animID` and `5. ww_pop2 and animID`. Provide `traits` in that
#' order, here `c("ww_pop1", "ww_pop2")`. With a model that has more than one
#' genetic effect, each effect has its own columns, and `traits` names all of
#' them.
#'
#' ## IDs
#'
#' The IDs are read as text, so that leading zeros are kept and they match the
#' IDs of other files. Each animal must appear once: the function stops if an ID
#' appears more than once.
#'
#' @examples
#' # read the partial and whole solutions of the subset of a MiXValidate run
#' # that ships with the validatoR package:
#' # two traits (ww_pop1 and ww_pop2) were used in the run.
#' folder <- system.file("extdata", "mixvalidate", package = "validatoR")
#' partial <- read_solani(
#'   file.path(folder, "ValSolaniPartial.txt"),
#'   traits = c("ww_pop1", "ww_pop2")
#' )
#' whole <- read_solani(
#'   file.path(folder, "ValSolaniWhole.txt"),
#'   traits = c("ww_pop1", "ww_pop2")
#' )
#' head(partial)
#'
#' # find the validation animals with a record for the first trait
#' ebv <- read_mixvalidate(file.path(folder, "LogValidationData.txt"))
#' ids <- ebv$id[ebv$trait == "ww_pop1" & ebv$n_records >= 1L]
#'
#' # validate the EBVs of the first trait for these animals
#' res <- validate_lr(
#'   partial[partial$id %in% ids, c("id", "ww_pop1")],
#'   whole[whole$id %in% ids, c("id", "ww_pop1")],
#'   var_a = 300,
#'   average_inbreeding = 0
#' )
#' res$stats
#'
#' @export
read_solani <- function(file, traits = NULL) {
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

  # check the names of the traits when they are provided
  if (
    !is.null(traits) &&
      (!is.character(traits) ||
        length(traits) == 0L ||
        anyNA(traits) ||
        !all(nzchar(traits)) ||
        anyDuplicated(traits) > 0L ||
        "id" %in% traits)
  ) {
    stop(
      "`traits` must be a character vector of unique, non-empty names, ",
      "other than \"id\".",
      call. = FALSE
    )
  }

  # count the fields of each line, so that the layout is checked before the file is read
  n_fields <- unique(utils::count.fields(
    file,
    quote = "", # a Solani file has no quotes
    comment.char = "" # a Solani file has no comments
  ))
  # check that the file is not empty
  if (length(n_fields) == 0L) {
    stop(file_label, " does not contain any solutions.", call. = FALSE)
  }

  # check that all lines have the same number of fields and at least 4 fields
  if (length(n_fields) != 1L || n_fields < 4L) {
    stop(
      file_label,
      " does not have the layout of a Solani file: each line must have ",
      "the same number of fields, at least 4 (the ID, two dummy columns and ",
      "one EBV per trait).",
      call. = FALSE
    )
  }

  n_ebv <- n_fields - 3L

  # if traits are not provided, name the EBV columns, with the names provided or with ebv_1, ebv_2, ...
  if (is.null(traits)) {
    traits <- paste0("ebv_", seq_len(n_ebv))
  }
  # check that the number of names matches the number of EBV columns
  if (length(traits) != n_ebv) {
    stop(
      "`traits` must have one name per EBV column: the file has ",
      n_ebv,
      " EBV columns, and ",
      length(traits),
      " names were provided.",
      call. = FALSE
    )
  }

  # read the IDs as text and the EBVs as numbers into a data frame, and skip the two dummy columns
  out <- tryCatch(
    utils::read.table(
      file,
      colClasses = c("character", "NULL", "NULL", rep("numeric", n_ebv)),
      col.names = c("id", "dummy_1", "dummy_2", traits),
      na.strings = character(0), # keep an ID written as NA as text
      quote = "", # a Solani file has no quotes
      comment.char = "" # a Solani file has no comments
    ),
    error = function(e) {
      # replace the error of scan() on a value that is not a number, and keep any other error as it is
      if (grepl("expected", conditionMessage(e), fixed = TRUE)) {
        # get the value that is not a number from the message of scan(), for example abc from "got 'abc'"
        bad_value <- sub("^.*got '(.*)'.*$", "\\1", conditionMessage(e))
        # find the first line of the file with that value, to show it in the error
        line <- grep(bad_value, readLines(file, warn = FALSE), fixed = TRUE)[1L]
        stop(
          file_label,
          " has values that are not numbers in the EBV columns: ",
          "the first one is ",
          bad_value,
          ", on line ",
          line,
          ".",
          call. = FALSE
        )
      }
      stop(e)
    }
  )

  # check that all EBVs are numbers (needed as read.table() reads NaN as a number)
  if (anyNA(unlist(out[traits], use.names = FALSE))) {
    stop(
      file_label,
      " has values that are not numbers in the EBV columns.",
      call. = FALSE
    )
  }

  # check that each animal appears once
  if (anyDuplicated(out$id) > 0L) {
    stop(
      file_label,
      " has animals that appear more than once: ",
      .show_some(unique(out$id[duplicated(out$id)])),
      ".",
      call. = FALSE
    )
  }

  return(out)
}
