# Build the fixture for read_solani(): the partial and whole solutions of the
# animals in the subset of a MiXValidate run.
#
# Usage: source once from within /validatoR package root, after
# data-raw/mixvalidate_subset.R, to rebuild ValSolaniPartial.txt and
# ValSolaniWhole.txt in inst/extdata/mixvalidate/, which are used by the
# example and the tests.
#
# Source: ValSolaniPartial.txt and ValSolaniWhole.txt of the pedigree BLUP run
# (run_mixvalidate_pblup) in other_files/sim_2pops_exchange/mixblup_run/, the
# run that LogValidationData.txt of the subset comes from. Each line has the
# ID, two dummy columns and the EBVs of ww_pop1 and ww_pop2 (420000 animals).
#
# The animals are those of the stored LogValidationData.txt subset, so that the
# tests can check that both readers give the same EBVs. The lines are copied
# unchanged. Rerun this script only to rebuild the files, and only with the
# source files that have the md5 below. Run it from the package root.

# 1. settings
run_dir <- "../other_files/sim_2pops_exchange/mixblup_run/run_mixvalidate_pblup"
out_dir <- "inst/extdata/mixvalidate"
source_md5 <- c(
  ValSolaniPartial.txt = "5615e29bdb672348c2813f373e983b28",
  ValSolaniWhole.txt = "f6e75d36543cdd024a9923492921c323"
)

# 2. get the IDs of the animals in the stored LogValidationData.txt subset
log_lines <- readLines(
  file.path(out_dir, "LogValidationData.txt"),
  warn = FALSE
)
log_fields <- strsplit(trimws(log_lines), "[[:space:]]+")
log_fields <- log_fields[lengths(log_fields) == 6L]
ids <- unique(vapply(log_fields, function(x) x[3L], character(1L))) # convert IDs in 3rd col to chr vector
stopifnot(length(ids) > 0L)

# 3. loop over the two solution files and write the lines of the chosen animals
for (file_name in names(source_md5)) {
  source_file <- file.path(run_dir, file_name)

  # check that the source file is the one used for the stored subset
  if (unname(tools::md5sum(source_file)) != source_md5[[file_name]]) {
    warning(
      "the source file ",
      file_name,
      " differs from the one used for the stored subset"
    )
  }

  # find the lines of the chosen animals by the ID in the first field
  lines <- readLines(source_file, warn = FALSE)
  line_ids <- sub("[[:space:]].*$", "", trimws(lines))
  keep <- line_ids %in% ids # ids to keep (from LogValidationData.txt), in the order of the source file

  # check that each chosen animal has exactly one line
  stopifnot(
    sum(keep) == length(ids),
    setequal(line_ids[keep], ids)
  )

  # write the lines unchanged, in the order of the source file
  out_file <- file.path(out_dir, file_name)
  writeLines(lines[keep], out_file)

  # check that the written file holds exactly the chosen lines
  stopifnot(identical(readLines(out_file, warn = FALSE), lines[keep]))
  cat(file_name, ":", sum(keep), "animals written\n")
}
