# Build the fixture for read_mixvalidate(): a subset of a MiXValidate run.
# 
# Usage: source once from within /validatoR package root to rebuild the files in inst/extdata/mixvalidate/ that are used by the tests.
#
# Source: LogValidationData.txt of the pedigree BLUP run (run_mixvalidate_pblup)
# in other_files/sim_2pops_exchange/mixblup_run/, with two traits (ww_pop1 and
# ww_pop2) and 30000 animals per trait, 15000 of them with records. The
# variance components come from param.par of the same simulation.
# 
# The files in inst/extdata/mixvalidate/ are the reference copy used by the tests.
# Rerun this script only to rebuild them, and only with the source file
# that has the md5 below. Run it from the package root.

# 1. settings
run_dir <- "../other_files/sim_2pops_exchange/mixblup_run"
source_file <- file.path(run_dir, "run_mixvalidate_pblup/LogValidationData.txt")
par_file <- file.path(run_dir, "param.par")
source_md5 <- "a63d801622ce228db87e14b51d0244b9"
out_dir <- "inst/extdata/mixvalidate"
n_per_trait <- 150L # sample this many animals with records per trait for the subset
# the subset has no inbreeding information, so the expected accuracy uses 0
average_inbreeding <- 0
set.seed(2026)

# parse the lines of a LogValidationData.txt file into a data frame
parse_log <- function(lines) {
  # split the lines into fields and keep the data lines
  fields <- strsplit(trimws(lines), "[[:space:]]+")
  is_data <- lengths(fields) == 6L
  values <- do.call(rbind, fields[is_data])

  # store the data lines with their line number in the file
  out <- data.frame(
    line = which(is_data),
    effect = values[, 1L],
    trait = values[, 2L],
    id = values[, 3L],
    n_records = as.integer(values[, 4L]),
    partial = as.numeric(values[, 5L]),
    whole = as.numeric(values[, 6L]),
    stringsAsFactors = FALSE
  )
  return(out)
}

# 2. check that the source file is the one used for the stored subset
if (unname(tools::md5sum(source_file)) != source_md5) {
  warning("the source file differs from the one used for the stored subset")
}

# 3. read the source file and check that it has one effect and that each
# animal appears once per trait, which the sampling per trait relies on
lines <- readLines(source_file, warn = FALSE)
source_data <- parse_log(lines)
stopifnot(
  !anyNA(source_data),
  length(unique(source_data$effect)) == 1L,
  anyDuplicated(source_data[, c("trait", "id")]) == 0L
)

# 4. sample the animals with records of each trait
chosen_ids <- unlist(
  lapply(split(source_data, source_data$trait), function(rows) {
    with_records <- rows$id[rows$n_records >= 1L]
    return(sample(with_records, n_per_trait))
  }),
  use.names = FALSE
)
chosen_ids <- unique(chosen_ids)

# 5. keep all the rows of the chosen animals, in the order of the file
subset_data <- source_data[source_data$id %in% chosen_ids, ]
rownames(subset_data) <- NULL

# 6. write the headers, the empty lines and the lines of the chosen animals
keep <- rep(TRUE, length(lines)) # start by keeping everything
keep[source_data$line] <- FALSE  # drop all the data lines, i.e., keep the headers and empty lines only
keep[subset_data$line] <- TRUE   # bring back the data lines only for the chosen animals
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_file <- file.path(out_dir, "LogValidationData.txt")
writeLines(lines[keep], out_file)

# 7. check that the written file holds exactly the rows of the subset
written <- parse_log(readLines(out_file, warn = FALSE))
columns <- c("effect", "trait", "id", "n_records", "partial", "whole")
stopifnot(identical(written[, columns], subset_data[, columns]))

# 8. copy the parameter file and get the additive variance of each trait
file.copy(par_file, file.path(out_dir, "param.par"), overwrite = TRUE)
# read the parameter file, which has no newline after its last line (thus WARN = FALSE avoids a warning)
par_lines <- readLines(par_file, warn = FALSE)
g_lines <- trimws(grep("\\(animID\\)", par_lines, value = TRUE))
var_a <- as.numeric(sub("^.*[[:space:]]", "", g_lines))
names(var_a) <- sub("\\(animID\\).*$", "", g_lines)
stopifnot(setequal(names(var_a), unique(subset_data$trait)))

# 9. compute the expected statistics in base R for the animals with records
expected <- do.call(
  rbind,
  lapply(split(subset_data, subset_data$trait), function(rows) {
    rows <- rows[rows$n_records >= 1L, ]
    trait <- rows$trait[1L]
    covariance <- stats::cov(rows$partial, rows$whole)
    out <- data.frame(
      trait = trait,
      var_a = var_a[[trait]],
      average_inbreeding = average_inbreeding,
      n = nrow(rows),
      level_bias = mean(rows$partial) - mean(rows$whole),
      dispersion_bias = covariance / stats::var(rows$partial),
      rho = stats::cor(rows$partial, rows$whole),
      accuracy_partial = sqrt(
        covariance / ((1 - average_inbreeding) * var_a[[trait]])
      )
    )
    return(out)
  })
)
utils::write.csv(
  expected,
  file.path(out_dir, "expected_statistics.csv"),
  row.names = FALSE
)
print(expected)
