# Set by tools/dev/run-package-tests.R. The defaults suit R CMD check, which allows two cores.
test_cores <- function() {
  n <- suppressWarnings(as.integer(Sys.getenv("DNDSR_TEST_CORES", "2")))
  if (is.na(n) || n < 1L) 2L else n
}

# Fast mode leaves out the slowest tests, for use while developing. Run all of them before committing.
fast_tests <- function() nzchar(Sys.getenv("DNDSR_TEST_FAST"))

# Works in a private copy of the bundled example until the test file ends.
use_example_copy <- function() {
  example <- system.file("extdata", "example", package = "dndsR")
  work <- withr::local_tempdir(.local_envir = teardown_env())
  file.copy(list.files(example, full.names = TRUE), work, recursive = TRUE)
  old <- setwd(work)
  withr::defer(setwd(old), teardown_env())
  invisible(work)
}

# Batch commands use a dndsR table only if its record shows which genomes and GFFs it came
# from (R/utils_records.R). A test that writes a table by hand gives it that record here,
# as calculate_dnds (for <comp>_dnds.tsv) or append_annotations (otherwise) would.
as_dndsr_table <- function(path, query_gff, subject_gff, query_fasta = NA_character_, subject_fasta = NA_character_) {
  lines <- readLines(path)
  dir <- dirname(path)
  comp <- sub("_dnds(_annot)?\\.tsv$", "", basename(path))
  ids <- list(query_gff = .md5(query_gff), subject_gff = .md5(subject_gff))
  if (!is.na(query_fasta)) ids$query_fasta <- .md5(query_fasta)
  if (!is.na(subject_fasta)) ids$subject_fasta <- .md5(subject_fasta)
  # A table written by hand is recorded afresh: it and any old record go first (a file without a
  # record is never replaced), then it is published with its record.
  unlink(c(path, .record_of_table(path, dir, comp)))
  .publish_scope(dir = dir, record_file = .record_of_table(path, dir, comp),
                 step = if (grepl("_dnds\\.tsv$", path)) "calculate_dnds" else "append_annotations",
                 identities = ids, expr = writeLines(lines, .out(path)))
  invisible(path)
}
