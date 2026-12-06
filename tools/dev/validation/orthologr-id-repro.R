# Minimal reproduction with orthologr only (synthetic data).
suppressMessages(library(orthologr))
cat("orthologr", as.character(packageVersion("orthologr")), "data.table", as.character(packageVersion("data.table")), R.version.string, "\n")
set.seed(1)
bases <- c("A", "C", "G", "T")
codons <- do.call(paste0, expand.grid(bases, bases, bases)); codons <- codons[!codons %in% c("TAA", "TAG", "TGA")]
query <- lapply(1:4, function(i) c("ATG", sample(codons, 150, TRUE), "TAA"))
subject <- lapply(query, function(g) { g[sample(2:151, 12)] <- sample(codons, 12); g })
write_fa <- function(x, ids, file) writeLines(as.vector(rbind(paste0(">", ids), vapply(x, paste, "", collapse = ""))), file)
run <- function(label, query_ids, subject_ids) {
  d <- file.path(tempdir(), label); dir.create(d)
  write_fa(query, query_ids, file.path(d, "q.fasta")); write_fa(subject, subject_ids, file.path(d, "s.fasta"))
  res <- tryCatch(suppressWarnings(suppressMessages(dNdS(file.path(d, "q.fasta"), file.path(d, "s.fasta"), aligner = "diamond",
    sensitivity_mode = "fast", seq_type = "cds", format = "fasta", ortho_detection = "RBH", dnds_est.method = "Comeron",
    comp_cores = 1, quiet = TRUE, clean_folders = TRUE, print_citation = FALSE))), error = function(e) e)
  cat("\n--", label, "| subject names given:", subject_ids, "| query names given:", query_ids, "\n")
  if (inherits(res, "error")) cat("ERROR:", conditionMessage(res), "\n") else print(as.data.frame(res)[, c("query_id", "subject_id", "dN", "dS")])
}
setwd(tempdir())
run("plain_names", c("ga", "gb", "gc", "gd"), c("sa", "sb", "sc", "sd"))
run("datelike_subject", c("ga", "gb", "gc", "gd"), c("1-3-1", "sb", "sc", "sd"))
run("datelike_query", c("2019-03-01", "gb", "gc", "gd"), c("sa", "sb", "sc", "sd"))
