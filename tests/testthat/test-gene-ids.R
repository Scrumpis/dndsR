# Gene identifiers stay as written through calculate_dnds and every reader (R/ids.R).

test_that("identifier columns keep the exact text, and other columns read as before", {
  f <- tempfile(fileext = ".tsv")
  writeLines(c("query_id\tsubject_id\tdS\tq_go\tn", "NA\t007\t0.1\tNA\t1", "T\tNA\tNA\tGO:1\t2", "010\t\t0.3\t\tNA"), f)
  t <- dndsR:::.read_id_table(f, quote = "", comment.char = "")
  old <- utils::read.table(f, header = TRUE, sep = "\t", quote = "", comment.char = "", stringsAsFactors = FALSE)
  expect_identical(t$query_id, c("NA", "T", "010"))
  expect_identical(t$subject_id, c("007", "NA", ""))
  expect_identical(t[c("dS", "q_go", "n")], old[c("dS", "q_go", "n")])
})

test_that("different inputs that would write one output file are refused", {
  dir <- tempfile("shared-"); dir.create(file.path(dir, "a"), recursive = TRUE); dir.create(file.path(dir, "b"))
  files <- file.path(dir, c("a", "b"), "genome.fasta"); invisible(file.create(files))
  tasks <- data.frame(fasta = files, gff = files, cds_path = "out/genome_CDS.fasta")
  expect_error(dndsR:::.stop_shared_outputs(tasks), "same output file")
  same <- tasks[c(1, 1), ]                     # one genome used twice is one task, not a conflict
  expect_true(dndsR:::.stop_shared_outputs(same))
  tasks$cds_path <- c("out/a_CDS.fasta", "out/b_CDS.fasta")
  expect_true(dndsR:::.stop_shared_outputs(tasks))
})

test_that("a rejected input leaves the working directory unchanged", {
  skip_if_not_installed("orthologr")
  skip_if_not_installed("Biostrings")
  dir <- tempfile("wd-"); dir.create(dir)
  q <- file.path(dir, "q.fasta"); s <- file.path(dir, "s.fasta")
  writeLines(c(">g1", "ATGAAATAA", ">g1", "ATGAAATAA"), q); writeLines(c(">s1", "ATGAAATAA"), s)
  before <- getwd()
  # Refused before any alignment; aligner = "blast" skips the DIAMOND check, so this runs without DIAMOND.
  expect_error(suppressMessages(dndsR::calculate_dnds(query_seq = q, subject_seq = s, comparison_name = "x", output_dir = dir,
                                                      comp_cores = 1, aligner = "blast")), "unique")
  expect_identical(getwd(), before)
})

test_that("temporary identifiers are unique, ordered like the originals, and reversible", {
  dir <- tempfile("map-"); dir.create(dir)
  f <- file.path(dir, "in.fasta"); out <- file.path(dir, "out.fasta")
  # Numbers, leading zeros, dates, scientific notation, logical and missing-value words, punctuation.
  ids <- c("sb", "007", "7", "1-3-1A", "100801599", "1e5", "NA", "T", "TRUE", "2019-03-01", "a,b", "x|y", "it's", "#1", "Z.1")
  writeLines(as.vector(rbind(paste0(">", ids, " a description"), rep(c("ATGaaa"), length(ids)), "TAA")), f)
  map <- dndsR:::.write_safe_fasta(f, out, "dndsrq")
  got <- readLines(out)
  new <- sub("^>", "", got[startsWith(got, ">")])
  expect_identical(anyDuplicated(new), 0L)
  expect_true(all(grepl("^dndsrq[0-9]{2}$", new)))
  expect_identical(unname(map[new]), ids)                                    # file order kept, reversible
  expect_identical(unname(map[sort(new, method = "radix")]), sort(ids, method = "radix"))
  expect_identical(got[!startsWith(got, ">")], readLines(f)[!startsWith(readLines(f), ">")])
  expect_identical(dndsR:::.original_ids(rev(new), map), rev(ids))
  expect_null(dndsR:::.original_ids(c(new[1], NA), map))                     # never guessed from row order
  expect_null(dndsR:::.original_ids("7", map))
  writeLines(c(">g1", "ATG", ">g1 other", "ATG"), f)
  expect_error(dndsR:::.write_safe_fasta(f, out, "dndsrq"), "unique.*g1")
  writeLines(c("> g1", "ATG"), f)
  expect_error(dndsR:::.write_safe_fasta(f, out, "dndsrq"), "no name")
})

test_that("identifier columns are read as text", {
  f <- tempfile(fileext = ".tsv")
  writeLines(c("query_id\tsubject_id\tdS", "007\tT\t0.1", "010\tF\t0.2"), f)
  t <- dndsR:::.read_id_table(f, quote = "", comment.char = "")
  expect_identical(t$query_id, c("007", "010"))
  expect_identical(t$subject_id, c("T", "F"))
  expect_type(t$dS, "double")
})

test_that("the final check rejects IDs that are not input names, and spots damaged tables", {
  skip_if_not_installed("Biostrings")
  q <- tempfile(fileext = ".fasta"); s <- tempfile(fileext = ".fasta")
  writeLines(c(">ga description", "ATGAAATAA", ">gb", "ATGAAATAA"), q)
  writeLines(c(">1-3-1", "ATGAAATAA", ">sb", "ATGAAATAA"), s)
  expect_true(dndsR:::.check_dnds_ids(data.frame(query_id = c("ga", "gb"), subject_id = c("1-3-1", "sb")), q, s, "x"))
  # What orthologr returned for a date-like first name: the date re-formatted, every other ID NA.
  bad <- data.frame(query_id = c("ga", "gb"), subject_id = c("1-03-01", NA))
  expect_error(dndsR:::.check_dnds_ids(bad, q, s, "x"), "2 of 2 subject IDs unknown")
  t <- tempfile(fileext = ".tsv")
  utils::write.table(bad, t, sep = "\t", quote = FALSE, row.names = FALSE)
  expect_true(dndsR:::.dnds_ids_look_damaged(t, q, s))
  expect_false(dndsR:::.dnds_ids_look_damaged(t, file.path(tempdir(), "absent.fasta"), s))
})

test_that("awkward gene names give the same orthologs and estimates as plain ones, end to end", {
  skip_on_os("windows")
  skip_if_not_installed("orthologr")
  skip_if(!nzchar(Sys.which("diamond")), "DIAMOND not installed")
  set.seed(1)
  bases <- c("A", "C", "G", "T")
  codons <- do.call(paste0, expand.grid(bases, bases, bases))
  codons <- codons[!codons %in% c("TAA", "TAG", "TGA")]
  query <- lapply(1:10, function(i) c("ATG", sample(codons, 150, TRUE), "TAA"))
  subject <- lapply(query, function(g) { g[sample(2:151, 14)] <- sample(codons, 14); g })
  query[[11]] <- query[[1]]                  # one pair with identical queries: a tie between two genes
  subject[[11]] <- subject[[1]]
  # Awkward names, with plain names in the same C-locale order so that tie-breaking is comparable.
  awkward_q <- c("007", "1-3-1A", "100801599", "1e5", "2019-03-01", "7", "NA", "T", "TRUE", "a,b", "x|y")
  awkward_s <- c("0001", "1-3-1", "10", "1.5", "2020-01-02", "3", "FALSE", "Inf", "it's", "s,1", "z#2")
  plain <- function(x, prefix) { p <- character(length(x)); p[order(x, method = "radix")] <- sprintf("%s%02d", prefix, seq_along(x)); p }
  dir <- tempfile("e2e-"); dir.create(dir)
  write <- function(x, ids, file) writeLines(as.vector(rbind(paste0(">", ids), vapply(x, paste, "", collapse = ""))), file)
  run <- function(name, q_ids, s_ids, extra_bad = FALSE) {
    d <- file.path(dir, name); dir.create(d)
    q <- query; qn <- q_ids
    if (extra_bad) { q <- c(q, list(c(query[[2]], "A"))); qn <- c(qn, "bad-1") }   # not a whole number of codons
    write(q, qn, file.path(d, "q.fasta")); write(subject, s_ids, file.path(d, "s.fasta"))
    suppressMessages(suppressWarnings(dndsR::calculate_dnds(query_seq = file.path(d, "q.fasta"), subject_seq = file.path(d, "s.fasta"),
                                                            comparison_name = name, output_dir = d, comp_cores = 1)))
    read <- function(f) utils::read.delim(file.path(d, name, f), colClasses = "character", quote = "", comment.char = "", na.strings = NULL)
    list(dnds = read(paste0(name, "_dnds.tsv")), dir = file.path(d, name))
  }
  a <- run("awkward", awkward_q, awkward_s, extra_bad = TRUE)
  p <- run("plain", plain(awkward_q, "q"), plain(awkward_s, "s"))
  back_q <- stats::setNames(awkward_q, plain(awkward_q, "q"))
  back_s <- stats::setNames(awkward_s, plain(awkward_s, "s"))
  expect_gt(nrow(p$dnds), 8L)
  expect_identical(a$dnds$query_id, unname(back_q[p$dnds$query_id]))
  expect_identical(a$dnds$subject_id, unname(back_s[p$dnds$subject_id]))
  values <- setdiff(names(p$dnds), c("query_id", "subject_id"))
  expect_identical(a$dnds[values], p$dnds[values])                            # every estimate and hit statistic
  expect_true(all(a$dnds$query_id %in% awkward_q) && all(a$dnds$subject_id %in% awkward_s))
  # Saved alignments carry the original names, however "yes" is written.
  k <- file.path(dir, "kept"); dir.create(k)
  write(query, plain(awkward_q, "q"), file.path(k, "q.fasta")); write(subject, awkward_s, file.path(k, "s.fasta"))
  suppressMessages(suppressWarnings(dndsR::calculate_dnds(query_seq = file.path(k, "q.fasta"), subject_seq = file.path(k, "s.fasta"),
                                                          comparison_name = "kept", output_dir = k, comp_cores = 1, store_locally = 1)))
  kept <- list.files(file.path(k, "kept", "orthologr_alignment_files"), recursive = TRUE, full.names = TRUE)
  expect_gt(length(kept), 0L)
  expect_false(any(grepl("^>dndsr", unlist(lapply(kept, readLines, warn = FALSE)))))
  # The discarded sequence is reported under its own name.
  bad <- readLines(file.path(a$dir, "q.fasta_corrupted_cds_seqs.fasta"))
  # A second run over the same folder, with other names and nothing discarded, must not relabel or keep
  # the earlier file of discarded sequences.
  expect_true(">bad-1" %in% bad)
  expect_false(any(grepl("dndsr", bad)))
  write(query, plain(awkward_q, "q"), file.path(dirname(a$dir), "q.fasta"))
  # With a relative output directory, as on the command line.
  withr::with_dir(dirname(a$dir), suppressMessages(suppressWarnings(
    dndsR::calculate_dnds(query_seq = "q.fasta", subject_seq = "s.fasta", comparison_name = "awkward", output_dir = ".", comp_cores = 1, overwrite = TRUE))))
  expect_false(file.exists(file.path(a$dir, "q.fasta_corrupted_cds_seqs.fasta")))
})
