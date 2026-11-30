# The output guarantee, tested beyond the original audit cases (second independent review of the
# corrections, 2026-11-30, findings 1-13): a result is used only if it, and everything it was made
# from, is unchanged since dndsR made it; dndsR never writes or removes a file it cannot identify as
# its own; inputs that change while a step runs make it publish nothing. Expected values are the
# files and messages the synthetic cases determine, not values taken from dndsR's output.

skip_if_not_installed("orthologr")
skip_if_not_installed("txdbmaker")

unit <- function(dir, files, step = "dnds_summary", inputs = character(0), record = "unit_record.json", during = NULL) {
  .publish_scope(dir = dir, record_file = file.path(dir, record), step = step, inputs = inputs,
                 expr = {
                   for (f in names(files)) writeLines(files[[f]], .out(file.path(dir, f)))
                   if (!is.null(during)) during()
                   "done"
                 })
}

# ---- 1. Later steps check everything a table was made from, back to the genomes -------------

test_that("a managed pipeline refuses downstream steps after a genome, a dN/dS table or the comparison file changes", {
  skip_if(Sys.which("diamond") == "", "DIAMOND is not on PATH")
  d <- withr::local_tempdir()
  file.copy(list.files(system.file("extdata", "example", package = "dndsR"), full.names = TRUE), d, recursive = TRUE)
  withr::local_dir(d)
  cf <- "comparison_file.txt"
  suppressMessages(extract_cds(comparison_file = cf, output_dir = "out"))
  suppressMessages(suppressWarnings(calculate_dnds(comparison_file = cf, output_dir = "out", comp_cores = test_cores())))
  suppressMessages(append_annotations(comparison_file = cf, output_dir = "out"))
  ok <- suppressMessages(suppressWarnings(dnds_summary(comparison_file = cf, output_dir = "out", make_plots = FALSE)))
  expect_length(ok, 1L)
  rec <- jsonlite::read_json("out/example_AvB/example_AvB_dnds_annot_record.json")
  expect_identical(rec$record_version, 2L)
  expect_false(is.null(rec$input_records$dnds))        # the annotation knows the dN/dS record it used

  # (a) The genome changes after extraction (one byte; the file keeps its time).
  genome <- readLines("spA.fasta")
  t0 <- file.mtime("spA.fasta")
  writeLines(c(genome, ">extra", "ACGT"), "spA.fasta"); Sys.setFileTime("spA.fasta", t0)
  expect_error(suppressMessages(append_annotations(comparison_file = cf, output_dir = "out")), "changed")
  expect_warning(suppressMessages(dnds_summary(comparison_file = cf, output_dir = "out", make_plots = FALSE)), "changed")
  expect_error(suppressMessages(calculate_dnds(comparison_file = cf, output_dir = "out", comp_cores = 1)), "different fasta|changed")
  writeLines(genome, "spA.fasta")

  # (b) The raw dN/dS table is edited and the annotation is not rerun.
  raw <- "out/example_AvB/example_AvB_dnds.tsv"
  keep <- readLines(raw)
  x <- utils::read.delim(raw); x$dNdS <- 5
  utils::write.table(x, raw, sep = "\t", quote = FALSE, row.names = FALSE)
  expect_warning(suppressMessages(dnds_summary(comparison_file = cf, output_dir = "out", make_plots = FALSE)), "changed since")
  expect_error(suppressMessages(append_annotations(comparison_file = cf, output_dir = "out")), "changed since")
  writeLines(keep, raw)

  # (c) The comparison file now names another genome (a copy that differs).
  writeLines(c(genome, ">other", "ACGT"), "spA2.fasta")
  writeLines("example_AvB spA2.fasta spA.gff3 spB.fasta spB.gff3", "cf2.txt")
  expect_error(suppressMessages(append_annotations(comparison_file = "cf2.txt", output_dir = "out")), "different query fasta")

  # Unchanged inputs: everything still runs.
  expect_length(suppressMessages(suppressWarnings(dnds_summary(comparison_file = cf, output_dir = "out", make_plots = FALSE))), 1L)
})

test_that("records are matched by path, producer step and version", {
  d <- withr::local_tempdir()
  dir.create(file.path(d, "a")); dir.create(file.path(d, "b"))
  unit(d, list("a/result.tsv" = "x\ty"))
  file.copy(file.path(d, "a/result.tsv"), file.path(d, "b/result.tsv"))
  rec <- file.path(d, "unit_record.json")
  expect_silent(.check_record(file.path(d, "a/result.tsv"), rec, rerun = "it"))
  expect_error(.check_record(file.path(d, "b/result.tsv"), rec, rerun = "it"), "not listed")          # same bytes, other path
  expect_error(.check_record(file.path(d, "a/result.tsv"), rec, rerun = "it", step = "append_annotations"), "not of append_annotations")
  r <- jsonlite::read_json(rec); r$step_version <- 999L
  writeLines(jsonlite::toJSON(r, auto_unbox = TRUE, null = "null"), rec)
  expect_error(.check_record(file.path(d, "a/result.tsv"), rec, rerun = "it"), "earlier version")
})

test_that("an input changed while a step runs stops publication; the previous outputs stay", {
  d <- withr::local_tempdir()
  input <- file.path(d, "input.txt"); writeLines("old input", input)
  unit(d, list(result.tsv = "first"), inputs = c(input = input))
  expect_error(unit(d, list(result.tsv = "second"), inputs = c(input = input), during = function() writeLines("new input", input)),
               "changed while")
  expect_identical(readLines(file.path(d, "result.tsv")), "first")
  # The record still describes the run made from the old input.
  old <- file.path(d, "old.txt"); writeLines("old input", old)
  expect_identical(jsonlite::read_json(file.path(d, "unit_record.json"))$inputs$input, unname(tools::md5sum(old)))
})

# ---- 3, 5. Files dndsR cannot identify as its own are never written over or removed ---------

test_that("retirement does not follow a symbolic link out of the output folder", {
  skip_on_os("windows")
  d <- withr::local_tempdir(); other <- withr::local_tempdir()
  dir.create(file.path(d, "sub"))
  unit(d, list("sub/result.tsv" = "dndsR's"))
  writeLines("unrelated", file.path(other, "result.tsv"))
  unlink(file.path(d, "sub"), recursive = TRUE)
  file.symlink(other, file.path(d, "sub"))
  expect_error(unit(d, list()), "symbolic link")
  expect_identical(readLines(file.path(other, "result.tsv")), "unrelated")
})

test_that("a first run never replaces a file it cannot identify as an earlier dndsR output", {
  d <- withr::local_tempdir()
  writeLines("my own notes", file.path(d, "result.tsv"))
  expect_error(unit(d, list(result.tsv = "a\tb")), "cannot identify")
  expect_identical(readLines(file.path(d, "result.tsv")), "my own notes")
  # A user's table with a different header is not ours either.
  writeLines(c("gene\tscore", "g1\t3"), file.path(d, "result.tsv"))
  expect_error(unit(d, list(result.tsv = c("a\tb", "1\t2"))), "cannot identify")
  # A table with exactly the header the step writes is its own earlier output (made before records).
  writeLines(c("a\tb", "9\t9"), file.path(d, "result.tsv"))
  unit(d, list(result.tsv = c("a\tb", "1\t2")))
  expect_identical(readLines(file.path(d, "result.tsv")), c("a\tb", "1\t2"))
  # Not tables (for example a FASTA of the same name) are never identified by name alone.
  e <- withr::local_tempdir(); dir.create(file.path(e, "alignments"))
  writeLines(c(">spA", "ATG"), file.path(e, "alignments", "OG1.fasta"))
  expect_error(unit(e, list("alignments/OG1.fasta" = c(">spA", "ATGAAA"))), "cannot identify")
  expect_identical(readLines(file.path(e, "alignments", "OG1.fasta")), c(">spA", "ATG"))
})

test_that("calculate_dnds keeps orthologr's files in the unit; a failing engine leaves user files and the previous result", {
  skip_if(Sys.which("diamond") == "", "DIAMOND is not on PATH")
  d <- withr::local_tempdir()
  file.copy(list.files(system.file("extdata", "example", package = "dndsR"), full.names = TRUE), d, recursive = TRUE)
  withr::local_dir(d)
  suppressMessages(extract_cds(comparison_file = "comparison_file.txt", output_dir = "."))
  suppressMessages(suppressWarnings(calculate_dnds(comparison_file = "comparison_file.txt", output_dir = ".", comp_cores = 1,
                                                   store_locally = TRUE)))
  rec <- jsonlite::read_json("example_AvB/example_AvB_dnds_record.json", simplifyVector = TRUE)
  kept <- list.files("example_AvB/orthologr_alignment_files", recursive = TRUE)
  expect_gt(length(kept), 0L)
  expect_true(all(file.path("orthologr_alignment_files", kept) %in% rec$files$path))   # owned by the unit
  writeLines("mine", "example_AvB/orthologr_alignment_files/notes.txt")
  before <- tools::md5sum("example_AvB/example_AvB_dnds_record.json")
  failing <- orthologr::dNdS
  body(failing) <- quote(stop("injected engine failure"))   # same arguments, so dndsR accepts the call
  testthat::local_mocked_bindings(dNdS = failing, .package = "orthologr")
  expect_error(suppressMessages(calculate_dnds(comparison_file = "comparison_file.txt", output_dir = ".", comp_cores = 1,
                                               overwrite = TRUE, store_locally = TRUE)), "injected engine failure")
  expect_identical(readLines("example_AvB/orthologr_alignment_files/notes.txt"), "mine")
  expect_identical(tools::md5sum("example_AvB/example_AvB_dnds_record.json"), before)
  expect_true(all(file.exists(file.path("example_AvB", rec$files$path))))
})

# ---- 8. Any accepted output name gets its own record ------------------------------------------

test_that("an annotation written to a .txt file is the annotation, with a separate record", {
  d <- withr::local_tempdir()
  gff <- file.path(d, "a.gff3")
  writeLines(c("##gff-version 3", "c1\t.\tgene\t1\t90\t.\t+\t.\tID=g1;Ontology_term=GO:0008150"), gff)
  dn <- file.path(d, "t_dnds.tsv")
  writeLines(c("query_id\tsubject_id\tdN\tdS\tdNdS", "g1\tg1\t0.1\t0.2\t0.5"), dn)
  out <- file.path(d, "annot.txt")
  suppressMessages(append_annotations(dnds_file = dn, query_gff = gff, subject_gff = gff, output_file = out))
  expect_match(readLines(out, n = 1L), "^query_id\t")
  expect_true(file.exists(file.path(d, "annot_record.json")))
  expect_error(.record_path_for(file.path(d, "x_record.json")), "cannot end in _record.json")
})

# ---- 9. A unit this invocation no longer produces does not stay looking current --------------

test_that("an automatic contrast that is now skipped retires its earlier result", {
  d <- withr::local_tempdir()
  for (comp in c("c1", "c2")) dir.create(file.path(d, comp))
  gff <- file.path(d, "a.gff3"); writeLines("##gff-version 3", gff)
  fa1 <- file.path(d, "g1.fa"); writeLines(c(">c1", "ACGT"), fa1)
  fa2 <- file.path(d, "g2.fa"); writeLines(c(">c1", "ACGA"), fa2)
  tab <- c("query_id\tsubject_id\tdN\tdS\tdNdS", paste0("g", 1:6, "\ts", 1:6, "\t0.1\t0.2\t", c(0.2, 0.4, 0.6, 1.2, 2, 3)))
  for (comp in c("c1", "c2")) {
    p <- file.path(d, comp, paste0(comp, "_dnds_annot.tsv")); writeLines(tab, p)
    as_dndsr_table(p, gff, gff, query_fasta = if (comp == "c1") fa1 else fa2, subject_fasta = fa1)
  }
  writeLines(c(sprintf("c1 %s %s %s %s", fa1, gff, fa1, gff), sprintf("c2 %s %s %s %s", fa2, gff, fa1, gff)), file.path(d, "cf.txt"))
  run <- function(...) suppressMessages(suppressWarnings(dnds_contrast(comparison_file = file.path(d, "cf.txt"), output_dir = d,
                                                                       make_plots = FALSE, ...)))
  out <- run(assume_shared_ids = TRUE)
  expect_true(all(file.exists(out)))
  expect_error(run(), "No contrast outputs")
  expect_false(any(file.exists(out)))
  rec <- list.files(file.path(d, "contrast"), pattern = "_record\\.json$", full.names = TRUE)
  expect_match(jsonlite::read_json(rec)$counts$status, "^skipped")
})

# ---- 10. Empty results keep the schema of a full one ------------------------------------------

test_that("covariate enrichment with every dS zero writes a header-only table instead of failing", {
  skip_if_not_installed("GO.db")
  d <- withr::local_tempdir()
  p <- file.path(d, "z_dnds_annot.tsv")
  writeLines(c("query_id\tsubject_id\tdS\tdNdS\tq_len\tq_go", paste0("g", 1:4, "\ts", 1:4, "\t0\t1\t300\tGO:0008150")), p)
  out <- suppressMessages(suppressWarnings(covariate_enrichment(dnds_annot_file = p, sides = "query", terms = "go", threads = 1)))
  t <- utils::read.delim(list.files(d, pattern = "_GO_covariate_enrichment\\.tsv$", full.names = TRUE))
  expect_identical(nrow(t), 0L)
  expect_true(all(c("term", "p_adj", "model") %in% names(t)))
})

test_that("empty term enrichment has the label column of a full one", {
  d <- withr::local_tempdir()
  p <- file.path(d, "e_dnds_annot.tsv")
  writeLines(c("query_id\tsubject_id\tdNdS\tq_kegg", paste0("g", 1:4, "\ts", 1:4, "\t0.1\tK0000", 1:4)), p)
  suppressMessages(suppressWarnings(term_enrichment(dnds_annot_file = p, sides = "query", terms = "kegg", make_plots = FALSE, threads = 1)))
  t <- utils::read.delim(list.files(d, pattern = "_KEGG_enrichment\\.tsv$", full.names = TRUE))
  expect_identical(nrow(t), 0L)
  expect_true("label" %in% names(t))
})

# ---- 11, 13. dN/dS identity and the bootstrap state -------------------------------------------

test_that("the dN/dS identity follows the configured aligner and fills orthologr's defaults", {
  skip_on_os("windows")
  d <- withr::local_tempdir()
  bin <- file.path(d, "diamond")
  writeLines(c("#!/bin/sh", "echo tool version 1"), bin); Sys.chmod(bin, "0755")
  a <- .dnds_tool_identity(list(aligner = "diamond", aligner_path = bin))
  writeLines(c("#!/bin/sh", "echo tool version 2"), bin)
  b <- .dnds_tool_identity(list(aligner = "diamond", aligner_path = d))   # a folder holding it
  expect_identical(a$aligner_version, "tool version 1")
  expect_identical(b$aligner_version, "tool version 2")
  expect_false(identical(a$aligner_bin_md5, b$aligner_bin_md5))
  # Spelling out a default, or giving options in another order, is the same request.
  base <- list(aligner = "diamond", eval = "1E-5")
  expect_identical(.dnds_key_settings(c(base, list(store_locally = FALSE)), "Comeron"), .dnds_key_settings(base, "Comeron"))
  expect_identical(.dnds_key_settings(list(eval = "1E-5", aligner = "diamond"), "Comeron"), .dnds_key_settings(base, "Comeron"))
  expect_false(identical(.dnds_key_settings(c(base, list(store_locally = TRUE)), "Comeron"), .dnds_key_settings(base, "Comeron")))
})

test_that("a dN/dS result is not reused when any file of its unit changed", {
  d <- withr::local_tempdir()
  .publish_scope(dir = d, record_file = file.path(d, "c_dnds_record.json"), step = "calculate_dnds",
                 identities = list(key = "k"), expr = {
                   writeLines("query_id\tsubject_id", .out(file.path(d, "c_dnds.tsv")))
                   writeLines("query_id\tflags", .out(file.path(d, "c_dnds_reliability.tsv")))
                 })
  rf <- file.path(d, "c_dnds_record.json"); tsv <- file.path(d, "c_dnds.tsv")
  expect_null(.dnds_reuse_problem(rf, tsv, "k", character(0), list(), list()))
  writeLines("wrong flags", file.path(d, "c_dnds_reliability.tsv"))
  expect_match(.dnds_reuse_problem(rf, tsv, "k", character(0), list(), list()), "c_dnds_reliability.tsv")
})

test_that("records hold the random-number state, so bootstrap results can be told apart", {
  d <- withr::local_tempdir()
  set.seed(1); unit(d, list(r.tsv = "x"))
  s1 <- jsonlite::read_json(file.path(d, "unit_record.json"))$rng
  set.seed(2); unit(d, list(r.tsv = "x"))
  s2 <- jsonlite::read_json(file.path(d, "unit_record.json"))$rng
  expect_false(identical(s1$state_md5, s2$state_md5))
  expect_identical(s1$kind, s2$kind)
})

