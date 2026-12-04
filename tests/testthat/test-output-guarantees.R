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
  expect_identical(rec$record_version, 3L)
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

test_that("a file without a record is never replaced, whatever it contains", {
  d <- withr::local_tempdir()
  writeLines("my own notes", file.path(d, "result.tsv"))
  expect_error(unit(d, list(result.tsv = "a\tb")), "does not list unchanged")
  expect_identical(readLines(file.path(d, "result.tsv")), "my own notes")
  # A user's table with a different header is not ours either.
  writeLines(c("gene\tscore", "g1\t3"), file.path(d, "result.tsv"))
  expect_error(unit(d, list(result.tsv = c("a\tb", "1\t2"))), "does not list unchanged")
  # Not even a table with exactly the header the step writes: a schema is not provenance.
  writeLines(c("a\tb", "USER\tDATA"), file.path(d, "result.tsv"))
  expect_error(unit(d, list(result.tsv = c("a\tb", "1\t2"))), "does not list unchanged")
  expect_identical(readLines(file.path(d, "result.tsv")), c("a\tb", "USER\tDATA"))
  # Not tables (for example a FASTA of the same name) are never identified by name alone.
  e <- withr::local_tempdir(); dir.create(file.path(e, "alignments"))
  writeLines(c(">spA", "ATG"), file.path(e, "alignments", "OG1.fasta"))
  expect_error(unit(e, list("alignments/OG1.fasta" = c(">spA", "ATGAAA"))), "does not list unchanged")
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

# ---- Third review (2026-11-30): every path written, every file replaced, every dependency read ----

test_that("no record, log or notice is written through a symbolic link, and a user's folder named like staging is kept", {
  skip_on_os("windows")
  d <- withr::local_tempdir(); other <- withr::local_tempdir()
  victim <- file.path(other, "victim.txt"); writeLines("USER OUTSIDE", victim)
  # The record itself
  file.symlink(victim, file.path(d, "unit_record.json"))
  expect_error(unit(d, list(result.tsv = "a\tb")), "symbolic link")
  expect_identical(readLines(victim), "USER OUTSIDE")
  unlink(file.path(d, "unit_record.json"))
  # A log
  file.symlink(victim, file.path(d, "x.log"))
  expect_error(.dndsr_with_log(file.path(d, "x.log"), "t", expr = 1), "symbolic link")
  expect_identical(readLines(victim), "USER OUTSIDE")
  # A user's file with a log's name
  writeLines("my notes", file.path(d, "y.log"))
  expect_error(.dndsr_with_log(file.path(d, "y.log"), "t", expr = 1), "did not write")
  expect_identical(readLines(file.path(d, "y.log")), "my notes")
  # An enrichment notice
  file.symlink(victim, file.path(d, "C_term_enrichment_notice.json"))
  expect_error(.write_enrichment_notice(d, "C", "term_enrichment", list()), "symbolic link")
  expect_identical(readLines(victim), "USER OUTSIDE")
  # A user's folder whose name looks like a staging folder of this unit
  e <- withr::local_tempdir()
  mine <- file.path(e, paste0(".staging-unit_record.json-", Sys.getpid())); dir.create(mine)
  writeLines("keep", file.path(mine, "data.txt"))
  unit(e, list(result.tsv = "a\tb"))
  expect_identical(readLines(file.path(mine, "data.txt")), "keep")
})

test_that("each file is identified on its own; changed or foreign files are never replaced or retired", {
  skip_on_os("windows")
  d <- withr::local_tempdir()
  # One table with the step's header does not make a user's other file the step's.
  writeLines(c("a\tb", "9\t9"), file.path(d, "result.tsv"))
  writeLines("my notes", file.path(d, "notes.txt"))
  expect_error(unit(d, list(result.tsv = c("a\tb", "1\t2"), notes.txt = "dndsR notes")), "does not list unchanged")
  expect_identical(readLines(file.path(d, "notes.txt")), "my notes")
  # A dangling link in the way is not overwritten.
  e <- withr::local_tempdir()
  file.symlink(file.path(e, "nowhere"), file.path(e, "result.tsv"))
  expect_error(unit(e, list(result.tsv = "a\tb")), "does not list unchanged|symbolic link")
  expect_true(nzchar(Sys.readlink(file.path(e, "result.tsv"))))
  # A recorded output that the user replaced is left in place when the unit no longer writes it.
  f <- withr::local_tempdir()
  unit(f, list(result.tsv = "a\tb", extra.tsv = "c\td"))
  writeLines("the user's replacement", file.path(f, "extra.tsv"))
  expect_warning(unit(f, list(result.tsv = "a\tb")), "changed or replaced since")
  expect_identical(readLines(file.path(f, "extra.tsv")), "the user's replacement")
  # ... and is not overwritten when the unit writes it again.
  expect_error(unit(f, list(result.tsv = "a\tb", extra.tsv = "c\td")), "does not list unchanged")
  # A record of another step does not let this step retire its files.
  g <- withr::local_tempdir()
  unit(g, list(result.tsv = "a\tb"), step = "dnds_summary")
  expect_error(unit(g, list(), step = "term_enrichment"), "belongs to dnds_summary")
  expect_true(file.exists(file.path(g, "result.tsv")))
})

test_that("an upstream file that changes while a step runs stops publication", {
  d <- withr::local_tempdir()
  src <- file.path(d, "genome.fa"); writeLines(">c1\nACGT", src)
  dir.create(file.path(d, "up")); dir.create(file.path(d, "down"))
  unit(file.path(d, "up"), list(table.tsv = "a\tb"), inputs = c(genome = src), step = "extract_cds")
  tab <- file.path(d, "up", "table.tsv")
  expect_identical(unit(file.path(d, "down"), list(result.tsv = "x\ty"), inputs = c(table = tab)), "done")
  expect_error(unit(file.path(d, "down"), list(result.tsv = "x\tz"), inputs = c(table = tab),
                    during = function() writeLines(">c1\nACGA", src)), "changed while")
  expect_identical(readLines(file.path(d, "down", "result.tsv")), "x\ty")
})

test_that("a state contrast publishes nothing if its table changes after it was read", {
  d <- withr::local_tempdir()
  p <- file.path(d, "t.tsv")
  writeLines(c("query_id\tsubject_id\tdNdS\tgroup", paste0("g", 1:40, "\ts", 1:40, "\t", rep(c(0.2, 2), 20), "\t", rep(c("A", "B"), each = 20))), p)
  # The table is changed just after the command has read it.
  real <- .read_id_table
  testthat::local_mocked_bindings(.read_id_table = function(file, ...) {
    x <- real(file, ...)
    if (identical(normalizePath(file), normalizePath(p))) {
      writeLines(c("query_id\tsubject_id\tdNdS\tgroup", paste0("g", 1:40, "\ts", 1:40, "\t0.2\t", rep(c("A", "B"), each = 20))), p)
    }
    x
  })
  expect_error(suppressWarnings(suppressMessages(dnds_state_contrast(dnds_table_file = p, group_col = "group", make_plots = FALSE))),
               "changed while")
  expect_false(file.exists(file.path(d, "t_dnds_state_contrasts.tsv")))
})

test_that("a comparison naming a genome that does not exist, or an incomplete record beside an input, stops the run", {
  d <- withr::local_tempdir()
  df <- data.frame(comparison_name = "C", query_fasta = file.path(d, "absent.fasta"), query_gff = file.path(d, "q.gff"))
  writeLines("##gff-version 3", file.path(d, "q.gff"))
  expect_error(.genome_expect(df, 1), "does not exist")
  unit(d, list(result.tsv = "a\tb"))
  r <- jsonlite::read_json(file.path(d, "unit_record.json")); r$status <- "running"
  writeLines(jsonlite::toJSON(r, auto_unbox = TRUE, null = "null"), file.path(d, "unit_record.json"))
  e <- withr::local_tempdir()
  expect_error(unit(e, list(out.tsv = "x\ty"), inputs = c(table = file.path(d, "result.tsv"))), "incomplete run")
})

test_that("upstream producers are checked, and the first random numbers of a session are recorded", {
  d <- withr::local_tempdir()
  dir.create(file.path(d, "up")); dir.create(file.path(d, "down"))
  unit(file.path(d, "up"), list(table.tsv = "a\tb"), step = "extract_cds")
  unit(file.path(d, "down"), list(result.tsv = "x\ty"), inputs = c(table = file.path(d, "up", "table.tsv")))
  rf <- file.path(d, "up", "unit_record.json"); r <- jsonlite::read_json(rf); r$step <- "append_annotations"
  writeLines(jsonlite::toJSON(r, auto_unbox = TRUE, null = "null", digits = NA), rf)
  expect_error(.check_record(file.path(d, "down", "result.tsv"), file.path(d, "down", "unit_record.json"), rerun = "it"),
               "made by extract_cds")
  had <- exists(".Random.seed", envir = globalenv())
  if (had) { keep <- get(".Random.seed", envir = globalenv()); withr::defer(assign(".Random.seed", keep, envir = globalenv())) }
  rm(list = intersect(".Random.seed", ls(globalenv(), all.names = TRUE)), envir = globalenv())
  e <- withr::local_tempdir()
  unit(e, list(r.tsv = "x"))
  expect_false(is.null(jsonlite::read_json(file.path(e, "unit_record.json"))$rng$state_md5))
})

test_that("a folder of configured executables is identified by its contents", {
  skip_on_os("windows")
  d <- withr::local_tempdir()
  writeLines(c("#!/bin/sh", "echo 1"), file.path(d, "tool")); Sys.chmod(file.path(d, "tool"), "0755")
  a <- .dnds_tool_identity(list(aligner = "diamond", aa_aln_path = d))
  writeLines(c("#!/bin/sh", "echo 2"), file.path(d, "tool"))
  b <- .dnds_tool_identity(list(aligner = "diamond", aa_aln_path = d))
  expect_false(identical(a$other_tools, b$other_tools))
})

# A publication killed at a given call: `when` is R code run before each file.rename and unlink.
killed_publication <- function(d, files, kill_at, on = "rename") {
  script <- file.path(tempfile("kill-"), "kill.R"); dir.create(dirname(script))
  body <- paste(sprintf("writeLines(%s, dndsR:::.out(file.path(%s, %s)))", sapply(files, deparse), deparse(d), sapply(names(files), deparse)), collapse = "; ")
  writeLines(c(sprintf("suppressMessages(library(dndsR, lib.loc = %s))", paste(deparse(.libPaths()), collapse = "")),
               "n <- 0L; rn <- base::file.rename; ul <- base::unlink",
               sprintf("f <- function(from, to) { n <<- n + 1L; if (%s && n == %d) tools::pskill(Sys.getpid(), tools::SIGKILL); rn(from, to) }",
                       if (on == "rename") "TRUE" else "FALSE", kill_at),
               sprintf("g <- function(x, ...) { if (%s && any(endsWith(x, '.pending'))) tools::pskill(Sys.getpid(), tools::SIGKILL); ul(x, ...) }",
                       if (on == "commit") "TRUE" else "FALSE"),
               "for (e in list(baseenv(), .BaseNamespaceEnv)) { unlockBinding('file.rename', e); assign('file.rename', f, envir = e); unlockBinding('unlink', e); assign('unlink', g, envir = e) }",
               sprintf("dndsR:::.publish_scope(dir = %s, record_file = file.path(%s, 'unit_record.json'), step = 'dnds_summary', expr = { %s })",
                       deparse(d), deparse(d), body)),
             script)
  system2(file.path(R.home("bin"), "Rscript"), script, stdout = FALSE, stderr = FALSE)
  unlink(file.path(d, "unit_record.json.lock"), recursive = TRUE)   # no process is running: as the documentation says
}
one_complete_generation <- function(d) {
  r <- jsonlite::read_json(file.path(d, "unit_record.json"), simplifyVector = TRUE)
  all(file.exists(file.path(d, r$files$path))) && identical(unname(.md5(file.path(d, r$files$path))), r$files$md5)
}

test_that("a successful rerun leaves no backup folder behind", {
  # Before this test, the previous record stayed in a hidden `.staging-*.previous` folder after
  # every successful rerun, one more folder per run (found in the targeted review of 2026-12-03).
  d <- withr::local_tempdir()
  for (txt in c("A1", "A2", "A3")) unit(d, list(a.tsv = txt))
  expect_identical(readLines(file.path(d, "a.tsv")), "A3")
  expect_identical(sort(list.files(d, all.files = TRUE, no.. = TRUE)), c("a.tsv", "unit_record.json"))
})

test_that("a run killed at any point of publication leaves one complete generation after recovery", {
  skip_on_os("windows")
  for (same in c(FALSE, TRUE)) for (k in c(1:8, 99)) {
    d <- withr::local_tempdir()
    unit(d, list(a.tsv = "A1", b.tsv = "B1"))
    new <- if (same) list(a.tsv = "A1", b.tsv = "B1") else list(a.tsv = "A2", b.tsv = "B2")
    killed_publication(d, new, k, on = if (k == 99) "commit" else "rename")   # 99: after the new record is in place
    lab <- paste(if (same) "identical" else "different", "bytes, kill", k)
    suppressMessages(.recover_interrupted(.resolved_path(d), file.path(.resolved_path(d), "unit_record.json")))
    expect_true(one_complete_generation(d), label = lab)
    expect_false(file.exists(file.path(d, "unit_record.json.pending")), label = lab)
    expect_length(list.files(d, all.files = TRUE, pattern = "\\.previous$"), 0L)
    # and the next run proceeds normally
    unit(d, list(a.tsv = "A3"))
    expect_identical(readLines(file.path(d, "a.tsv")), "A3", label = lab)
    expect_false(file.exists(file.path(d, "b.tsv")), label = lab)
  }
})

test_that("recovery refuses rather than overwrite a file that now stands in the way, and ignores look-alike folders", {
  skip_on_os("windows")
  d <- withr::local_tempdir()
  unit(d, list(a.tsv = "A1", b.tsv = "B1"))
  killed_publication(d, list(a.tsv = "A2", b.tsv = "B2"), 5)   # old a and b are in the backup
  writeLines("USER", file.path(d, "a.tsv"))
  expect_error(unit(d, list(a.tsv = "A3")), "cannot be undone automatically")
  expect_identical(readLines(file.path(d, "a.tsv")), "USER")
  backup <- list.files(d, all.files = TRUE, pattern = "\\.previous$", full.names = TRUE)
  expect_identical(readLines(file.path(backup, "files", "a.tsv")), "A1")   # the previous file is kept
  # A folder that only looks like a backup, with no pending marker of this unit, is never touched.
  e <- withr::local_tempdir()
  fake <- file.path(e, ".staging-unit_record.json-user.previous"); dir.create(fake)
  writeLines('{"token": "x", "old": [], "new": []}', file.path(fake, ".journal")); writeLines("USER notes", file.path(fake, "notes"))
  unit(e, list(a.tsv = "A1"))
  expect_identical(readLines(file.path(fake, "notes")), "USER notes")
})

test_that("an input reached through a link that is retargeted during the run stops publication", {
  skip_on_os("windows")
  d <- withr::local_tempdir()
  writeLines("A", file.path(d, "A.txt")); writeLines("B", file.path(d, "B.txt"))
  file.symlink(file.path(d, "A.txt"), file.path(d, "input.txt"))
  out <- withr::local_tempdir()
  expect_error(unit(out, list(r.tsv = "x"), inputs = c(input = file.path(d, "input.txt")),
                    during = function() { unlink(file.path(d, "input.txt")); file.symlink(file.path(d, "B.txt"), file.path(d, "input.txt")) }),
               "changed while")
  # A file added to a folder the work picks files from is a change too.
  snap <- .snapshot_inputs(dirs = d)
  writeLines("new", file.path(d, "added.nwk"))
  expect_true(length(.snapshot_changes(snap)) > 0L)
})

test_that("records of an earlier format are refused, and so are empty genome fields", {
  d <- withr::local_tempdir()
  unit(d, list(result.tsv = "a\tb"))
  rec <- file.path(d, "unit_record.json"); r <- jsonlite::read_json(rec); r$record_version <- 2L
  writeLines(jsonlite::toJSON(r, auto_unbox = TRUE, null = "null", digits = NA), rec)
  expect_error(.check_record(file.path(d, "result.tsv"), rec, rerun = "it"), "earlier version")
  gff <- file.path(d, "g.gff"); writeLines("##gff-version 3", gff)
  for (v in list("", NA_character_)) {
    expect_error(.genome_expect(data.frame(comparison_name = "C", query_fasta = v, query_gff = gff), 1), "gives no query fasta")
  }
})

test_that("auxiliary files: dndsR's own are rewritten, changed or foreign ones are not", {
  d <- withr::local_tempdir()
  log <- file.path(d, "x.log")
  .dndsr_with_log(log, "t", expr = 1)
  .dndsr_with_log(log, "t", expr = 2)                # its own log, unchanged: rewritten
  cat("user line\n", file = log, append = TRUE)
  expect_error(.dndsr_with_log(log, "t", expr = 3), "did not write")
  expect_match(readLines(log)[length(readLines(log))], "user line")
})

# ---- Fifth review (2026-11-30) ------------------------------------------------------------------

test_that("recovery never follows links inside its backup, and keeps files it did not put there", {
  skip_on_os("windows")
  d <- withr::local_tempdir(); other <- withr::local_tempdir()
  dir.create(file.path(d, "sub"))
  unit(d, list("sub/a.tsv" = "A1", b.tsv = "B1"))
  killed_publication(d, list("sub/a.tsv" = "A2", b.tsv = "B2"), 6)   # renames: marker, journal, record, b, sub/a: all old are in the backup
  b <- list.files(d, all.files = TRUE, pattern = "\\.previous$", full.names = TRUE)
  writeLines("outside", file.path(other, "a.tsv"))
  unlink(file.path(b, "files", "sub"), recursive = TRUE); file.symlink(other, file.path(b, "files", "sub"))
  expect_error(suppressMessages(.recover_interrupted(.resolved_path(d), file.path(.resolved_path(d), "unit_record.json"))),
               "outside itself")
  expect_identical(readLines(file.path(other, "a.tsv")), "outside")
  # A genuine backup with a file added to it: recovery completes, the added file stays.
  e <- withr::local_tempdir()
  unit(e, list(a.tsv = "A1"))
  killed_publication(e, list(a.tsv = "A2"), 4)
  b <- list.files(e, all.files = TRUE, pattern = "\\.previous$", full.names = TRUE)
  writeLines("USER notes", file.path(b, "notes"))
  expect_warning(suppressMessages(.recover_interrupted(.resolved_path(e), file.path(.resolved_path(e), "unit_record.json"))), "Left")
  expect_identical(readLines(file.path(b, "notes")), "USER notes")
  expect_true(one_complete_generation(e))
})

test_that("a file whose output is being written, or was interrupted, is not read as an external input", {
  skip_on_os("windows")
  d <- withr::local_tempdir()
  unit(d, list(a.tsv = "A1"))
  killed_publication(d, list(a.tsv = "A2"), 4)   # renames: marker, journal, record: the record is in the backup
  expect_false(file.exists(file.path(d, "unit_record.json")))
  out <- withr::local_tempdir()
  expect_error(unit(out, list(r.tsv = "x"), inputs = c(t = file.path(d, "a.tsv"))), "being written")
})

test_that("a record remembers where a linked input led, and later steps check it", {
  skip_on_os("windows")
  d <- withr::local_tempdir()
  writeLines("A", file.path(d, "A.txt")); writeLines("B", file.path(d, "B.txt"))
  file.symlink(file.path(d, "A.txt"), file.path(d, "genome.txt"))
  dir.create(file.path(d, "up")); dir.create(file.path(d, "down"))
  unit(file.path(d, "up"), list(t.tsv = "x\ty"), inputs = c(genome = file.path(d, "genome.txt")), step = "extract_cds")
  unlink(file.path(d, "genome.txt")); file.symlink(file.path(d, "B.txt"), file.path(d, "genome.txt"))
  expect_error(unit(file.path(d, "down"), list(r.tsv = "1"), inputs = c(t = file.path(d, "up", "t.tsv"))), "leads to another file|changed since")
})

test_that("a journal that cannot be written stops publication before anything moves", {
  d <- withr::local_tempdir()
  unit(d, list(a.tsv = "A1"))
  real <- base::file.rename
  testthat::local_mocked_bindings(file.rename = function(from, to) if (endsWith(to, ".journal")) FALSE else real(from, to), .package = "base")
  expect_error(unit(d, list(a.tsv = "A2")), "Could not write the journal")
  expect_identical(readLines(file.path(d, "a.tsv")), "A1")
  expect_false(file.exists(file.path(d, "unit_record.json.pending")))
  expect_true(one_complete_generation(d))
})

test_that("the list of auxiliary files is locked properly, must be dndsR's, and keeps interrupted logs dndsR's", {
  d <- withr::local_tempdir()
  dir.create(file.path(d, ".dndsr-files.lock")); writeLines("someone's", file.path(d, ".dndsr-files.lock", "notes"))
  withr::local_options(dndsR.lock_wait = 0.2)
  expect_error(.dndsr_with_log(file.path(d, "x.log"), "t", expr = 1), "Could not lock")
  expect_identical(readLines(file.path(d, ".dndsr-files.lock", "notes")), "someone's")
  e <- withr::local_tempdir()
  writeLines('{"settings": {"a": 1}}', file.path(e, ".dndsr-files.json"))
  expect_error(.dndsr_with_log(file.path(e, "x.log"), "t", expr = 1), "not dndsR's list")
  expect_false(file.exists(file.path(e, "x.log")))
  # A log dndsR was writing when its run was killed is still dndsR's.
  f <- withr::local_tempdir(); log <- file.path(f, "x.log")
  .aux_done(log, open = TRUE); writeLines("[t] started=... (killed)", log)
  expect_silent(.aux_target(log))
})

test_that("default-PATH tools are identified by their bytes, not their version", {
  skip_on_os("windows")
  d <- withr::local_tempdir()
  bin <- file.path(d, "mafft"); writeLines(c("#!/bin/sh", "echo v7"), bin); Sys.chmod(bin, "0755")
  withr::local_envvar(PATH = paste(d, Sys.getenv("PATH"), sep = .Platform$path.sep))
  a <- .dnds_tool_identity(list(aligner = "diamond", aa_aln_tool = "mafft"))
  writeLines(c("#!/bin/sh", "echo v7", "exit 1"), bin)
  b <- .dnds_tool_identity(list(aligner = "diamond", aa_aln_tool = "mafft"))
  expect_false(identical(a$other_tools, b$other_tools))
})

test_that("folder listings are of the files picked from them, not of folders nested inside", {
  d <- withr::local_tempdir()
  snap <- .snapshot_inputs(dirs = d)
  dir.create(file.path(d, "out", "run"), recursive = TRUE); writeLines("x", file.path(d, "out", "run", "y"))
  expect_length(.snapshot_changes(snap), 1L)   # the new folder "out" itself is a new name
  snap2 <- .snapshot_inputs(dirs = d)
  writeLines("z", file.path(d, "out", "run", "z"))
  expect_length(.snapshot_changes(snap2), 0L)
})
