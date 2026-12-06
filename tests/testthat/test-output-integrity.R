# Outputs must describe the current inputs, settings and code (independent audit of dev at
# 2bc882e, 2026-11-30: findings F01-F12). Each expected value here is the sequence or number
# the synthetic inputs determine, worked out by hand, not taken from dndsR's output.

skip_if_no_bioc <- function() {
  for (p in c("GenomicFeatures", "txdbmaker", "Biostrings", "Rsamtools")) skip_if_not_installed(p)
}
gff_one_gene <- function(seqid, start, end, cds_attrs = "ID=cd1;Parent=t1") {
  c("##gff-version 3",
    sprintf("%s\t.\tgene\t%d\t%d\t.\t+\t.\tID=g1", seqid, start, end),
    sprintf("%s\t.\tmRNA\t%d\t%d\t.\t+\t.\tID=t1;Parent=g1", seqid, start, end),
    sprintf("%s\t.\tCDS\t%d\t%d\t.\t+\t0\t%s", seqid, start, end, cds_attrs))
}

test_that("F01: a stale .fai beside the genome does not change the extracted CDS", {
  skip_if_no_bioc()
  d <- withr::local_tempdir()
  chr2 <- "ATGAAACCCGGGTTTCCCAAAGGGCCCTTTAAACCCGGG"
  fa <- file.path(d, "g.fa")
  gff <- file.path(d, "g.gff")
  writeLines(gff_one_gene("chr2", 10, 24), gff)
  writeLines(c(">chr1", strrep("A", 30), ">chr2", chr2), fa)
  Rsamtools::indexFa(fa) # an index of this first version, left beside the genome
  writeLines(c(">chr1", strrep("A", 33), ">chr2", chr2), fa) # chr1 grows; chr2 unchanged
  suppressMessages(extract_cds("C", query_fasta = fa, query_gff = gff, output_dir = file.path(d, "out"), overwrite = TRUE))
  # chr2:10-24 of the current file, whatever the old index says.
  expect_identical(readLines(file.path(d, "out/C/g_CDS.fasta"))[2], "GGGTTTCCCAAAGGG")
})

test_that("F01: a genome in a read-only folder is extracted without writing an index there", {
  skip_if_no_bioc()
  skip_on_os("windows")
  d <- withr::local_tempdir()
  gdir <- file.path(d, "genome")
  dir.create(gdir)
  fa <- file.path(gdir, "g.fa")
  writeLines(c(">chr2", "ATGAAACCCGGGTTTCCCAAAGGGCCCTTTAAACCCGGG"), fa)
  gff <- file.path(d, "g.gff")
  writeLines(gff_one_gene("chr2", 10, 24), gff)
  Sys.chmod(gdir, "0555")
  withr::defer(Sys.chmod(gdir, "0755"))
  suppressMessages(extract_cds("C", query_fasta = fa, query_gff = gff, output_dir = file.path(d, "out")))
  expect_identical(readLines(file.path(d, "out/C/g_CDS.fasta"))[2], "GGGTTTCCCAAAGGG")
  expect_false(file.exists(paste0(fa, ".fai")))
})

test_that("F01: the private index is removed after extraction, and when indexing fails", {
  skip_if_no_bioc()
  d <- withr::local_tempdir()
  left <- function() list.files(tempdir(), pattern = "^dndsr_fai_")
  start <- left()
  fa <- file.path(d, "g.fa")
  writeLines(c(">chr2", "ATGAAACCCGGGTTTCCCAAAGGGCCCTTTAAACCCGGG"), fa)
  gff <- file.path(d, "g.gff")
  writeLines(gff_one_gene("chr2", 10, 24), gff)
  suppressMessages(extract_cds("C", query_fasta = fa, query_gff = gff, output_dir = file.path(d, "out")))
  expect_setequal(left(), start)
  bad <- file.path(d, "bad.fa")
  writeLines(c(">a", "ACGT", "AC", "ACGT"), bad) # lines of unequal length: Rsamtools refuses to index
  expect_error(.fresh_fasta_index(bad))
  expect_setequal(left(), start)
  ix <- .fresh_fasta_index(fa)
  expect_identical(utils::read.delim(ix$fai, header = FALSE)[[2]], 39L)
  unlink(ix$dir, recursive = TRUE)
})

fake_codeml <- function(dir, exit) {
  bin <- file.path(dir, paste0("codeml-exit", exit))
  writeLines(c("#!/bin/sh", paste("cp", shQuote(normalizePath(test_path("fixtures", "codeml", "model0.mlc"))), "codeml.mlc"),
               "echo 'Error: failed optimization; check convergence'", paste("exit", exit)), bin)
  Sys.chmod(bin, "0755")
  bin
}
paml_ctx <- function(bin, overwrite = FALSE) {
  list(settings = list(omega_starts = 0.4, kappa_start = 2, codon_freq_code = 2, timeout = 30),
       version = "4.10.10", overwrite = overwrite, bin = bin)
}
paml_dir <- function(d) {
  p <- file.path(d, "paml")
  dir.create(file.path(p, "M0"), recursive = TRUE)
  writeLines(" 8 3", file.path(p, "alignment.phy"))
  writeLines("((spA,spB),spC);", file.path(p, "M0", "tree.nwk"))
  p
}

test_that("F04: codeml that exits with an error is a failed fit, even with a parseable output", {
  skip_on_os("windows")
  d <- withr::local_tempdir()
  p <- paml_dir(d)
  fit <- .paml_fit(paml_ctx(fake_codeml(d, 1)), p, NULL, "M0", paste0("sp", LETTERS[1:8]))
  expect_false(fit$ok)
  expect_identical(fit$reason, "codeml_error")
  expect_match(fit$detail, "exited with status 1")
  expect_false(file.exists(file.path(p, "M0", "start1", "codeml.mlc")))
  expect_true(file.exists(file.path(p, "M0", "start1", "codeml.log")))
})

test_that("F04: a start is reused only after a successful exit", {
  skip_on_os("windows")
  d <- withr::local_tempdir()
  p <- paml_dir(d)
  tips <- paste0("sp", LETTERS[1:8])
  ok <- .paml_fit(paml_ctx(fake_codeml(d, 0)), p, NULL, "M0", tips)
  expect_true(ok$ok)
  expect_true(file.exists(file.path(p, "M0", "start1", "codeml.ok")))
  # The same engine is not run again: the successful start is reused. (Another executable, even one
  # reporting the same version, is not: test-output-guarantees.R.)
  again <- .paml_fit(paml_ctx(fake_codeml(d, 0)), p, NULL, "M0", tips)
  expect_true(again$ok)
  # A start folder left by a failed run (output present, no marker) is never reused.
  unlink(file.path(p, "M0", "start1", "codeml.ok"))
  failed <- .paml_fit(paml_ctx(fake_codeml(d, 1)), p, NULL, "M0", tips)
  expect_false(failed$ok)
})

test_that("F05: terms on a CDS without an ID reach its gene", {
  d <- withr::local_tempdir()
  gff <- file.path(d, "g.gff")
  writeLines(gff_one_gene("chr1", 1, 15, "Parent=t1;Dbxref=GO:0008150,InterPro:IPR000001"), gff)
  tsv <- file.path(d, "d.tsv")
  utils::write.table(data.frame(query_id = "g1", subject_id = "g1", dNdS = 0.2), tsv, sep = "\t", quote = FALSE, row.names = FALSE)
  out <- suppressMessages(append_annotations(dnds_file = tsv, query_gff = gff, subject_gff = gff, output_file = file.path(d, "a.tsv")))
  a <- utils::read.delim(file.path(d, "a.tsv"))
  expect_identical(a$q_go, "GO:0008150")
  expect_identical(a$q_ipr, "IPR000001")
  expect_identical(a$s_go, "GO:0008150")
})

test_that("F05: an ID-less feature with two parents annotates both, and coordinates are unchanged", {
  d <- withr::local_tempdir()
  gff <- file.path(d, "g.gff")
  writeLines(c("##gff-version 3",
               "chr1\t.\tgene\t1\t30\t.\t+\t.\tID=g1",
               "chr1\t.\tgene\t101\t130\t.\t+\t.\tID=g2",
               "chr1\t.\tmRNA\t1\t30\t.\t+\t.\tID=t1;Parent=g1",
               "chr1\t.\tmRNA\t101\t130\t.\t+\t.\tID=t2;Parent=g2",
               "chr1\t.\texon\t1\t30\t.\t+\t.\tParent=t1,t2;Ontology_term=GO:0003674"), gff)
  tsv <- file.path(d, "d.tsv")
  utils::write.table(data.frame(query_id = c("g1", "g2"), subject_id = c("g2", "g1"), dNdS = c(0.2, 0.3)), tsv,
                     sep = "\t", quote = FALSE, row.names = FALSE)
  suppressMessages(append_annotations(dnds_file = tsv, query_gff = gff, subject_gff = gff, output_file = file.path(d, "a.tsv")))
  a <- utils::read.delim(file.path(d, "a.tsv"))
  expect_identical(a$q_go, c("GO:0003674", "GO:0003674"))
  expect_identical(a$q_gff_start, c(1L, 101L))
  expect_identical(a$q_gff_end, c(30L, 130L))
})

test_that("F05: features that have an ID are unaffected, even one that normalizes to empty; orphan Parents are ignored", {
  d <- withr::local_tempdir()
  gff <- file.path(d, "g.gff")
  writeLines(c(gff_one_gene("chr1", 1, 15, "ID=gene-;Parent=t1;Dbxref=GO:0008150"),
               "chr1\t.\texon\t1\t15\t.\t+\t.\tParent=missing;Ontology_term=GO:0003674"), gff)
  tsv <- file.path(d, "d.tsv")
  utils::write.table(data.frame(query_id = "g1", subject_id = "g1", dNdS = 0.2), tsv, sep = "\t", quote = FALSE, row.names = FALSE)
  suppressWarnings(suppressMessages(append_annotations(dnds_file = tsv, query_gff = gff, subject_gff = gff, output_file = file.path(d, "a.tsv"))))
  a <- utils::read.delim(file.path(d, "a.tsv"))
  # As before the fix: the CDS has an ID ("gene-"), so it is not treated as anonymous, and
  # the exon's Parent names no feature, so its term goes nowhere.
  expect_false("q_go" %in% names(a) && any(grepl("GO:", a$q_go)))
})

# ---- Output records and publication (R/utils_records.R): F07-F12, D1-D7 ----

wtab <- function(x, p) utils::write.table(x, p, sep = "\t", quote = FALSE, row.names = FALSE)

test_that("F07: a CDS is extracted afresh after the genome or options change; unrequested proteins are retired", {
  skip_if_no_bioc()
  d <- withr::local_tempdir()
  fa <- file.path(d, "q.fa"); gff <- file.path(d, "q.gff")
  writeLines(gff_one_gene("chr1", 1, 15, "ID=c1;Parent=t1"), gff)
  writeLines(c(">chr1", "ATGAAACCCGGGTAA"), fa)
  out <- file.path(d, "x")
  suppressMessages(extract_cds("C", query_fasta = fa, query_gff = gff, output_dir = out, export_proteins = TRUE))
  expect_true(file.exists(file.path(out, "C", "q_AA.fasta")))
  writeLines(c(">chr1", "ATGTTTCCCGGGTAA"), fa)
  suppressMessages(extract_cds("C", query_fasta = fa, query_gff = gff, output_dir = out, group_by = "tx"))
  expect_identical(readLines(file.path(out, "C", "q_CDS.fasta")), c(">t1", "ATGTTTCCCGGGTAA"))
  expect_false(file.exists(file.path(out, "C", "q_AA.fasta")))
  rec <- jsonlite::read_json(file.path(out, "C", "q_CDS_record.json"), simplifyVector = TRUE)
  expect_identical(rec$settings$group_by, "tx")
  expect_identical(rec$inputs$fasta, unname(tools::md5sum(fa)))
})

test_that("F08: annotation follows a changed dN/dS table; batch mode refuses tables without records or changed since", {
  d <- withr::local_tempdir()
  gff <- file.path(d, "q.gff")
  writeLines(gff_one_gene("chr1", 1, 15, "ID=c1;Parent=t1;Dbxref=GO:0008150"), gff)
  tsv <- file.path(d, "d.tsv")
  wtab(data.frame(query_id = "g1", subject_id = "g1", dNdS = 0.2), tsv)
  run <- function() suppressMessages(append_annotations(dnds_file = tsv, query_gff = gff, subject_gff = gff, output_file = file.path(d, "a.tsv")))
  run(); wtab(data.frame(query_id = "g1", subject_id = "g1", dNdS = 2), tsv); run()
  expect_identical(utils::read.delim(file.path(d, "a.tsv"))$dNdS, 2L)
  # Batch: the dN/dS table must be one calculate_dnds wrote for these GFFs.
  dir.create(file.path(d, "o", "C"), recursive = TRUE)
  for (f in c("q.fa", "s.fa")) writeLines(c(">chr1", "ATGAAACCCGGGTAA"), file.path(d, f))
  comp <- data.frame(comparison_name = "C", query_fasta = file.path(d, "q.fa"), query_gff = gff, subject_fasta = file.path(d, "s.fa"), subject_gff = gff)
  raw <- file.path(d, "o", "C", "C_dnds.tsv")
  wtab(data.frame(query_id = "g1", subject_id = "g1", dNdS = 0.2), raw)
  expect_error(append_annotations(comparison_file = comp, output_dir = file.path(d, "o")), "has no output record")
  as_dndsr_table(raw, gff, gff, comp$query_fasta, comp$subject_fasta)
  suppressMessages(append_annotations(comparison_file = comp, output_dir = file.path(d, "o")))
  wtab(data.frame(query_id = "g1", subject_id = "g1", dNdS = 9), raw)
  expect_error(append_annotations(comparison_file = comp, output_dir = file.path(d, "o")), "has changed since dndsR wrote it")
  other <- file.path(d, "other.gff"); writeLines(gff_one_gene("chr1", 1, 15), other)
  as_dndsr_table(raw, gff, gff, comp$query_fasta, comp$subject_fasta)
  comp$query_gff <- other
  expect_error(append_annotations(comparison_file = comp, output_dir = file.path(d, "o")), "different query gff")
})

test_that("F09: ideogram coordinates follow a changed GFF", {
  skip_if_not_installed("RIdeogram")
  skip_if_no_bioc()
  d <- withr::local_tempdir()
  fa <- file.path(d, "i.fa"); gff <- file.path(d, "i.gff")
  writeLines(c(">chr1", strrep("A", 100)), fa)
  writeLines(gff_one_gene("chr1", 1, 15, "ID=c1;Parent=t1"), gff)
  dir.create(file.path(d, "o", "C"), recursive = TRUE)
  raw <- file.path(d, "o", "C", "C_dnds.tsv")
  wtab(data.frame(query_id = "g1", subject_id = "g1", dNdS = 0.2), raw)
  comp <- data.frame(comparison_name = "C", query_fasta = fa, query_gff = gff, subject_fasta = fa, subject_gff = gff)
  run <- function() {
    as_dndsr_table(raw, gff, gff, fa, fa)
    withr::with_dir(d, suppressMessages(suppressWarnings(dnds_ideogram(comparison_file = comp, output_dir = file.path(d, "o"),
                    sides = "query", window_size = 30, make_png = FALSE, keep_intermediate = TRUE))))
  }
  run()
  writeLines(gff_one_gene("chr1", 61, 75, "ID=c1;Parent=t1"), gff)
  run()
  expect_identical(utils::read.delim(file.path(d, "o", "C", "C_ideogram_input.tsv"))$q_gff_start, 61L)
  expect_false(file.exists(file.path(d, "chromosome.svg")))
})

test_that("F10: an existing dN/dS table without a record, or with other settings, is not reused", {
  d <- withr::local_tempdir()
  writeLines(c(">q1", "ATGAAACCC"), file.path(d, "q.fa")); writeLines(c(">s1", "ATGAAGCCC"), file.path(d, "s.fa"))
  dir.create(file.path(d, "o", "C"), recursive = TRUE)
  out <- file.path(d, "o", "C", "C_dnds.tsv")
  wtab(data.frame(query_id = "q1", subject_id = "s1", dNdS = 0.2, dN = 0.1, dS = 0.5), out)
  expect_error(suppressMessages(calculate_dnds(comparison_name = "C", query_seq = file.path(d, "q.fa"), subject_seq = file.path(d, "s.fa"),
                                               output_dir = file.path(d, "o"), aligner = "blast", comp_cores = 1)),
               "no output record.*overwrite")
  expect_identical(utils::read.delim(out)$dNdS, 0.2)
  # A record made with other settings names the settings that differ.
  rec <- file.path(d, "o", "C", "C_dnds_record.json")
  hand <- readLines(out); unlink(out)   # published with a record below (a file without one is never replaced)
  .publish_scope(dir = dirname(out), record_file = rec, step = "calculate_dnds",
                 inputs = c(query_cds = file.path(d, "q.fa"), subject_cds = file.path(d, "s.fa")),
                 settings = list(dnds_method = "Comeron", aligner = "diamond", eval = "1E-5"),
                 identities = list(key = "old"), expr = writeLines(hand, .out(out)))
  why <- .dnds_reuse_problem(rec, out, "new", c(query_cds = file.path(d, "q.fa"), subject_cds = file.path(d, "s.fa")),
                             list(dnds_method = "Comeron", aligner = "blast", eval = "1E-50"), list())
  expect_match(why, "different settings \\(aligner, eval\\)")
  writeLines(c(">q1", "ATGAAACCT"), file.path(d, "q.fa"))
  why <- .dnds_reuse_problem(rec, out, "new", c(query_cds = file.path(d, "q.fa"), subject_cds = file.path(d, "s.fa")), list(), list())
  expect_match(why, "query cds sequences have changed")
})

test_that("F11: an empty rerun writes header-only tables and records why; no earlier result remains", {
  d <- withr::local_tempdir()
  f <- file.path(d, "C_dnds_annot.tsv")
  t <- data.frame(query_id = paste0("g", 1:8), subject_id = paste0("s", 1:8), dNdS = c(2, 2, rep(.2, 6)), q_kegg = c("K00001", "K00001", rep("K00002", 6)))
  wtab(t, f)
  run <- function() suppressWarnings(suppressMessages(term_enrichment(dnds_annot_file = f, terms = "kegg", sides = "query", min_pos = 1,
                                                                       min_total = 1, threads = 1, make_plots = FALSE)))
  a <- run()
  expect_gt(nrow(utils::read.delim(a[1])), 0L)
  t$dNdS <- 0.2; wtab(t, f)
  b <- run()
  expect_identical(b, a)
  expect_identical(nrow(utils::read.delim(b[1])), 0L)
  rec <- jsonlite::read_json(file.path(d, "C_query_term_enrichment_record.json"))
  expect_match(rec$counts[[basename(b[1])]]$status, "no positive genes")
  # Summary: all dN/dS missing.
  s <- suppressWarnings(suppressMessages(dnds_summary(dnds_annot_file = f, make_plots = FALSE)))
  expect_gt(nrow(utils::read.delim(s)), 0L)
  t$dNdS <- NA_real_; wtab(t, f)
  s2 <- suppressWarnings(suppressMessages(dnds_summary(dnds_annot_file = f, make_plots = FALSE)))
  expect_identical(nrow(utils::read.delim(s2)), 0L)
  expect_identical(jsonlite::read_json(file.path(d, "C_dnds_summary_record.json"))$counts$n_kept, 0L)
})

test_that("F12: batch contrasts join tables only when the focal genomes and annotations match", {
  d <- withr::local_tempdir()
  for (n in c("A", "B", "C")) dir.create(file.path(d, n))
  g <- function(n) { p <- file.path(d, paste0(n, ".gff")); writeLines(gff_one_gene("chr1", 1, 15 + nchar(n)), p); p }
  fa <- function(n) { p <- file.path(d, paste0(n, ".fa")); writeLines(c(">chr1", strrep("A", 20 + nchar(n))), p); p }
  sfa <- file.path(d, "x.fa"); writeLines(c(">chr1", "ACGT"), sfa)
  x <- data.frame(query_id = c("g1", "g2", "g3"), subject_id = c("s1", "s2", "s3"), dNdS = c(.2, .4, .6))
  tab <- function(n, qfa, qg, sg, shift) {
    p <- file.path(d, n, paste0(n, "_dnds_annot.tsv")); y <- x; y$dNdS <- y$dNdS + shift; wtab(y, p)
    as_dndsr_table(p, qg, sg, query_fasta = qfa, subject_fasta = sfa)
  }
  tab("A", fa("sp1"), g("sp1"), g("sp2"), 0)
  tab("B", fa("sp333"), g("sp333"), g("sp4"), 1)
  tab("C", fa("sp1"), g("sp1"), g("sp55"), 2)
  comp <- data.frame(comparison_name = c("A", "B", "C"), query_fasta = c(fa("sp1"), fa("sp333"), fa("sp1")),
                     query_gff = c(g("sp1"), g("sp333"), g("sp1")), subject_fasta = sfa, subject_gff = c(g("sp2"), g("sp4"), g("sp55")))
  expect_message(p <- suppressWarnings(dnds_contrast(comparison_file = comp, output_dir = d, make_plots = FALSE)), "Skipped 2 automatic")
  expect_identical(basename(p), "A_vs_C_global_q_vs_q_dnds_contrast.tsv")
  expect_equal(utils::read.delim(p)$mean_delta, -2, tolerance = 1e-12)
  cf <- file.path(d, "contrasts.tsv")
  writeLines(c("contrast_name\tcompA\tcompA_side\tcompB\tcompB_side", "AB\tA\tquery\tB\tquery"), cf)
  expect_error(dnds_contrast(comparison_file = comp, contrast_file = cf, output_dir = d, make_plots = FALSE), "not need be|need not be the same gene")
  q <- suppressWarnings(suppressMessages(dnds_contrast(comparison_file = comp, contrast_file = cf, output_dir = d, make_plots = FALSE,
                                                       assume_shared_ids = TRUE)))
  rec <- jsonlite::read_json(file.path(d, "contrast", "AB_global_q_vs_q_dnds_contrast_record.json"))
  expect_match(rec$identities$gene_id_correspondence, "assumed")
})

test_that("F06: the choice among equal-length isoforms is byte order, whatever the locale", {
  got <- character(0)
  old <- Sys.getlocale("LC_COLLATE"); withr::defer(Sys.setlocale("LC_COLLATE", old))
  for (loc in c("C", "C.UTF-8", "en_US.UTF-8", "en_US.utf8")) {
    if (!nzchar(suppressWarnings(Sys.setlocale("LC_COLLATE", loc)))) next
    got[loc] <- .select_longest_isoform(c("t_a", "t_B", "t_é"), rep("g1", 3), c(6, 6, 6))$tx
  }
  expect_true(all(got == "t_B")) # "B" (0x42) sorts before "a" (0x61) and before e-acute in bytes
})

test_that("D7: unique_pairs keeps two comparisons of the same genomes with different annotations", {
  d <- withr::local_tempdir()
  f <- file.path(d, "c.txt")
  writeLines(c("AB a.fa a.gff b.fa b.gff", "BA b.fa b.gff a.fa a.gff", "AB2 a.fa a_v2.gff b.fa b.gff"), f)
  expect_identical(suppressMessages(.unique_pairs_skip(f, TRUE)), "BA")
})

publish_test_unit <- function(dir, lines, fail = FALSE) {
  .publish_scope(dir = dir, record_file = file.path(dir, "unit_record.json"), step = "dnds_summary",
                 expr = { writeLines(lines, .out(file.path(dir, "result.tsv"))); if (fail) stop("injected failure"); "done" })
}

test_that("publication: a failing unit leaves the previous outputs, and no staging folder or lock", {
  d <- withr::local_tempdir()
  publish_test_unit(d, "first")
  expect_error(publish_test_unit(d, "second", fail = TRUE), "injected failure")
  expect_identical(readLines(file.path(d, "result.tsv")), "first")
  expect_length(list.files(d, all.files = TRUE, no.. = TRUE, pattern = "staging|lock"), 0L)
  # A failure while swapping files in restores the previous outputs.
  calls <- 0L
  real <- base::file.rename
  testthat::local_mocked_bindings(file.rename = function(from, to) {
    calls <<- calls + 1L
    if (calls == 3L) FALSE else real(from, to)
  }, .package = "base")
  expect_error(publish_test_unit(d, "third"), "previous outputs were restored")
  expect_identical(readLines(file.path(d, "result.tsv")), "first")
  expect_true(file.exists(file.path(d, "unit_record.json")))
})

test_that("publication: files dndsR did not write are never replaced or removed", {
  d <- withr::local_tempdir()
  writeLines("mine", file.path(d, "notes.txt"))
  publish_test_unit(d, "first")
  writeLines("user's", file.path(d, "extra.tsv"))
  expect_error(.publish_scope(dir = d, record_file = file.path(d, "unit_record.json"), step = "dnds_summary",
                              expr = writeLines("x", .out(file.path(d, "extra.tsv")))), "does not list unchanged")
  expect_identical(readLines(file.path(d, "extra.tsv")), "user's")
  expect_identical(readLines(file.path(d, "result.tsv")), "first")
  # A narrower rerun retires only the unit's own earlier outputs.
  .publish_scope(dir = d, record_file = file.path(d, "unit_record.json"), step = "dnds_summary", expr = NULL)
  expect_false(file.exists(file.path(d, "result.tsv")))
  expect_identical(readLines(file.path(d, "notes.txt")), "mine")
  expect_identical(readLines(file.path(d, "extra.tsv")), "user's")
})

test_that("publication: a malformed record stops the run before anything changes", {
  d <- withr::local_tempdir()
  publish_test_unit(d, "first")
  writeLines('{"step": ["a", "b"], "files": 7}', file.path(d, "unit_record.json"))
  expect_error(publish_test_unit(d, "second"), "malformed")
  expect_identical(readLines(file.path(d, "result.tsv")), "first")
  writeLines('{"step": "x", "files": [{"path": "../outside.tsv", "md5": "0"}]}', file.path(d, "unit_record.json"))
  expect_error(publish_test_unit(d, "second"), "malformed")
})

test_that("publication: a run killed part-way leaves the previous outputs and a lock that stops the next run", {
  skip_on_os("windows")
  d <- withr::local_tempdir()
  publish_test_unit(d, "first")
  script <- file.path(d, "kill.R")
  pid_file <- file.path(d, "pid")
  writeLines(c(sprintf("suppressMessages(library(dndsR, lib.loc = %s))", paste(deparse(.libPaths()), collapse = "")),
               sprintf("writeLines(as.character(Sys.getpid()), %s)", deparse(pid_file)),
               sprintf("dndsR:::.publish_scope(dir = %s, record_file = file.path(%s, 'unit_record.json'), step = 'dnds_summary',",
                       deparse(d), deparse(d)),
               sprintf("  expr = { writeLines('second', dndsR:::.out(file.path(%s, 'result.tsv'))); Sys.sleep(60) })", deparse(d))),
             script)
  system2(file.path(R.home("bin"), "Rscript"), script, wait = FALSE, stdout = FALSE, stderr = FALSE)
  for (i in 1:150) {
    if (file.exists(pid_file) && length(list.files(d, pattern = "lock$", all.files = TRUE)) &&
        length(list.files(d, pattern = "staging", all.files = TRUE))) break
    Sys.sleep(0.2)
  }
  Sys.sleep(1)
  tools::pskill(as.integer(readLines(pid_file)), tools::SIGKILL)
  Sys.sleep(0.5)
  expect_identical(readLines(file.path(d, "result.tsv")), "first")
  expect_error(publish_test_unit(d, "third"), "Another dndsR process")
})

test_that("D6: a codeml start that did not converge is a failed fit; a boundary warning is not", {
  skip_on_os("windows")
  d <- withr::local_tempdir()
  mlc <- readLines(test_path("fixtures", "codeml", "model0.mlc"))
  fake <- function(name, extra_mlc = character(0), rub = character(0)) {
    m <- file.path(d, paste0(name, ".mlc")); writeLines(c(mlc, extra_mlc), m)
    bin <- file.path(d, paste0(name, "-codeml"))
    writeLines(c("#!/bin/sh", paste("cp", shQuote(m), "codeml.mlc"),
                 if (length(rub)) paste("printf '%s\\n'", shQuote(rub), "> rub"), "exit 0"), bin)
    Sys.chmod(bin, "0755"); bin
  }
  tips <- paste0("sp", LETTERS[1:8])
  fit <- function(bin) .paml_fit(paml_ctx(bin), paml_dir(file.path(d, sub("-codeml$", "", basename(bin)))), NULL, "M0", tips)
  dir.create(file.path(d, "nc"))
  r <- fit(fake("nc", "\ncheck convergence.."))
  expect_false(r$ok)
  expect_identical(r$reason, "codeml_not_converged")
  expect_true(file.exists(file.path(d, "nc", "paml", "M0", "start1", "codeml.mlc"))) # kept for diagnosis
  expect_false(file.exists(file.path(d, "nc", "paml", "M0", "start1", "codeml.ok")))   # never reused
  dir.create(file.path(d, "rb"))
  expect_identical(fit(fake("rb", rub = "check convergence!"))$reason, "codeml_not_converged")
  dir.create(file.path(d, "bd"))
  expect_true(fit(fake("bd", "warning: ming2, 1 paras at boundary."))$ok)
})
