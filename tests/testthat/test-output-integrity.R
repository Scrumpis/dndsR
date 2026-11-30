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
  # A later failing engine is not consulted: the successful start is reused.
  again <- .paml_fit(paml_ctx(fake_codeml(d, 1)), p, NULL, "M0", tips)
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
