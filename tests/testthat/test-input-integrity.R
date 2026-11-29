# Inputs that v0.2.0 to v0.4.0 silently mixed up: genomes sharing a file name, number-like sequence and
# comparison names, and GFF IDs that differ only by a type prefix. Expected values are written by hand.

example_file <- function(x) system.file("extdata", "example", x, package = "dndsR")

two_genomes_one_name <- function(dir) {
  for (s in list(c("a", "spA"), c("b", "spB"))) {
    dir.create(file.path(dir, s[1]))
    file.copy(example_file(paste0(s[2], ".fasta")), file.path(dir, s[1], "genome.fasta"))
    file.copy(example_file(paste0(s[2], ".gff3")), file.path(dir, s[1], "genes.gff3"))
  }
  list(q = file.path(dir, "a", "genome.fasta"), qg = file.path(dir, "a", "genes.gff3"),
       s = file.path(dir, "b", "genome.fasta"), sg = file.path(dir, "b", "genes.gff3"))
}

test_that("extract_cds refuses two genomes that would write one file, in single and batch mode", {
  skip_if_not_installed("txdbmaker")
  skip_if_not_installed("Biostrings")
  dir <- withr::local_tempdir()
  g <- two_genomes_one_name(dir)
  for (overwrite in c(FALSE, TRUE)) {
    expect_error(suppressMessages(extract_cds(comparison_name = "x", query_fasta = g$q, query_gff = g$qg, subject_fasta = g$s,
                                              subject_gff = g$sg, output_dir = file.path(dir, "single"), overwrite = overwrite)),
                 "same output file")
  }
  cf <- file.path(dir, "cmp.tsv")
  writeLines(c("comparison_name query_fasta query_gff subject_fasta subject_gff", paste("x", g$q, g$qg, g$s, g$sg)), cf)
  expect_error(suppressMessages(extract_cds(comparison_file = cf, output_dir = file.path(dir, "batch"))), "same output file")
  expect_length(list.files(file.path(dir, c("single", "batch")), pattern = "_CDS\\.fasta$", recursive = TRUE), 0)
  # One genome used as both sides is a deliberate self-comparison, not a conflict.
  r <- suppressMessages(suppressWarnings(extract_cds(comparison_name = "self", query_fasta = g$q, query_gff = g$qg,
                                                     subject_fasta = g$q, subject_gff = g$qg, output_dir = file.path(dir, "self"))))
  expect_true(file.exists(r$query$cds_path))
})

test_that("a region on contig 001 labels the genes on contig 001", {
  dir <- withr::local_tempdir()
  seqs <- c("001", "001", "001", "chrX", "chrX", "chrX")     # mixed names kept the column as text
  tab <- data.frame(query_id = paste0("q", 1:6), subject_id = paste0("s", 1:6), dN = 0.1, dS = 0.2, dNdS = 0.5,
                    q_gff_seqname = seqs, q_gff_start = 100, q_gff_end = 200,
                    s_gff_seqname = seqs, s_gff_start = 100, s_gff_end = 200)
  f <- file.path(dir, "x_dnds_annot.tsv")
  utils::write.table(tab, f, sep = "\t", quote = FALSE, row.names = FALSE)
  bed <- file.path(dir, "r.bed")
  writeLines("001\t0\t1000\tR", bed)                          # read alone, 001 used to become 1
  regions <- dndsR:::.read_regions_bed(bed)
  expect_identical(regions$seqname, "001")
  suppressMessages(suppressWarnings(dnds_summary(dnds_annot_file = f, output_dir = dir, regions_bed = bed,
                                                 sides = "query", make_plots = FALSE)))
  out <- utils::read.delim(list.files(dir, "_summary\\.tsv$", full.names = TRUE, recursive = TRUE)[1])
  regional <- out[out$scope == "regional", ]
  expect_identical(regional$n[match(c("region", "background"), regional$region_status)], c(3L, 3L))
})

test_that("names are converted only where nothing changes, so other inputs behave as before", {
  f <- tempfile(fileext = ".txt")
  writeLines(c("comparison_name query_fasta query_gff subject_fasta subject_gff", "007 001 b c d", "7 e f g h"), f)
  t <- dndsR:::.read_comparisons(f)
  expect_identical(as.character(t$comparison_name), c("007", "7"))
  expect_identical(as.character(t$query_fasta[1]), "001")
  d <- tempfile(fileext = ".tsv")
  writeLines(c("query_id\tsubject_id\tq_gff_seqname\ts_gff_seqname\tq_gff_start", "a\tb\t001\t10\t5", "c\td\t1e5\tNA\t9", "e\tf\tT\t2\t1"), d)
  x <- dndsR:::.read_id_table(d, quote = "", comment.char = "")
  expect_identical(x$q_gff_seqname, c("001", "1e5", "T"))
  expect_identical(x$s_gff_seqname, c(10L, NA, 2L))                 # plain numbers stay numbers
  expect_identical(nrow(x[which(x$s_gff_seqname < 3), ]), 1L)       # and compare as numbers in filters
  expect_identical(dndsR:::.convert_lossless(c("2", "10", "NA")), c(2L, 10L, NA))
  expect_identical(dndsR:::.convert_lossless(c("chr1", NA)), c("chr1", NA))
})

test_that("a cached extraction shared by two genomes is not used", {
  skip_if_not_installed("orthologr")
  dir <- withr::local_tempdir()
  g <- two_genomes_one_name(dir)
  cf <- file.path(dir, "cmp.tsv")
  writeLines(paste("x", g$q, g$qg, g$s, g$sg), cf)
  dir.create(file.path(dir, "out", "x"), recursive = TRUE)
  writeLines(c(">g1", "ATGAAATAA"), file.path(dir, "out", "x", "genome_CDS.fasta"))   # as 0.4.0 left behind
  expect_error(suppressMessages(calculate_dnds(comparison_file = cf, output_dir = file.path(dir, "out"), comp_cores = 1, overwrite = TRUE)),
               "same output file")
  expect_false(file.exists(file.path(dir, "out", "x", "x_dnds.tsv")))
})

test_that("GFF ID collisions matter only across genes, and only for genes being annotated", {
  # Features given as ID, Parent pairs; returns the affected names.
  hit <- function(...) { x <- matrix(c(...), ncol = 2, byrow = TRUE); sort(dndsR:::.gff_id_collisions(x[, 1], x[, 2])) }
  expect_identical(hit("gene-A", NA, "A", NA), "A")
  # One gene's transcript taking another gene's name: both genes are affected.
  expect_setequal(hit("gene-A", NA, "gene-B", NA, "A", "gene-B"), c("A", "B"))
  # Within one gene: RefSeq's gene and transcript, and an exon sharing its sister transcript's key.
  expect_length(hit("gene-X", NA, "rna-X", "gene-X", "cds-X", "rna-X"), 0)
  expect_length(hit("gene-X", NA, "rna-X", "gene-X", "exon-X-2", "rna-X", "rna-X-2", "gene-X"), 0)
  # Public RefSeq tRNA genes: exon 2 of one gene and the gene named the same. Only those two names are affected.
  trna <- hit("gene-TRNY", NA, "rna-TRNY", "gene-TRNY", "exon-TRNY-2", "rna-TRNY", "gene-TRNY-2", NA, "rna-TRNY-2", "gene-TRNY-2")
  expect_setequal(trna, c("TRNY", "TRNY-2"))
  expect_silent(expect_length(dndsR:::.unreliable_gff_ids(trna, c("GENE1", "GENE2"), "g"), 0))
  expect_warning(expect_identical(dndsR:::.unreliable_gff_ids(trna, c("GENE1", "TRNY-2"), "the query GFF"), "TRNY-2"), "1 gene.*query GFF.*TRNY-2")
  dir <- withr::local_tempdir()
  gff <- file.path(dir, "g.gff3")
  # gene-A and A are unrelated; gene B is fine and must be annotated as usual.
  line <- function(type, from, to, attr) paste("c1", ".", type, from, to, ".", "+", ".", attr, sep = "\t")
  writeLines(c("##gff-version 3", line("gene", 30, 269, "ID=gene-A;Note=GO:0003677"), line("CDS", 30, 269, "Parent=gene-A"),
               line("gene", 700, 999, "ID=A"), line("CDS", 700, 999, "Parent=A"),
               line("gene", 1200, 1500, "ID=gene-B"), line("CDS", 1200, 1500, "Parent=gene-B")), gff)
  f <- file.path(dir, "x_dnds.tsv")
  writeLines(c("query_id\tsubject_id\tdN\tdS\tdNdS", "A\tA\t0.1\t0.2\t0.5", "B\tB\t0.1\t0.2\t0.5"), f)
  expect_warning(suppressMessages(append_annotations(dnds_file = f, query_gff = gff, subject_gff = gff,
                                                     output_file = file.path(dir, "out.tsv"))), "1 gene\\(s\\) get no annotation")
  out <- utils::read.delim(file.path(dir, "out.tsv"), quote = "")
  expect_identical(out$dNdS, c(0.5, 0.5))
  expect_true(all(is.na(out[1, grep("^q_|^s_", names(out))])))
  expect_identical(c(out$q_gff_start[2], out$q_gff_end[2]), c(1200L, 1500L))
})

test_that("command-line names and patterns stay as typed", {
  x <- dndsR:::cli_parse_args(c("--out-prefix", "007", "--chr-strip-leading", "001", "--comparison-name", "7e1"))
  expect_identical(unlist(x, use.names = FALSE), c("007", "001", "7e1"))
})
