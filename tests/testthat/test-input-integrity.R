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
  # The refusal comes before any alignment; aligner = "blast" skips the DIAMOND check, as in
  # test-comparison-file.R, so this runs where DIAMOND is not installed (CI runners).
  expect_error(suppressMessages(calculate_dnds(comparison_file = cf, output_dir = file.path(dir, "out"), comp_cores = 1,
                                               overwrite = TRUE, aligner = "blast")),
               "same output file")
  expect_false(file.exists(file.path(dir, "out", "x", "x_dnds.tsv")))
})

# Features given as ID, Parent, type triples.
lookup <- function(...) { x <- matrix(c(...), ncol = 3, byrow = TRUE); dndsR:::.gff_lookup(x[, 1], x[, 2], x[, 3]) }

test_that("GFF features are merged only along one line of descent", {
  # RefSeq gene and its transcript, and a CDS below: merged as before, nothing to resolve.
  expect_length(lookup("gene-X", NA, "gene", "rna-X", "gene-X", "mRNA", "cds-X", "rna-X", "CDS")$separate, 0)
  # Two genes fit the name A: neither is chosen.
  two <- lookup("gene-A", NA, "gene", "A", NA, "gene")
  expect_setequal(two$separate, c("gene-A", "A"))
  expect_true(is.na(two$resolve[["A"]]))
  # Two genes in one operon share an ancestor but are not one line of descent.
  operon <- lookup("op", NA, "operon", "gene-A", "op", "gene", "A", "op", "gene")
  expect_true(is.na(operon$resolve[["A"]]))
  # Potato RefSeq: one gene's exon and another gene's transcript. The name means the transcript.
  potato <- lookup("gene-L", NA, "gene", "rna-T", "gene-L", "mRNA", "exon-T-2", "rna-T", "exon", "gene-L-2", NA, "gene", "rna-T-2", "gene-L-2", "mRNA")
  expect_setequal(potato$separate, c("exon-T-2", "rna-T-2"))
  expect_identical(potato$resolve[["T-2"]], "\001rna-T-2")
  # RefSeq tRNA: an exon and another gene with that name. The name means the gene.
  trna <- lookup("gene-Y", NA, "gene", "exon-Y-2", "gene-Y", "exon", "gene-Y-2", NA, "gene", "rna-Y-2", "gene-Y-2", "tRNA")
  expect_identical(trna$resolve[["Y-2"]], "\001gene-Y-2")
  # A separated feature cannot share a node with another whose normalized ID equals its full ID.
  nested <- lookup("gene-A", NA, "gene", "exon-A", "gene-B", "exon", "gene-B", NA, "gene", "gene-gene-A", NA, "gene")
  expect_identical(anyDuplicated(dndsR:::.gff_node(c("gene-A", "exon-A", "gene-B", "gene-gene-A"), nested$separate)), 0L)
})

test_that("annotation gives each gene its own coordinates and terms despite colliding IDs", {
  dir <- withr::local_tempdir()
  line <- function(chr, type, from, to, attr) paste(chr, ".", type, from, to, ".", "+", ".", attr, sep = "\t")
  gff <- file.path(dir, "g.gff3")
  writeLines(c("##gff-version 3",
    # gene L on c1; its second exon's ID collides with the transcript of gene L-2 on c2.
    line("c1", "gene", 100, 900, "ID=gene-L"), line("c1", "mRNA", 100, 900, "ID=rna-T;Parent=gene-L"),
    line("c1", "exon", 100, 200, "ID=exon-T-1;Parent=rna-T"), line("c1", "exon", 800, 900, "ID=exon-T-2;Parent=rna-T"),
    line("c2", "gene", 5000, 6000, "ID=gene-L-2"), line("c2", "mRNA", 5000, 6000, "ID=rna-T-2;Parent=gene-L-2;Note=GO:0005524"),
    # two different genes both fit the name A
    line("c1", "gene", 1000, 1100, "ID=gene-A;Note=GO:0003677"), line("c1", "gene", 2000, 2100, "ID=A")), gff)
  f <- file.path(dir, "x_dnds.tsv")
  writeLines(c("query_id\tsubject_id\tdN\tdS\tdNdS", "L\tL\t0.1\t0.2\t0.5", "L-2\tL-2\t0.1\t0.2\t0.5", "A\tA\t0.1\t0.2\t0.5"), f)
  run <- function(input, out) suppressMessages(append_annotations(dnds_file = input, query_gff = gff, subject_gff = gff, output_file = out))
  expect_warning(expect_warning(run(f, file.path(dir, "out.tsv")), "1 gene\\(s\\) get no annotation"), "1 gene")
  out <- utils::read.delim(file.path(dir, "out.tsv"), quote = "")
  expect_identical(out$q_gff_seqname, c("c1", "c2", NA))
  expect_identical(out$q_gff_start, c(100L, 5000L, NA))
  expect_identical(out$q_gff_end, c(900L, 6000L, NA))
  expect_identical(grepl("GO:0005524", out$q_attributes), c(FALSE, TRUE, FALSE))
  # Annotating a table that already carries wrong values replaces them, including by nothing.
  out$q_attributes[3] <- "stale"
  out$q_ipr <- "IPR000001"                     # a term column for which this GFF has nothing
  again <- file.path(dir, "again_dnds.tsv")
  utils::write.table(out, again, sep = "\t", quote = FALSE, row.names = FALSE)
  suppressWarnings(run(again, file.path(dir, "again.tsv")))
  second <- utils::read.delim(file.path(dir, "again.tsv"), quote = "")
  expect_true(is.na(second$q_attributes[3]))
  expect_true(all(is.na(second$q_ipr)))
})

test_that("plain numeric gene IDs still compare as numbers", {
  f <- tempfile(fileext = ".tsv")
  writeLines(c("query_id\tsubject_id", "7\t007", "200\t10"), f)
  t <- dndsR:::.read_id_table(f, quote = "", comment.char = "")
  expect_identical(t$query_id, c(7L, 200L))
  expect_identical(t$subject_id, c("007", "10"))
  expect_identical(dndsR:::.convert_lossless(c("NaN", "1")), c("NaN", "1"))
})

test_that("ideogram positions do not depend on the order of GFF lines", {
  skip_if_not_installed("RIdeogram")
  dir <- withr::local_tempdir()
  fa <- file.path(dir, "genome.fasta")
  writeLines(c(">c1", strrep("A", 1000)), fa)
  writeLines("c1\t1000000\t4\t1000\t1001", paste0(fa, ".fai"))
  line <- function(type, from, attr) paste("c1", ".", type, from, from + 5, ".", "+", ".", attr, sep = "\t")
  features <- c(line("gene", 10, "ID=gene-X"), line("mRNA", 400020, "ID=rna-X;Parent=gene-X"), line("CDS", 600030, "ID=cds-X;Parent=rna-X"))
  for (order in list(1:3, c(3, 2, 1), c(2, 3, 1))) {
    out <- file.path(dir, paste(order, collapse = ""))
    dir.create(file.path(out, "x"), recursive = TRUE)
    writeLines(c("query_id\tsubject_id\tdN\tdS\tdNdS", "X\tX\t0.1\t0.2\t0.5"), file.path(out, "x", "x_dnds.tsv"))
    gff <- file.path(out, "g.gff3")
    writeLines(c("##gff-version 3", features[order]), gff)
    as_dndsr_table(file.path(out, "x", "x_dnds.tsv"), gff, gff, fa, fa)
    withr::local_dir(out)                      # the plotting package writes into the working directory
    suppressMessages(suppressWarnings(dnds_ideogram(comparison_file = data.frame(comparison_name = "x", query_fasta = fa, query_gff = gff, subject_fasta = fa, subject_gff = gff),
                                                    output_dir = out, sides = "query", make_png = FALSE, keep_intermediate = TRUE, overwrite = TRUE, restrict_gff_to_gene = FALSE)))
    got <- utils::read.delim(file.path(out, "x", "x_ideogram_input.tsv"), quote = "")
    expect_identical(got$q_gff_start, 10L)
  }
})

test_that("command-line names and patterns stay as typed", {
  x <- dndsR:::cli_parse_args(c("--out-prefix", "007", "--chr-strip-leading", "001", "--comparison-name", "7e1"))
  expect_identical(unlist(x, use.names = FALSE), c("007", "001", "7e1"))
})
