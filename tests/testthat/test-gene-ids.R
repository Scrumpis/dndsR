# Gene and transcript names written by extract_cds are the GFF3 IDs (without a type
# prefix such as gene- or gene:), whatever the Name, gene_id, or transcript_id
# attributes hold, so append_annotations, which looks genes up by ID, finds every one.
# Before, Bioconductor named genes by Name when every Name was unique, so annotations
# were empty for such files. Expected names are written by hand from the GFF3 below.
skip_if_not_installed("txdbmaker")
skip_if_not_installed("Biostrings")

# A 1,200-base sequence holding two genes: g1 on + with two CDS exons (30-89, 120-269),
# g2 on - with one CDS (700-999). Codons are drawn without stops; each CDS starts with ATG
# and ends with TAA (written on the coding strand).
make_genome <- function(dir) {
  set.seed(7)
  sense <- setdiff(apply(expand.grid(c("A", "C", "G", "T"), c("A", "C", "G", "T"), c("A", "C", "G", "T")), 1,
                         paste0, collapse = ""), c("TAA", "TAG", "TGA"))
  orf <- function(n_codons) paste0("ATG", paste(sample(sense, n_codons - 2, TRUE), collapse = ""), "TAA")
  revcomp <- function(x) as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))
  s <- strsplit(paste(sample(c("A", "C", "G", "T"), 1200, TRUE), collapse = ""), "")[[1]]
  g1 <- orf(70)                                # 210 nt: 60 in exon 1, 150 in exon 2
  s[30:89] <- strsplit(substr(g1, 1, 60), "")[[1]]
  s[120:269] <- strsplit(substr(g1, 61, 210), "")[[1]]
  g2 <- orf(100)                               # 300 nt on the minus strand
  s[700:999] <- strsplit(revcomp(g2), "")[[1]]
  fa <- file.path(dir, "genome.fasta")
  writeLines(c(">chr1", paste(s, collapse = "")), fa)
  list(fasta = fa, g1 = g1, g2 = g2)
}

# One GFF3 per attribute style. {G1} etc. are replaced by the gene names of the style.
styles <- list(
  # RefSeq-like, every Name unique and different from the ID: named by Name before.
  refseq_unique_names = list(
    lines = c(
      "chr1\tRefSeq\tgene\t30\t269\t.\t+\t.\tID=gene-LOC1;Name=ABC1;gene_biotype=protein_coding;Note=GO:0003677",
      "chr1\tRefSeq\tmRNA\t30\t269\t.\t+\t.\tID=rna-XM_1.1;Parent=gene-LOC1;Name=XM_1.1;transcript_id=XM_1.1",
      "chr1\tRefSeq\tCDS\t30\t89\t.\t+\t0\tID=cds-XP_1.1;Parent=rna-XM_1.1",
      "chr1\tRefSeq\tCDS\t120\t269\t.\t+\t0\tID=cds-XP_1.1;Parent=rna-XM_1.1",
      "chr1\tRefSeq\tgene\t700\t999\t.\t-\t.\tID=gene-LOC2;Name=XYZ2;gene_biotype=protein_coding;Note=GO:0005524",
      "chr1\tRefSeq\tmRNA\t700\t999\t.\t-\t.\tID=rna-XM_2.1;Parent=gene-LOC2;Name=XM_2.1;transcript_id=XM_2.1",
      "chr1\tRefSeq\tCDS\t700\t999\t.\t-\t0\tID=cds-XP_2.1;Parent=rna-XM_2.1"),
    genes = c("LOC1", "LOC2"), tx = c("XM_1.1", "XM_2.1")),
  # RefSeq-like with one Name shared by both genes: named by ID before and after.
  refseq_shared_name = list(
    lines = c(
      "chr1\tRefSeq\tgene\t30\t269\t.\t+\t.\tID=gene-LOC1;Name=ABC1;Note=GO:0003677",
      "chr1\tRefSeq\tmRNA\t30\t269\t.\t+\t.\tID=rna-XM_1.1;Parent=gene-LOC1;Name=XM_1.1",
      "chr1\tRefSeq\tCDS\t30\t89\t.\t+\t0\tID=cds-XP_1.1;Parent=rna-XM_1.1",
      "chr1\tRefSeq\tCDS\t120\t269\t.\t+\t0\tID=cds-XP_1.1;Parent=rna-XM_1.1",
      "chr1\tRefSeq\tgene\t700\t999\t.\t-\t.\tID=gene-LOC2;Name=ABC1;Note=GO:0005524",
      "chr1\tRefSeq\tmRNA\t700\t999\t.\t-\t.\tID=rna-XM_2.1;Parent=gene-LOC2;Name=XM_2.1",
      "chr1\tRefSeq\tCDS\t700\t999\t.\t-\t0\tID=cds-XP_2.1;Parent=rna-XM_2.1"),
    genes = c("LOC1", "LOC2"), tx = c("XM_1.1", "XM_2.1")),
  # Ensembl-like: type: prefixes, with gene_id and transcript_id attributes.
  ensembl = list(
    lines = c(
      "chr1\tsrc\tgene\t30\t269\t.\t+\t.\tID=gene:AT1G01010;Name=NAC001;gene_id=AT1G01010;Note=GO:0003677",
      "chr1\tsrc\tmRNA\t30\t269\t.\t+\t.\tID=transcript:AT1G01010.1;Parent=gene:AT1G01010;transcript_id=AT1G01010.1",
      "chr1\tsrc\tCDS\t30\t89\t.\t+\t0\tID=CDS:AT1G01010.1;Parent=transcript:AT1G01010.1;protein_id=AT1G01010.1",
      "chr1\tsrc\tCDS\t120\t269\t.\t+\t0\tID=CDS:AT1G01010.1;Parent=transcript:AT1G01010.1;protein_id=AT1G01010.1",
      "chr1\tsrc\tgene\t700\t999\t.\t-\t.\tID=gene:AT1G01020;Name=ARV1;gene_id=AT1G01020;Note=GO:0005524",
      "chr1\tsrc\tmRNA\t700\t999\t.\t-\t.\tID=transcript:AT1G01020.1;Parent=gene:AT1G01020;transcript_id=AT1G01020.1",
      "chr1\tsrc\tCDS\t700\t999\t.\t-\t0\tID=CDS:AT1G01020.1;Parent=transcript:AT1G01020.1;protein_id=AT1G01020.1"),
    genes = c("AT1G01010", "AT1G01020"), tx = c("AT1G01010.1", "AT1G01020.1")),
  # Gene-predictor style (BRAKER, Helixer): IDs only.
  ids_only = list(
    lines = c(
      "chr1\tpred\tgene\t30\t269\t.\t+\t.\tID=g1;Note=GO:0003677",
      "chr1\tpred\tmRNA\t30\t269\t.\t+\t.\tID=g1.t1;Parent=g1",
      "chr1\tpred\tCDS\t30\t89\t.\t+\t0\tID=g1.t1.cds;Parent=g1.t1",
      "chr1\tpred\tCDS\t120\t269\t.\t+\t0\tID=g1.t1.cds;Parent=g1.t1",
      "chr1\tpred\tgene\t700\t999\t.\t-\t.\tID=g2;Note=GO:0005524",
      "chr1\tpred\tmRNA\t700\t999\t.\t-\t.\tID=g2.t1;Parent=g2",
      "chr1\tpred\tCDS\t700\t999\t.\t-\t0\tID=g2.t1.cds;Parent=g2.t1"),
    genes = c("g1", "g2"), tx = c("g1.t1", "g2.t1"))
)

run_style <- function(style, group_by) {
  dir <- withr::local_tempdir(.local_envir = parent.frame())
  g <- make_genome(dir)
  gff <- file.path(dir, "genome.gff3")
  writeLines(c("##gff-version 3", style$lines), gff)
  suppressMessages(suppressWarnings(
    extract_cds(comparison_name = "c", query_fasta = g$fasta, subject_fasta = g$fasta,
                query_gff = gff, subject_gff = gff, output_dir = dir, group_by = group_by)))
  cds <- Biostrings::readDNAStringSet(file.path(dir, "c", "genome_CDS.fasta"))
  list(dir = dir, gff = gff, genome = g, cds = cds)
}

for (nm in names(styles)) {
  test_that(paste0("genes and transcripts are named by their GFF3 ID: ", nm), {
    st <- styles[[nm]]
    r <- run_style(st, "gene")
    expect_setequal(names(r$cds), st$genes)
    # The sequences are the designed CDS, so naming did not change what was extracted.
    expect_identical(as.character(r$cds[[st$genes[1]]]), r$genome$g1)
    expect_identical(as.character(r$cds[[st$genes[2]]]), r$genome$g2)
    rt <- run_style(st, "tx")
    expect_setequal(names(rt$cds), st$tx)
  })

  test_that(paste0("append_annotations finds every extracted gene: ", nm), {
    st <- styles[[nm]]
    r <- run_style(st, "gene")
    # The names extract_cds wrote, as a dN/dS table would carry them.
    tab <- data.frame(query_id = names(r$cds), subject_id = names(r$cds), dN = 0.01, dS = 0.1, dNdS = 0.1)
    f <- file.path(r$dir, "dnds.tsv")
    utils::write.table(tab, f, sep = "\t", quote = FALSE, row.names = FALSE)
    msgs <- character(0)
    out <- withCallingHandlers(
      append_annotations(dnds_file = f, query_gff = r$gff, subject_gff = r$gff),
      message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
    expect_false(any(grepl("not found in its GFF", msgs)))
    expect_false(anyNA(out$q_gff_start))
    expect_identical(out$q_gff_start[match(st$genes, out$query_id)], c(30, 700))
    expect_match(out$q_attributes[match(st$genes[1], out$query_id)], "GO:0003677")
  })
}

# ---- Names DIAMOND and orthologr cannot use (docs/validation/known-issues.md) ----

test_that("unusable sequence names are recognised, and usable ones are not", {
  b <- dndsR:::.unsafe_seq_names(c("g 1", "g\t2", "gnl|JCVI|m.1", "ref|NM_1|", "gi|1|ref|g", "sp|P1|g",
                                   "lcl|g1", "x|g1", "AT1G01010", "g;1", "gene:A", NA))
  expect_setequal(b$whitespace, c("g 1", "g\t2"))
  expect_setequal(b$ncbi_tag, c("gnl|JCVI|m.1", "ref|NM_1|", "gi|1|ref|g", "sp|P1|g"))
  expect_length(dndsR:::.unsafe_seq_names("g 1", whitespace = FALSE)$whitespace, 0)
})

pipe_gff <- function(gene1, gene2, tx1, tx2) c(
  sprintf("chr1\tp\tgene\t30\t269\t.\t+\t.\tID=%s", gene1),
  sprintf("chr1\tp\tmRNA\t30\t269\t.\t+\t.\tID=%s;Parent=%s", tx1, gene1),
  sprintf("chr1\tp\tCDS\t30\t89\t.\t+\t0\tParent=%s", tx1), sprintf("chr1\tp\tCDS\t120\t269\t.\t+\t0\tParent=%s", tx1),
  sprintf("chr1\tp\tgene\t700\t999\t.\t-\t.\tID=%s", gene2),
  sprintf("chr1\tp\tmRNA\t700\t999\t.\t-\t.\tID=%s;Parent=%s", tx2, gene2),
  sprintf("chr1\tp\tCDS\t700\t999\t.\t-\t0\tParent=%s", tx2))

test_that("extract_cds stops on gene IDs with whitespace, naming them", {
  st <- list(lines = pipe_gff("gene A1", "gene A2", "t A1", "t A2"))
  expect_error(run_style(st, "gene"), "contain whitespace, e.g. 'gene A1', 'gene A2'")
})

test_that("NCBI-tagged transcript IDs stop transcript mode, and gene mode still works", {
  st <- list(lines = pipe_gff("gene-A1", "gene-A2", "rna-gnl|JCVI|mRNA.A1.1", "rna-gnl|JCVI|mRNA.A2.1"))
  expect_error(run_style(st, "tx"), "NCBI database tag.*'gnl\\|JCVI\\|mRNA.A1.1'.*group_by = \"gene\"")
  expect_setequal(names(run_style(st, "gene")$cds), c("A1", "A2"))
})

test_that("calculate_dnds stops on NCBI-tagged names before any alignment", {
  dir <- withr::local_tempdir()
  f <- file.path(dir, "q.fasta")
  writeLines(c(">ref|g1| a description", "ATGAAATAA", ">ref|g2|", "ATGCCCTAA"), f)
  expect_error(calculate_dnds(comparison_name = "c", query_seq = f, subject_seq = f, output_dir = dir, aligner = "blast"),
               "start with an NCBI database tag.*'ref\\|g1\\|'")
})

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
  run <- function(name, q_ids, s_ids, extra_bad = FALSE, method = "Comeron") {
    d <- file.path(dir, name); dir.create(d)
    q <- query; qn <- q_ids
    if (extra_bad) { q <- c(q, list(c(query[[2]], "A"))); qn <- c(qn, "bad-1") }   # not a whole number of codons
    write(q, qn, file.path(d, "q.fasta")); write(subject, s_ids, file.path(d, "s.fasta"))
    suppressMessages(suppressWarnings(dndsR::calculate_dnds(query_seq = file.path(d, "q.fasta"), subject_seq = file.path(d, "s.fasta"),
                                                            comparison_name = name, output_dir = d, comp_cores = 1, dnds_method = method)))
    read <- function(f) utils::read.delim(file.path(d, name, f), colClasses = "character", quote = "", comment.char = "", na.strings = NULL)
    list(dnds = read(paste0(name, "_dnds.tsv")), flags = read(paste0(name, "_dnds_reliability.tsv")), dir = file.path(d, name))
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
  expect_identical(a$flags$query_id, a$dnds$query_id)
  expect_identical(a$flags[setdiff(names(a$flags), c("query_id", "subject_id"))],
                   p$flags[setdiff(names(p$flags), c("query_id", "subject_id"))])
  expect_true(all(a$dnds$query_id %in% awkward_q) && all(a$dnds$subject_id %in% awkward_s))
  # KaKs_Calculator methods read the codon alignments: the same comparison, where it is installed.
  if (nzchar(Sys.which("KaKs_Calculator"))) {
    ak <- run("awkward_ng", awkward_q, awkward_s, method = "NG"); pk <- run("plain_ng", plain(awkward_q, "q"), plain(awkward_s, "s"), method = "NG")
    expect_identical(ak$dnds[values], pk$dnds[values])
    expect_identical(ak$dnds$query_id, unname(back_q[pk$dnds$query_id]))
    expect_false(all(is.na(suppressWarnings(as.numeric(ak$dnds$dS)))))
  }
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
