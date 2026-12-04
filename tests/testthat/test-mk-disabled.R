# The McDonald-Kreitman test is disabled in this release (maintainer decision, DECISIONS.md,
# 2026-12-03): every way a user can ask for it must stop with an explanation, and comparison files
# without MK values must work as before. Expected outcomes follow from the decision, not from output.

cf <- function(dir, lines) { p <- file.path(dir, "cf.txt"); writeLines(lines, p); p }
row5 <- "c1 q.fa q.gff s.fa s.gff"

test_that("a comparison file with MK values stops calculate_dnds and split_comparisons", {
  withr::local_options(dndsR.mk_development = NULL)
  d <- withr::local_tempdir()
  with_mk <- cf(d, c("comparison_name query_fasta query_gff subject_fasta subject_gff snp_file snp_side",
                     paste(row5, "snps.vcf query")))
  expect_error(.read_comparison_table(with_mk), "McDonald-Kreitman test .* is disabled in dndsR", class = "error")
  # aligner = "blast" passes the DIAMOND check, which runs first, where DIAMOND is absent (R CMD check)
  expect_error(calculate_dnds(comparison_file = with_mk, output_dir = d, aligner = "blast"), "disabled in dndsR")
  expect_error(split_comparisons(comparison_file = with_mk), "disabled in dndsR")
  # a data.frame given in R is checked the same way
  df <- data.frame(comparison_name = "c1", query_fasta = "q.fa", query_gff = "q.gff", subject_fasta = "s.fa",
                   subject_gff = "s.gff", snp_file = "snps.vcf", snp_side = "query")
  expect_error(.read_comparison_table(df), "disabled in dndsR")
  # half-specified rows ask for MK too
  half <- cf(d, c("comparison_name query_fasta query_gff subject_fasta subject_gff snp_file snp_side",
                  paste(row5, "NA query")))
  expect_error(.read_comparison_table(half), "disabled in dndsR")
})

test_that("a headerless file's columns 6 and 7 are explained when they stop the run", {
  withr::local_options(dndsR.mk_development = NULL)
  d <- withr::local_tempdir()
  expect_error(.read_comparison_table(cf(d, paste(row5, "snps.vcf query"))), "columns 6 and 7 were read as snp_file")
})

test_that("comparison files without MK values are read as before", {
  withr::local_options(dndsR.mk_development = NULL)
  d <- withr::local_tempdir()
  expect_identical(nrow(.read_comparison_table(cf(d, row5))), 1L)
  empty <- cf(d, c("comparison_name query_fasta query_gff subject_fasta subject_gff snp_file snp_side",
                   paste(row5, "NA NA"), sub("c1", "c2", paste(row5, "none NULL"))))
  expect_identical(nrow(.read_comparison_table(empty)), 2L)
})

test_that("the development option lifts the check, for the MK tests only", {
  withr::local_options(dndsR.mk_development = TRUE)
  d <- withr::local_tempdir()
  with_mk <- cf(d, c("comparison_name query_fasta query_gff subject_fasta subject_gff snp_file snp_side",
                     paste(row5, "snps.vcf query")))
  expect_identical(.read_comparison_table(with_mk)$snp_file, "snps.vcf")
})
