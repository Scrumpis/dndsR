# Reproduces two input-boundary problems reported to the McDonald-Kreitman owner (channel messages 13 and 14).
# Synthetic data; calls internal functions of the installed dndsR. Changes nothing in the package.
#   Rscript mk-input-checks.R
suppressMessages(library(dndsR))
mk <- function(n) get(paste0(".mk_", n), envir = asNamespace("dndsR"))
dir <- tempfile("mk-inputs-"); dir.create(dir)
cds <- c("ATG", "GGT", "GGC", "GGA", "GCT", "GCT", "GCA", "CCA", "CCT", "ACT", "GCC", "TAA")   # one + strand gene at 100-135
genome <- paste0(strrep("A", 99), paste(cds, collapse = ""), strrep("A", 865))
fasta <- file.path(dir, "g.fasta"); writeLines(c(">chr1", genome), fasta)
gff <- file.path(dir, "g.gff3")
writeLines(c("##gff-version 3", "chr1\t.\tgene\t100\t135\t.\t+\t.\tID=gA", "chr1\t.\tmRNA\t100\t135\t.\t+\t.\tID=gA.1;Parent=gA",
             "chr1\t.\tCDS\t100\t135\t.\t+\t0\tParent=gA.1"), gff)
vcf <- file.path(dir, "s.vcf")       # one synonymous SNP at the third position of codon 3 (GGC -> GGT), position 108
writeLines(c("##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO", "chr1\t108\t.\tC\tT\t.\t.\t."), vcf)
# The other species differs from the genome gene at codon 3 (the polymorphic codon) and codon 6.
other <- cds; other[3] <- "GGA"; other[6] <- "GCC"
run <- function(label, query_cds, other_cds, reversed = FALSE) {
  d <- file.path(dir, label); dir.create(d)
  cds_fa <- file.path(d, "q_CDS.fasta"); writeLines(c(">gA", paste(query_cds, collapse = "")), cds_fa)
  aln <- file.path(d, "pair_pal2nal.aln")
  rec <- list(c(">gA", paste(query_cds, collapse = "")), c(">gB", paste(other_cds, collapse = "")))
  writeLines(unlist(if (reversed) rev(rec) else rec), aln)
  res <- tryCatch(suppressMessages(mk("run")(comp_dir = d, comparison_name = label, dnds_res = data.frame(query_id = "gA", subject_id = "gB", dN = 0, dS = 1, dNdS = 0),
    aln_files = aln, snp_file = vcf, snp_side = "query", query_fasta = fasta, subject_fasta = fasta, query_gff = gff, subject_gff = gff,
    query_cds_fasta = cds_fa, subject_cds_fasta = cds_fa)), error = function(e) e)
  if (inherits(res, "error")) return(cat(sprintf("%-28s STOPPED: %s\n", label, conditionMessage(res))))
  t <- utils::read.delim(file.path(d, paste0(label, "_mk.tsv")))
  cat(sprintf("%-28s pn=%s ps=%s dn=%s ds=%s codons_used=%s excluded=%s\n", label, t$pn, t$ps, t$dn, t$ds, t$codons_used, t$codons_excluded_polymorphic))
}
run("consistent_inputs", cds, other)
# 1. Same gene name, but the CDS given to dN/dS lacks codon 2 (another isoform or a stale file); the genome and GFF keep it.
run("cds_disagrees_with_genome", cds[-2], other[-2])
# 2. The same alignment with its two records in the other order. It matters when the alignment has a gap: the
#    other species has one extra codon after codon 1, so codon positions differ between the two records.
gapped <- function(label, reversed) {
  d <- file.path(dir, label); dir.create(d)
  cds_fa <- file.path(d, "q_CDS.fasta"); writeLines(c(">gA", paste(cds, collapse = "")), cds_fa)
  aln <- file.path(d, "pair_pal2nal.aln")
  rec <- list(c(">gA", paste(c(cds[1], "---", cds[-1]), collapse = "")), c(">gB", paste(c(other[1], "AAA", other[-1]), collapse = "")))
  writeLines(unlist(if (reversed) rev(rec) else rec), aln)
  suppressMessages(mk("run")(comp_dir = d, comparison_name = label, dnds_res = data.frame(query_id = "gA", subject_id = "gB", dN = 0, dS = 1, dNdS = 0),
    aln_files = aln, snp_file = vcf, snp_side = "query", query_fasta = fasta, subject_fasta = fasta, query_gff = gff, subject_gff = gff,
    query_cds_fasta = cds_fa, subject_cds_fasta = cds_fa))
  t <- utils::read.delim(file.path(d, paste0(label, "_mk.tsv")))
  cat(sprintf("%-28s pn=%s ps=%s dn=%s ds=%s codons_used=%s excluded=%s\n", label, t$pn, t$ps, t$dn, t$ds, t$codons_used, t$codons_excluded_polymorphic))
}
gapped("gapped_query_record_first", FALSE)
gapped("gapped_records_reversed", TRUE)
