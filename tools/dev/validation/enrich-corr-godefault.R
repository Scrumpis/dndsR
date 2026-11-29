# The go_default comparator of the enrichment-correction study: the real go_enrichment() with its
# defaults (topGO weight01, BH across ontologies), from the study's frozen dndsR, on one run's saved labels.
# Run on every run whose seed is a multiple of five; no new random draws.
#   Rscript enrich-corr-godefault.R <dnds_annot.tsv> <labels.tsv.gz> <thresholds> <out.tsv>
# Writes, per threshold, one "(family)" row (status) and one row per GO term with p_adj <= 0.05.
a <- commandArgs(TRUE); annot <- a[1]; labels <- a[2]; thresholds <- strsplit(a[3], ",")[[1]]; out <- a[4]
s <- read.table(gzfile(labels), sep = "\t", header = TRUE, quote = "", comment.char = "#", stringsAsFactors = FALSE)
kind <- if (grepl("kind=exact", readLines(gzfile(labels), n = 1L))) "exact" else "estimator"
if (kind == "exact") thresholds <- "1"
d <- read.table(annot, sep = "\t", header = TRUE, quote = "", comment.char = "", stringsAsFactors = FALSE, check.names = FALSE)
d <- d[!duplicated(d$query_id), ]
d <- d[match(s$query_id, d$query_id), ]; ok <- !is.na(d$query_id); d <- d[ok, ]; s <- s[ok, ]
d$dNdS <- s$dNdS; d$dS <- s$dS
if (!is.null(s$q_len)) d$q_len <- s$q_len
keep <- is.finite(d$dNdS) & d$dNdS < 10 & is.finite(d$dS) & d$dS > 0 & is.finite(d$q_len) & d$q_len > 0   # the same genes as the other methods
d <- d[keep, ]
has_go <- !is.na(d$q_go) & nzchar(d$q_go)
rows <- list()
for (thr in thresholds) {
  cut <- if (thr == "1") 1 else stats::quantile(d$dNdS[has_go], as.numeric(sub("^q", "", thr)), names = FALSE, type = 7)
  work <- tempfile("godef"); dir.create(work)
  f <- file.path(work, "x_dnds_annot.tsv")
  write.table(d, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  npos <- sum(d$dNdS[has_go] > cut)
  row <- function(term, p_adj, status) data.frame(threshold = thr, method = "go_default", term = term, positive = npos, cut = signif(cut, 5), p_adj = p_adj, status = status)
  if (npos == 0) { rows[[length(rows) + 1L]] <- row("(family)", NA, "no_positive"); next }
  invisible(capture.output(suppressMessages(suppressWarnings(
    dndsR::go_enrichment(dnds_annot_file = f, output_dir = work, sides = "query", pos_threshold = cut,
                         make_plots = FALSE, include_definition = FALSE, threads = 1)))))
  tabs <- list.files(work, pattern = "\\.tsv$", recursive = TRUE, full.names = TRUE)
  tabs <- tabs[basename(tabs) != basename(f)]
  res <- Filter(function(t) all(c("GO_ID", "p_adj") %in% names(t)), lapply(tabs, function(p) tryCatch(read.delim(p, stringsAsFactors = FALSE), error = function(e) data.frame())))
  if (!length(res)) stop("go_enrichment wrote no table with GO_ID and p_adj; files: ", paste(basename(tabs), collapse = ", "))
  hits <- unique(do.call(rbind, lapply(res, function(t) t[is.finite(t$p_adj) & t$p_adj <= 0.05, c("GO_ID", "p_adj"), drop = FALSE])))
  rows[[length(rows) + 1L]] <- row("(family)", NA, "ok")
  if (nrow(hits)) rows[[length(rows) + 1L]] <- row(hits$GO_ID, signif(hits$p_adj, 4), "ok")
  unlink(work, recursive = TRUE)
}
write.table(do.call(rbind, rows), out, sep = "\t", quote = FALSE, row.names = FALSE)
