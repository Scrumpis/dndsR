# Which exact-label cells of the enrichment-correction study can be generated as designed, decided from the
# generator alone (no method is run). One development draw per (scenario, rate), seed 970000.
#   Rscript enrich-corr-preflight.R <tools/dev/validation dir> <pair> <dnds_annot.tsv> <out.tsv>
# A cell is NOT evaluable if the generator fails, if its target rate is 0, or if a scenario that is meant to
# carry confounding gives (nearly) constant true probabilities (p90 - p10 < 1e-6 among unspiked genes).
a <- commandArgs(TRUE); v <- a[1]; pair <- a[2]; annot <- a[3]; out <- a[4]
bases <- c("N0", "N1_0.5", "N1_1", "N1_2", "N1x", "N1r", "N1c", "TL", "NOISY", "LENNOISE")
spikes <- c(paste0(rep(c("N0s_", "N1s_", "N1sds_"), each = 3), c("0.02", "0.05", "0.2")))
rows <- list()
for (sc in c(bases, spikes)) for (rate in c("obs", "0.05", "0.10")) {
  tmp <- tempfile(fileext = ".tsv.gz")
  msg <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", file.path(v, "enrich-corr-labels.R"), annot, sc, rate, "970000", tmp), stdout = TRUE, stderr = TRUE))
  r <- data.frame(pair = pair, scenario = sc, rate = rate, target = NA, p10 = NA, p90 = NA, positives = NA, evaluable = FALSE, reason = "")
  if (!file.exists(tmp)) {
    r$reason <- paste("generator failed:", paste(grep("rror|values at end", msg, value = TRUE), collapse = " "))
  } else {
    head <- readLines(gzfile(tmp), n = 1L)
    x <- utils::read.table(gzfile(tmp), sep = "\t", header = TRUE, quote = "", comment.char = "#")
    r$target <- as.numeric(sub("^.* rate=([^ ]+) .*$", "\\1", head))
    q <- stats::quantile(x$p_true, c(0.1, 0.9), names = FALSE); r$p10 <- signif(q[1], 4); r$p90 <- signif(q[2], 4)
    r$positives <- sum(x$dNdS > 1)
    constant <- !grepl("^N0", sc)
    if (r$target == 0) r$reason <- "no observed positive: target rate 0"
    else if (constant && q[2] - q[1] < 1e-6) r$reason <- "true probabilities concentrated (p90 - p10 below 1e-6): no usable confounding"
    else r$evaluable <- TRUE
    unlink(tmp)
  }
  rows[[length(rows) + 1L]] <- r
}
utils::write.table(do.call(rbind, rows), out, sep = "\t", quote = FALSE, row.names = FALSE)
