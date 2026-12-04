# Enrichment methods paper, pilot summary (enrich-paper-pilot.md). Rules fixed before the pilot was read:
#   null cells (bylen, tlds): every term is null; per run, "any false" = at least one BH 0.05 discovery in the
#     family. Rate over runs with a Wilson 95% interval (12 runs: a feasibility reading, not calibration).
#   planted cells (spike_*, spikeds_*): a discovery is TRUE if the term was planted, RELATED if its genes
#     overlap the planted genes beyond chance (hypergeometric p < 0.001), FALSE otherwise. Power = share of
#     the 5 planted InterPro terms found; FDP strict = (related + false) / discoveries (the design counts
#     related terms as null), FDP unrelated = false / discoveries; "any unrelated false" per run.
#   cost: mean seconds per run, per method and family, and the simulation's seconds.
#   Rscript enrich-paper-pilot-summary.R <pilot dir> <dnds_annot.tsv> <go_ancestors.tsv> <out prefix>
a <- commandArgs(TRUE); P <- a[1]; prefix <- a[4]
d <- read.table(a[2], sep = "\t", header = TRUE, quote = "", comment.char = "", stringsAsFactors = FALSE)
d <- d[!duplicated(d$query_id), ]
split_terms <- function(x) lapply(strsplit(ifelse(is.na(x), "", x), "[;,|]"), function(t) unique(t[nzchar(t) & t != "NA"]))
anc <- read.table(a[3], sep = "\t", header = TRUE, stringsAsFactors = FALSE); up <- split(anc$ancestor, anc$term)
go <- lapply(split_terms(d$q_go), function(t) unique(unlist(up[t], use.names = FALSE)))
mem <- function(terms) split(rep(d$query_id, lengths(terms)), unlist(terms, use.names = FALSE))
members <- list(GO = mem(go), IPR = mem(split_terms(d$q_ipr))); N <- nrow(d)
wilson <- function(x, n) { if (!n) return(c(NA, NA)); p <- x / n; z <- 1.96; c0 <- p + z^2 / (2 * n); h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)); c((c0 - h), (c0 + h)) / (1 + z^2 / n) }

rows <- list()
for (cell in list.dirs(file.path(P, "runs"), recursive = FALSE, full.names = FALSE)) {
  dir <- file.path(P, "runs", cell); seeds <- sub("^terms_([0-9]+)\\.tsv$", "\\1", list.files(dir, "^terms_[0-9]+\\.tsv$"))
  per_run <- list()
  for (sd in seeds) {
    r <- read.delim(file.path(dir, paste0("terms_", sd, ".tsv")), stringsAsFactors = FALSE)
    gc <- file.path(dir, paste0("goglmcont_", sd, ".tsv"))
    if (file.exists(gc)) { g <- read.delim(gc, stringsAsFactors = FALSE)
      r <- rbind(r, data.frame(family = "IPR", method = "goglm_cont", term = "(family)", n_tested = sum(!is.na(g$raw_p)), seconds = NA, universe = NA, positive = NA, truth = NA, p_adj = NA, status = "ok"))
      h <- g[!is.na(g$p_adj) & g$p_adj <= 0.05, ]
      if (nrow(h)) r <- rbind(r, data.frame(family = "IPR", method = "goglm_cont", term = h$term, n_tested = NA, seconds = NA, universe = NA, positive = NA, truth = NA, p_adj = h$p_adj, status = "ok")) }
    lab <- file.path(dir, paste0("labels_", sd, ".tsv.gz")); hd <- readLines(gzfile(lab), n = 1L)
    spiked_terms <- if (grepl("spiked_terms=[^ ]", hd)) strsplit(sub("^.*spiked_terms=([^ ]*).*$", "\\1", hd), ",")[[1]] else character()
    sg <- character()
    if (length(spiked_terms)) { lb <- read.table(gzfile(lab), sep = "\t", header = TRUE, quote = "", comment.char = "#", stringsAsFactors = FALSE); sg <- lb$query_id[lb$spiked] }
    fam <- r[r$term == "(family)", ]
    for (k in seq_len(nrow(fam))) {
      f <- fam$family[k]; m <- fam$method[k]; hits <- r$term[r$term != "(family)" & r$family == f & r$method == m]
      status <- vapply(hits, function(t) {
        if (t %in% spiked_terms) return("true"); if (!length(sg)) return("false")
        g <- members[[f]][[t]]; if (is.null(g)) return("false")
        k2 <- sum(g %in% sg); if (stats::phyper(k2 - 1, length(sg), N - length(sg), length(g), lower.tail = FALSE) < 0.001) "related" else "false" }, "")
      per_run[[length(per_run) + 1L]] <- data.frame(cell = cell, seed = sd, family = f, method = m, status = fam$status[k], seconds = fam$seconds[k],
        n = length(hits), n_true = sum(status == "true"), n_related = sum(status == "related"), n_false = sum(status == "false"),
        power = if (length(spiked_terms) && f == "IPR") sum(status == "true") / length(spiked_terms) else NA)
    }
  }
  if (!length(per_run)) next
  x <- do.call(rbind, per_run)
  for (key in unique(paste(x$family, x$method))) {
    y <- x[paste(x$family, x$method) == key, ]; n <- nrow(y); planted <- grepl("^spike", cell)
    anyf <- sum(if (planted) y$n_false > 0 else y$n > 0); ci <- wilson(anyf, n)
    rows[[length(rows) + 1L]] <- data.frame(cell = cell, family = y$family[1], method = y$method[1], runs = n,
      runs_not_ok = sum(y$status != "ok"), any_false = anyf, rate = round(anyf / n, 3), lo = round(ci[1], 3), hi = round(ci[2], 3),
      mean_discoveries = round(mean(y$n), 2),
      power = if (planted && y$family[1] == "IPR") round(mean(y$power), 3) else NA,
      fdp_strict = if (planted) round(mean(ifelse(y$n > 0, (y$n_related + y$n_false) / y$n, 0)), 3) else NA,
      fdp_unrelated = if (planted) round(mean(ifelse(y$n > 0, y$n_false / y$n, 0)), 3) else NA,
      seconds = round(mean(y$seconds), 1))
  }
}
res <- do.call(rbind, rows); write.table(res, paste0(prefix, "_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
tm <- file.path(P, "timing.tsv")
if (file.exists(tm)) { t <- read.delim(tm, header = FALSE, col.names = c("cell", "seed", "sim_s", "methods_s"))
  write.table(aggregate(cbind(sim_s, methods_s) ~ cell, t, function(v) round(mean(v))), paste0(prefix, "_timing.tsv"), sep = "\t", quote = FALSE, row.names = FALSE) }
