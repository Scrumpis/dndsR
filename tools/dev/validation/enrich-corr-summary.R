# Enrichment-correction study summary (docs/dev/enrichment-correction-study.md; rules fixed there).
#   Rscript enrich-corr-summary.R <runs dir> <annot dir map tsv: pair annot custom go_ancestors> <out prefix>
#     <phase: D|C> <study root> <preflight dir> [frozen method]
# Every cell (pair, kind, scenario, rate or threshold, divergence) x family x method:
#   complete nulls (no spiked term): share of runs with any significant term (every term is null), Wilson 95%;
#   planted cells: per run, a significant term is TRUE if spiked, RELATED if its genes overlap the spiked
#   genes beyond chance (hypergeometric p < 0.001), otherwise FALSE; FDP = false / significant (0 if none),
#   mean FDP with a bootstrap 95% interval over runs; power = share of the 5 spiked terms found (IPR family).
# A run counts as one trial for a method when its family row says "ok" or "no_positive" (no discovery);
# "method_unavailable" runs are excluded from that method and counted. The summary STOPS if any expected
# run (from the blocks files) has no result or a result is incomplete: nothing is selected on partial data.
# go_default results (godef_<seed>.tsv, every seed that is a multiple of five, required) enter as method go_default, family GO.
a <- commandArgs(TRUE); runs <- a[1]; map <- utils::read.delim(a[2], stringsAsFactors = FALSE); prefix <- a[3]; phase <- a[4]
blocks <- do.call(rbind, lapply(strsplit(a[5], ",")[[1]], utils::read.delim, stringsAsFactors = FALSE))
wilson <- function(k, n, z = 1.96) { if (n == 0) return(c(NA, NA)); p <- k / n; d <- 1 + z^2 / n; c0 <- (p + z^2 / (2 * n)) / d
  h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d; c(max(0, c0 - h), min(1, c0 + h)) }
split_terms <- function(x) strsplit(ifelse(is.na(x), "", x), "[;,|]")
METHODS <- c("fisher", "pb_floor", "pb_floor05", "pb_floor20", "pb_gam", "pb_rich", "pb_len", "goglm", "cmh_10x10", "goseq_len", "goseq_both")
members_cache <- new.env()
members_of <- function(pair) {
  if (!is.null(members_cache[[pair]])) return(members_cache[[pair]])
  m <- map[map$pair == pair, ]
  d <- utils::read.table(m$annot, sep = "\t", header = TRUE, quote = "", comment.char = "", stringsAsFactors = FALSE)
  d <- d[!duplicated(d$query_id), ]
  ipr <- split_terms(d$q_ipr); go <- split_terms(d$q_go)
  cs <- utils::read.delim(m$custom, quote = "", stringsAsFactors = FALSE)
  anc <- utils::read.delim(m$go_ancestors, stringsAsFactors = FALSE); up <- split(anc$ancestor, anc$term)
  goall <- lapply(go, function(t) unique(unlist(up[t], use.names = FALSE)))
  res <- list(IPR = split(rep(d$query_id, lengths(ipr)), unlist(ipr)), GO = split(rep(d$query_id, lengths(goall)), unlist(goall)),
              CUSTOM = split(cs$gene, cs$set), n = nrow(d))
  assign(pair, res, members_cache); res
}
# expected runs: the summary computes the ledger itself (enrich-corr-ledger.py, from the design enumeration and
# per-run seals) and stops unless it reports every designed run accepted or excluded by a recorded decision.
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
lp <- tempfile("ledger")
st <- system2("python3", c("-I", file.path(dirname(self), "enrich-corr-ledger.py"), a[5], a[6], lp), stdout = TRUE, stderr = TRUE)
if (!identical(attr(st, "status"), NULL) && attr(st, "status") != 0) stop("The ledger reports open runs: ", paste(utils::tail(st, 4), collapse = " | "))
ledger <- utils::read.delim(paste0(lp, "_ledger.tsv"), stringsAsFactors = FALSE)
ledger <- ledger[ledger$phase == phase, ]
if (!nrow(ledger)) stop("The ledger has no cell for phase ", phase)
use <- ledger[ledger$evaluable == 1, ]
expected <- do.call(rbind, lapply(seq_len(nrow(use)), function(i) { u <- use[i, ]
  rate <- as.character(u$rate); cell <- paste0(u$kind, "-", u$scenario, "-", rate, "-div", u$div)
  data.frame(pair = u$pair, cell = cell, dir = file.path(u$pair, cell), seed = u$first_seed + seq_len(u$designed) - 1L, kind = u$kind) }))
split_cells <- split(expected, expected$dir)
nulls <- list(); planted <- list(); unavailable <- list(); incomplete <- character()
for (dir in names(split_cells)) {
  x <- split_cells[[dir]]; pair <- x$pair[1]; cell <- x$cell[1]
  exact <- x$kind[1] == "exact"; thr <- if (exact) "1" else c("1", "q0.9", "q0.95")
  methods <- c(METHODS, if (exact) "oracle")
  for (seed in x$seed) {
    f <- file.path(runs, dir, paste0("terms_", seed, ".tsv"))
    r <- utils::read.delim(f, stringsAsFactors = FALSE)
    if (is.null(r$status)) r$status <- "ok"                       # written before the status column: complete rows required below
    fam <- r[r$term == "(family)", ]; hits <- r[r$term != "(family)", ]
    need <- expand.grid(family = c("GO", "IPR", "CUSTOM"), threshold = thr, method = methods, stringsAsFactors = FALSE)
    got <- paste(fam$family, fam$threshold, fam$method)
    if (!all(paste(need$family, need$threshold, need$method) %in% got)) { incomplete <- c(incomplete, f); next }
    gd <- file.path(runs, dir, paste0("godef_", seed, ".tsv"))
    if (file.exists(gd)) {
      g <- utils::read.delim(gd, stringsAsFactors = FALSE)
      gf <- g[g$term == "(family)", ]; gh <- g[g$term != "(family)", ]
      fam <- rbind(fam[c("family", "threshold", "method", "status", "diag_p")], data.frame(family = "GO", threshold = gf$threshold, method = "go_default", status = gf$status, diag_p = NA))
      hits <- rbind(hits[c("family", "threshold", "method", "term")], if (nrow(gh)) data.frame(family = "GO", threshold = gh$threshold, method = "go_default", term = gh$term))
    }
    lab <- file.path(runs, dir, sprintf("labels_%s.tsv.gz", seed)); h <- readLines(gzfile(lab), n = 1L)
    spiked_terms <- if (grepl("spiked_terms=", h)) strsplit(sub("^.*spiked_terms=([^ ]*).*$", "\\1", h), ",")[[1]] else character()
    spiked_terms <- spiked_terms[nzchar(spiked_terms)]
    if (length(spiked_terms)) {
      lb <- utils::read.table(gzfile(lab), sep = "\t", header = TRUE, quote = "", comment.char = "#", stringsAsFactors = FALSE)
      sg <- lb$query_id[lb$spiked]; mem <- members_of(pair); N <- mem$n
    }
    for (i in seq_len(nrow(fam))) {
      z <- fam[i, ]; key <- paste(pair, cell, z$family, z$threshold, z$method, sep = "|")
      if (z$status == "method_unavailable") { unavailable[[length(unavailable) + 1L]] <- data.frame(key = key); next }
      h2 <- hits[hits$family == z$family & hits$threshold == z$threshold & hits$method == z$method, ]
      base <- data.frame(key = key, pair = pair, cell = cell, seed = seed, family = z$family, threshold = as.character(z$threshold), method = z$method,
                         diag_p = { v <- suppressWarnings(as.numeric(strsplit(as.character(z$diag_p), ",")[[1]])); if (all(is.na(v))) NA_real_ else min(1, length(v) * min(v, na.rm = TRUE)) })   # GO: Bonferroni over its ontologies
      if (!length(spiked_terms)) {
        nulls[[length(nulls) + 1L]] <- cbind(base, any_false = nrow(h2) > 0)
      } else {
        status <- vapply(h2$term, function(t) {
          if (t %in% spiked_terms) return("true")
          g <- mem[[z$family]][[t]]; if (is.null(g)) return("false")
          k <- sum(g %in% sg); if (stats::phyper(k - 1, length(sg), N - length(sg), length(g), lower.tail = FALSE) < 0.001) "related" else "false"
        }, "")
        # The design: a term is true only if spiked; overlapping (related) terms are null and are also reported apart.
        planted[[length(planted) + 1L]] <- cbind(base, fdp = if (nrow(h2)) sum(status != "true") / nrow(h2) else 0,
                                                 fdp_overlap_tolerant = if (nrow(h2)) sum(status == "false") / nrow(h2) else 0, related = sum(status == "related"), called = nrow(h2),
                                                 power = if (z$family == "IPR") mean(spiked_terms %in% h2$term) else NA_real_)
      }
    }
  }
}
if (length(incomplete)) stop(length(incomplete), " incomplete result files (run enrich-corr-check.py --move, then recompute), e.g. ", paste(utils::head(incomplete, 3), collapse = ", "))
w <- function(x, what) utils::write.table(x, paste0(prefix, "_", what, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
nl <- do.call(rbind, nulls); pl <- do.call(rbind, planted)
ns <- ps <- NULL
if (!is.null(nl)) { ns <- do.call(rbind, lapply(split(nl, nl$key), function(x) { ci <- wilson(sum(x$any_false), nrow(x))
    data.frame(x[1, c("pair", "cell", "family", "threshold", "method")], runs = nrow(x), any_false = sum(x$any_false), rate = mean(x$any_false), lo = ci[1], hi = ci[2],
               flagged = sum(x$diag_p < 0.05, na.rm = TRUE), unflagged = sum(!(x$diag_p < 0.05), na.rm = TRUE),
               unflagged_any_false = sum(x$any_false & !(x$diag_p < 0.05), na.rm = TRUE)) })); w(ns, "nulls") }
if (!is.null(pl)) { ps <- do.call(rbind, lapply(split(pl, pl$key), function(x) { set.seed(1); bs <- replicate(2000, mean(sample(x$fdp, replace = TRUE)))
    bp <- if (all(is.na(x$power))) c(NA, NA) else stats::quantile(replicate(2000, mean(sample(x$power, replace = TRUE))), c(0.025, 0.975), names = FALSE)
    data.frame(x[1, c("pair", "cell", "family", "threshold", "method")], runs = nrow(x), mean_fdp = mean(x$fdp), mean_fdp_overlap_tolerant = mean(x$fdp_overlap_tolerant), related_terms = sum(x$related), called_terms = sum(x$called), fdp_lo = stats::quantile(bs, 0.025, names = FALSE),
      fdp_hi = stats::quantile(bs, 0.975, names = FALSE), power = mean(x$power), power_lo = bp[1], power_hi = bp[2]) })); w(ps, "planted") }
if (length(unavailable)) { u <- as.data.frame(table(key = do.call(rbind, unavailable)$key)); w(u, "unavailable") }
at_one <- function(t) grepl("^exact-.*-obs-", t$cell) | (grepl("^estimator-", t$cell) & t$threshold == "1")
if (phase == "D") {
  # Selection rule (fixed in the design): complete-null rate <= 5% (point) in every null cell at dN/dS > 1
  # (exact cells at the observed rate, estimator cells at threshold 1); then highest median power relative to
  # the oracle in the planted exact-label cells (paired by pair and cell); ties within 2 points to the simpler.
  cand <- setdiff(unique(ns$method), c("oracle", "go_default"))
  eligible <- cand[vapply(cand, function(m) { x <- ns[at_one(ns) & ns$method == m, ]; nrow(x) > 0 && all(x$rate <= 0.05) }, TRUE)]
  pe <- ps[grepl("^exact-", ps$cell) & ps$family == "IPR", ]
  rel <- vapply(cand, function(m) { x <- merge(pe[pe$method == m, c("pair", "cell", "power")], pe[pe$method == "oracle", c("pair", "cell", "power")], by = c("pair", "cell"))
    stats::median(x$power.x / pmax(x$power.y, 1e-9)) }, 0)
  simplicity <- c("pb_floor", "pb_len", "pb_rich", "pb_floor05", "pb_floor20", "pb_gam", "goglm", "goseq_len", "goseq_both", "cmh_10x10", "fisher")
  pick <- if (length(eligible)) { best <- max(rel[eligible]); near <- eligible[rel[eligible] >= best - 0.02]; intersect(simplicity, near)[1] } else NA
  sel <- data.frame(method = cand, eligible = cand %in% eligible, worst_null_rate_at_1 = vapply(cand, function(m) max(ns$rate[at_one(ns) & ns$method == m]), 0),
                    median_power_vs_oracle = rel, chosen = cand %in% pick)
  w(sel, "selection"); print(sel, row.names = FALSE, digits = 3)
  atq <- ns[(grepl("^exact-.*-0.05-", ns$cell) | (grepl("^estimator-", ns$cell) & ns$threshold == "q0.95")), ]
  q3 <- data.frame(method = cand, worst_null_rate_q095 = vapply(cand, function(m) if (any(atq$method == m)) max(atq$rate[atq$method == m]) else NA, 0))
  w(q3, "q095"); print(q3, row.names = FALSE, digits = 3)
} else {
  # Phase C criteria, per pair, for the frozen adjusted method (6th argument).
  frozen <- a[7]; if (is.na(frozen)) stop("Phase C needs the frozen method as the 6th argument")
  crit <- list()
  add <- function(pair, criterion, threshold, pass, detail) crit[[length(crit) + 1L]] <<- data.frame(pair = pair, criterion = criterion, threshold = threshold, pass = pass, detail = detail)
  for (p in unique(c(ns$pair, ps$pair))) for (t in c("1", "q0.9", "q0.95")) {
    rate <- c("1" = "obs", "q0.9" = "0.10", "q0.95" = "0.05")[[t]]
    at <- function(x) x$pair == p & x$method == frozen & ((grepl(paste0("^exact-.*-", rate, "-"), x$cell)) | (grepl("^estimator-", x$cell) & x$threshold == t))
    x <- ns[at(ns), ]; bad <- x$rate > 0.05 | x$hi > 0.075
    add(p, "C1 complete nulls", t, nrow(x) > 0 && !any(bad), sprintf("%d cells; worst rate %.3f, worst upper %.3f", nrow(x), max(x$rate), max(x$hi)))
    y <- ps[at(ps), ]
    add(p, "C2 mixed nulls", t, nrow(y) > 0 && all(y$mean_fdp <= 0.05), sprintf("%d cells; worst mean FDP %.3f (upper %.3f)", nrow(y), max(y$mean_fdp), max(y$fdp_hi)))
  }
  # C3: power non-inferiority to Fisher in the N0 planted cells (loss under 5 points, interval lower bound above -10), paired by run.
  q <- pl[grepl("^exact-N0s_.*-obs-", pl$cell) & pl$family == "IPR" & pl$method %in% c(frozen, "fisher"), ]   # dN/dS > 1 only
  for (p in setdiff(unique(ledger$pair), unique(q$pair))) add(p, "C3 power vs Fisher (N0)", "1", NA, "not evaluable: no observed-rate planted cell")
  for (p in unique(q$pair)) { z <- q[q$pair == p, ]; u <- split(z, z$cell)
    d <- unlist(lapply(u, function(v) { m <- merge(v[v$method == frozen, c("seed", "power")], v[v$method == "fisher", c("seed", "power")], by = "seed"); m$power.x - m$power.y }))
    if (!length(d)) { add(p, "C3 power vs Fisher (N0)", "1", NA, "not evaluable: no paired runs"); next }
    set.seed(1); bs <- replicate(2000, mean(sample(d, replace = TRUE))); lo <- stats::quantile(bs, 0.025, names = FALSE)
    add(p, "C3 power vs Fisher (N0)", "1", mean(d) > -0.05 && lo > -0.10, sprintf("difference %.3f, lower bound %.3f", mean(d), lo)) }
  cr <- do.call(rbind, crit); w(cr, "criteria"); print(cr, row.names = FALSE)
  # Domain diagnostic (Q5): cells where the unadjusted test's rate exceeds 5% (lower Wilson bound) are "positive".
  f <- ns[ns$method == "fisher", ]; pos <- f$lo > 0.05
  diag <- data.frame(positive_cells = sum(pos), sensitivity = sum(f$flagged[pos]) / sum(f$flagged[pos] + f$unflagged[pos]),
                     specificity = sum(f$unflagged[!pos]) / sum(f$flagged[!pos] + f$unflagged[!pos]),
                     worst_unflagged_rate = max(ifelse(f$unflagged > 0, f$unflagged_any_false / f$unflagged, 0)),
                     worst_unflagged_upper = if (sum(f$unflagged) == 0) NA_real_ else max(mapply(function(k, n) if (n > 0) wilson(k, n)[2] else 0, f$unflagged_any_false, f$unflagged)))
  no_trials <- sum(f$flagged + f$unflagged == 0)
  diag$cells_without_diagnostic <- no_trials
  diag$criterion_met <- if (no_trials > 0 || is.na(diag$worst_unflagged_upper)) NA else diag$worst_unflagged_rate <= 0.05 && diag$worst_unflagged_upper <= 0.075
  w(diag, "diagnostic"); print(diag, row.names = FALSE)
}
