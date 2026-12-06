# Enrichment methods paper (docs/dev/enrichment-paper-design.md): GOglm, repaired, as a comparator.
#
# The earlier adaptation (enrich-corr-methods.R, "goglm") was a one-sided logistic score test of the term
# indicator in a model of the call, read against the normal distribution. With few calls (AtAl: 189 of
# 20,286 genes under N0) a term of 11 genes expects 0.1 calls, and 2 calls give z = 5.9 (p 1e-9), against a
# likelihood-ratio p of 0.002: the normal approximation of a sparse score fails, and the test called false
# terms in 99-100% of exchangeable-label runs. It was also not GOglm's model.
#
# GOglm as published (Mi et al. 2012, PLoS ONE 7:e46128; the authors' R package GOglm 0.4.2, goglm()):
# per category, glm(member ~ Sig.stat + Length, family = quasibinomial), the Wald t-test of Sig.stat, its
# two-sided p-value kept when the coefficient is positive and set to 1 otherwise. Here:
#   goglm_len  Sig.stat = the call (dN/dS above the threshold, 0/1), Length = log CDS length (as published)
#   goglm_ds   the same with log dS added (our extension, for the dS confounding)
#   goglm_cont Sig.stat = log dN/dS (continuous), Length = log length (estimator labels only; exact labels
#              have two values)
# The fit is glm.fit with the summary computed as summary.glm does; mode "reference" checks it against the
# authors' goglm() on every term of one family.
#   Rscript enrich-paper-goglm.R reference <goglm.R> <dnds_annot.tsv> <labels.tsv.gz>
#   Rscript enrich-paper-goglm.R null <dnds_annot.tsv> <go_ancestors.tsv> <out.tsv> <labels.tsv.gz>...
# null mode writes, per labels file, family and method, the number of terms tested and the number with
# BH p_adj <= 0.05 (every discovery is false under N0 and N1 exact labels), with the old score test
# ("goglm_score") and Fisher's test beside them.
suppressMessages(library(splines))
a <- commandArgs(TRUE); mode <- a[1]

read_labelled <- function(annot, labels) {
  d <- read.table(annot, sep = "\t", header = TRUE, quote = "", comment.char = "", stringsAsFactors = FALSE)
  d$dNdS <- suppressWarnings(as.numeric(d$dNdS)); d$dS <- suppressWarnings(as.numeric(d$dS))
  d <- d[!duplicated(d$query_id), c("query_id", "dNdS", "dS", "q_len", "q_go", "q_ipr")]
  s <- read.table(gzfile(labels), sep = "\t", header = TRUE, quote = "", comment.char = "#", stringsAsFactors = FALSE)
  d <- d[match(s$query_id, d$query_id), ]; ok <- !is.na(d$query_id); d <- d[ok, ]; s <- s[ok, ]
  d$dNdS <- s$dNdS; d$dS <- if (!is.null(s$dS_cov)) s$dS_cov else s$dS
  if (!is.null(s$q_len)) d$q_len <- s$q_len
  d[is.finite(d$dNdS) & d$dNdS < 10 & is.finite(d$dS) & d$dS > 0 & is.finite(d$q_len) & d$q_len > 0, ]
}
split_terms <- function(x) lapply(strsplit(ifelse(is.na(x), "", x), "[;,|]"), function(t) unique(t[nzchar(t) & t != "NA"]))
members_of <- function(terms, min_total = 10L) {
  m <- split(rep(seq_along(terms), lengths(terms)), unlist(terms, use.names = FALSE)); m[lengths(m) >= min_total]
}

# One GOglm fit: the published quasibinomial Wald t-test of column 2, signed as goglm() signs it.
goglm_p <- function(X, member) {
  fit <- suppressWarnings(stats::glm.fit(X, member, family = stats::quasibinomial(), control = list(maxit = 50)))
  if (fit$rank < ncol(X)) return(NA_real_)
  df_r <- fit$df.residual; disp <- sum((fit$weights * fit$residuals^2)[fit$weights > 0]) / df_r
  piv <- fit$qr$pivot; cov_u <- chol2inv(fit$qr$qr[seq_len(fit$rank), seq_len(fit$rank), drop = FALSE])
  se <- sqrt(disp * diag(cov_u))[match(2L, piv)]; b <- fit$coefficients[2]
  p <- 2 * stats::pt(-abs(b / se), df_r)
  if (b > 0) p else 1
}

if (mode == "reference") {
  ref_file <- a[2]; d <- read_labelled(a[3], a[4])
  source(ref_file)                       # defines goglm() exactly as the authors' package does
  unfactor <- function(x) as.character(x) # goglm() calls GOglm's unfactor() on the term names
  terms <- split_terms(d$q_ipr); has <- lengths(terms) > 0; d <- d[has, ]; terms <- terms[has]
  y <- as.numeric(d$dNdS > 1); ln <- log(d$q_len); members <- members_of(terms)
  gene_data <- data.frame(Sig.stat = y, Length = ln, row.names = d$query_id)
  cat2genes <- lapply(members, function(i) d$query_id[i])
  t0 <- proc.time()[["elapsed"]]; ref <- goglm(gene_data, cat2genes, n = 9); t_ref <- proc.time()[["elapsed"]] - t0
  X <- cbind(1, y, ln)
  t0 <- proc.time()[["elapsed"]]; ours <- vapply(members, function(i) goglm_p(X, as.numeric(seq_along(y) %in% i)), 0); t_ours <- proc.time()[["elapsed"]] - t0
  ref_p <- setNames(ref$over.p, as.character(ref$GOID))[names(ours)]
  cat(sprintf("terms %d (reference ranks %d); max |difference| %.3g; reference %.1f s, ours %.1f s\n",
              length(ours), sum(!is.na(ref_p)), max(abs(ref_p - ours), na.rm = TRUE), t_ref, t_ours))
  quit(save = "no")
}

annot <- a[2]; anc <- read.table(a[3], sep = "\t", header = TRUE, stringsAsFactors = FALSE); out <- a[4]; files <- a[-(1:4)]
rows <- list()
for (f in files) {
  d <- read_labelled(annot, f)
  direct <- split_terms(d$q_go)
  fam <- c(lapply(setNames(c("BP", "MF", "CC"), c("GO_BP", "GO_MF", "GO_CC")), function(o) {
    up <- split(anc$ancestor[anc$ontology == o], anc$term[anc$ontology == o])
    lapply(direct, function(t) unique(unlist(up[t], use.names = FALSE))) }), list(IPR = split_terms(d$q_ipr)))
  for (fn in names(fam)) {
    terms <- fam[[fn]]; has <- lengths(terms) > 0; y <- d$dNdS[has] > 1; ln <- log(d$q_len[has]); lds <- log(d$dS[has])
    members <- members_of(terms[has]); N <- length(y); K <- sum(y)
    if (!K || !length(members)) next
    p0 <- stats::fitted(suppressWarnings(stats::glm(y ~ ns(ln, 3) + ns(lds, 3), family = stats::binomial())))
    X0 <- stats::model.matrix(~ ns(ln, 3) + ns(lds, 3)); W <- p0 * (1 - p0); r <- y - p0
    XtWX_inv <- solve(crossprod(X0 * sqrt(W)))
    Xl <- cbind(1, as.numeric(y), ln); Xd <- cbind(1, as.numeric(y), ln, lds)
    pv <- t(vapply(members, function(i) {
      mem <- as.numeric(seq_len(N) %in% i); k <- sum(y[i])
      xw <- colSums(X0[i, , drop = FALSE] * W[i]); info <- sum(W[i]) - drop(t(xw) %*% XtWX_inv %*% xw)
      c(fisher = stats::phyper(k - 1L, K, N - K, length(i), lower.tail = FALSE),
        goglm_score = if (info > 1e-12) stats::pnorm(sum(r[i]) / sqrt(info), lower.tail = FALSE) else 1,
        goglm_len = goglm_p(Xl, mem), goglm_ds = goglm_p(Xd, mem))
    }, numeric(4)))
    for (m in colnames(pv)) rows[[length(rows) + 1L]] <- data.frame(labels = basename(f), cell = basename(dirname(f)), family = fn,
      method = m, tested = sum(!is.na(pv[, m])), unavailable = sum(is.na(pv[, m])),
      discoveries = sum(stats::p.adjust(pv[, m], "BH") <= 0.05, na.rm = TRUE), min_p = signif(min(pv[, m], na.rm = TRUE), 3))
  }
}
write.table(do.call(rbind, rows), out, sep = "\t", quote = FALSE, row.names = FALSE)
