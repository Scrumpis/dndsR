# Enrichment methods paper, pilot: GOglm with a continuous significance statistic, as published.
# GOglm (Mi et al. 2012) was designed for a continuous statistic, the transformed DE p-value; with a rare
# 0/1 call its Wald test on sparse tables is anticonservative even with exchangeable labels
# (enrich-paper-pilot.md). Here Sig.stat = log(1 - log(p_gene)) (GOglm's "d.log" transform), p_gene being
# the gene's one-sided test of omega > 1 from its counts: P(Nd >= observed | Nd + Sd) under a binomial with
# p0 = N / (N + S), read as a beta tail so that Nei-Gojobori's fractional counts are allowed. Length = log
# CDS length. InterPro family only (cost). Fit and test as enrich-paper-goglm.R (equal to goglm()).
#   Rscript enrich-paper-goglm-cont.R <dnds_annot.tsv> <labels.tsv.gz> <out.tsv>
a <- commandArgs(TRUE)
d <- read.table(a[1], sep = "\t", header = TRUE, quote = "", comment.char = "", stringsAsFactors = FALSE)
d <- d[!duplicated(d$query_id), c("query_id", "q_len", "q_ipr")]
s <- read.table(gzfile(a[2]), sep = "\t", header = TRUE, quote = "", comment.char = "#", stringsAsFactors = FALSE)
d <- cbind(d[match(s$query_id, d$query_id), c("q_len", "q_ipr")], s); d <- d[!is.na(d$q_len), ]
d$S <- d$syn_sites; d$N <- 3 * d$codons_compared - d$syn_sites; d$D <- d$syn_diff + d$nonsyn_diff
d <- d[is.finite(d$dNdS) & d$dNdS < 10 & is.finite(d$dS) & d$dS > 0 & d$q_len > 0 & is.finite(d$D) & d$N > 0 & d$S > 0, ]
p0 <- d$N / (d$N + d$S); x <- d$nonsyn_diff
p_gene <- ifelse(d$D > 0 & x > 0, stats::pbeta(p0, x, pmax(d$D - x + 1, 1e-9)), 1)   # P(X >= x), X ~ Bin(D, p0), continuous form
sig <- log(1 - log(pmax(p_gene, 1e-300)))
terms <- lapply(strsplit(ifelse(is.na(d$q_ipr), "", d$q_ipr), "[;,|]"), function(t) unique(t[nzchar(t) & t != "NA"]))
has <- lengths(terms) > 0; terms <- terms[has]; sig <- sig[has]; ln <- log(d$q_len[has]); n <- length(sig)
members <- split(rep(seq_along(terms), lengths(terms)), unlist(terms, use.names = FALSE)); members <- members[lengths(members) >= 10L]
goglm_p <- function(X, member) {
  fit <- suppressWarnings(stats::glm.fit(X, member, family = stats::quasibinomial(), control = list(maxit = 50)))
  if (fit$rank < ncol(X)) return(NA_real_)
  df_r <- fit$df.residual; disp <- sum((fit$weights * fit$residuals^2)[fit$weights > 0]) / df_r
  piv <- fit$qr$pivot; cov_u <- chol2inv(fit$qr$qr[seq_len(fit$rank), seq_len(fit$rank), drop = FALSE])
  se <- sqrt(disp * diag(cov_u))[match(2L, piv)]; b <- fit$coefficients[2]
  p <- 2 * stats::pt(-abs(b / se), df_r); if (b > 0) p else 1
}
X <- cbind(1, sig, ln); t0 <- proc.time()[["elapsed"]]
p <- vapply(members, function(i) goglm_p(X, as.numeric(seq_len(n) %in% i)), 0)
q <- stats::p.adjust(p, "BH")
out <- data.frame(family = "IPR", method = "goglm_cont", term = names(p), size = lengths(members), raw_p = signif(p, 6), p_adj = signif(q, 6))
attr(out, "seconds") <- proc.time()[["elapsed"]] - t0
write.table(out, a[3], sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("goglm_cont: %d terms, %d with p_adj <= 0.05, %.1f s\n", length(p), sum(q <= 0.05, na.rm = TRUE), attr(out, "seconds")))
