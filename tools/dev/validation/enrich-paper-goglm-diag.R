# Enrichment methods paper, preparatory check (a): why is GOglm, implemented exactly as published,
# anticonservative here? (enrichment-paper-checks.md; approved 2026-12-04)
# Hypotheses, fixed before running: the excess comes from (1) the quasibinomial dispersion estimate, (2) the
# Wald approximation for rare category membership (10-300 of about 20,000 genes), or (3) small-sample bias of
# the maximum-likelihood coefficient; or from none of these (then the model itself, membership given the
# statistic, is the cause). Per term, the same model member ~ Sig.stat + Length is tested five ways:
#   quasi_wald   GOglm as published (quasibinomial Wald t; equal to goglm())
#   binom_wald   the same Wald test with the dispersion fixed at 1
#   binom_lrt    likelihood-ratio test, binomial
#   firth_lrt    Firth-penalized likelihood-ratio test (Heinze & Schemper 2002)
#   fisher       (0/1 statistic only) Fisher's exact test of call by membership, ignoring length: a reference
# each one-sided as goglm() signs it (p kept when the coefficient is positive, else 1; LRTs halved).
# The dispersion estimate of every term is recorded. InterPro family.
#   Rscript enrich-paper-goglm-diag.R <dnds_annot.tsv> <labels.tsv.gz> <stat: call|cont> <out.tsv>
a <- commandArgs(TRUE); stat <- a[3]
d <- read.table(a[1], sep = "\t", header = TRUE, quote = "", comment.char = "", stringsAsFactors = FALSE)
d$dNdS <- suppressWarnings(as.numeric(d$dNdS)); d$dS <- suppressWarnings(as.numeric(d$dS))
d <- d[!duplicated(d$query_id), c("query_id", "dNdS", "dS", "q_len", "q_ipr")]
s <- read.table(gzfile(a[2]), sep = "\t", header = TRUE, quote = "", comment.char = "#", stringsAsFactors = FALSE)
d <- d[match(s$query_id, d$query_id), ]; ok <- !is.na(d$query_id); d <- d[ok, ]; s <- s[ok, ]
d$dNdS <- s$dNdS; d$dS <- s$dS; if (!is.null(s$q_len)) d$q_len <- s$q_len
keep <- is.finite(d$dNdS) & d$dNdS < 10 & is.finite(d$dS) & d$dS > 0 & is.finite(d$q_len) & d$q_len > 0
if (stat == "cont") { S <- s$syn_sites; Nn <- 3 * s$codons_compared - S; D <- s$syn_diff + s$nonsyn_diff
  keep <- keep & is.finite(D) & Nn > 0 & S > 0
  p0 <- Nn / (Nn + S); x <- s$nonsyn_diff
  pg <- ifelse(D > 0 & x > 0, stats::pbeta(p0, x, pmax(D - x + 1, 1e-9)), 1); d$sig <- log(1 - log(pmax(pg, 1e-300))) }
d <- d[keep, ]
terms <- lapply(strsplit(ifelse(is.na(d$q_ipr), "", d$q_ipr), "[;,|]"), function(t) unique(t[nzchar(t) & t != "NA"]))
has <- lengths(terms) > 0; d <- d[has, ]; terms <- terms[has]; n <- nrow(d)
call <- as.numeric(d$dNdS > 1); sig <- if (stat == "cont") d$sig else call; ln <- log(d$q_len)
members <- split(rep(seq_along(terms), lengths(terms)), unlist(terms, use.names = FALSE)); members <- members[lengths(members) >= 10L]

irls <- function(X, y, firth = FALSE) {
  mu <- (y + 0.5) / 2; eta <- stats::qlogis(mu); pl_old <- -Inf
  for (it in 1:100) {
    w <- mu * (1 - mu); XtWX <- crossprod(X, X * w)
    adj <- if (firth) { h <- rowSums((X %*% solve(XtWX)) * X) * w; h * (0.5 - mu) } else 0
    z <- eta + (y - mu + adj) / w
    b <- tryCatch(solve(XtWX, crossprod(X, w * z)), error = function(e) NULL); if (is.null(b)) return(NULL)
    eta <- drop(X %*% b); mu <- pmin(pmax(stats::plogis(eta), 1e-12), 1 - 1e-12)
    ll <- sum(y * log(mu) + (1 - y) * log(1 - mu)); w <- mu * (1 - mu)
    pl <- ll + if (firth) 0.5 * as.numeric(determinant(crossprod(X, X * w), logarithm = TRUE)$modulus) else 0
    if (abs(pl - pl_old) < 1e-9 * (abs(pl) + 1)) break
    pl_old <- pl
  }
  w <- mu * (1 - mu)
  list(b = drop(b), mu = mu, pl = pl, cov = solve(crossprod(X, X * w)), disp = sum((y - mu)^2 / w) / (length(y) - ncol(X)))
}
one_sided <- function(p, b) ifelse(b > 0, p, 1)
X1 <- cbind(1, sig, ln); X0 <- cbind(1, ln)
res <- do.call(rbind, lapply(names(members), function(t) {
  y <- as.numeric(seq_len(n) %in% members[[t]])
  f1 <- irls(X1, y); f0 <- irls(X0, y); g1 <- irls(X1, y, TRUE); g0 <- irls(X0, y, TRUE)
  if (is.null(f1) || is.null(f0) || is.null(g1) || is.null(g0)) return(NULL)
  b <- f1$b[2]; se1 <- sqrt(f1$cov[2, 2])
  k <- sum(call[y == 1])
  data.frame(term = t, size = sum(y), calls_in_term = k, coef = signif(b, 4), dispersion = signif(f1$disp, 4),
    quasi_wald = signif(one_sided(2 * stats::pt(-abs(b / (se1 * sqrt(f1$disp))), n - 3), b), 4),
    binom_wald = signif(one_sided(2 * stats::pnorm(-abs(b / se1)), b), 4),
    binom_lrt = signif(one_sided(stats::pchisq(max(0, 2 * (f1$pl - f0$pl)), 1, lower.tail = FALSE) / 2, b), 4),
    firth_lrt = signif(one_sided(stats::pchisq(max(0, 2 * (g1$pl - g0$pl)), 1, lower.tail = FALSE) / 2, g1$b[2]), 4),
    fisher = if (stat == "call") signif(stats::phyper(k - 1, sum(call), n - sum(call), sum(y), lower.tail = FALSE), 4) else NA)
}))
write.table(res, a[4], sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("%s: %d terms; BH discoveries quasi_wald %d, binom_wald %d, binom_lrt %d, firth_lrt %d, fisher %s; median dispersion %.3f\n",
  basename(a[2]), nrow(res), sum(p.adjust(res$quasi_wald, "BH") <= 0.05), sum(p.adjust(res$binom_wald, "BH") <= 0.05),
  sum(p.adjust(res$binom_lrt, "BH") <= 0.05), sum(p.adjust(res$firth_lrt, "BH") <= 0.05),
  if (stat == "call") sum(p.adjust(res$fisher, "BH") <= 0.05) else "-", stats::median(res$dispersion)))
