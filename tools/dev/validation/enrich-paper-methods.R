# Enrichment methods paper, pilot (docs/dev/enrichment-paper-pilot.md): every candidate method on one
# genome simulated by sim-genome.R with DNDSR_SIM_COUNTS=1. Pilot code: for feasibility and cost, not for
# calibration claims.
#   Rscript enrich-paper-methods.R <dnds_annot.tsv> <go_ancestors.tsv> <labels.tsv.gz> <out.tsv> [query CDS FASTA]
# Development changes after the pilot (2026-12-04, enrichment-paper-checks.md; the pilot ran at 5c4d1ae):
#   - score tests: a term covering more than half the universe is scored by its complement (the same
#     statistic up to sign when the model has an intercept), avoiding the cancellation that left large GO
#     terms without a variance; a variance that is still not positive leaves the term untested (NA).
#   - cb_kap: as cb_len, with sites from the gene's own codons weighted by transition/transversion ratio
#     EP_KAPPA (default 2, the simulator's) instead of Nei-Gojobori's unweighted sites (needs the CDS FASTA).
#   - soft_cond (the one redesign of the uncertainty-aware arm): q = posterior P(omega > 1) per gene as in
#     soft, but its null mean and variance are computed exactly from the conditional count model
#     (beta-binomial for Nd given Nd + Sd, rounded), so the score is conditioned on each gene's information.
#   - EP_SKIP_GOGLM=1 leaves GOglm out (checks that do not need it).
# Families: GO BP, MF, CC (ancestors propagated, one BH family across the three, as go_enrichment) and
# InterPro; terms with at least 10 genes in the family's universe (genes with a term of the family).
# Methods, by class (design section 4):
#   call-based, naive     fisher (one-sided hypergeometric; = term_enrichment, ipr_enrichment)
#   call-based, adjusted  pb_floor (= covariate_enrichment); cmh_10x10 (length x dS deciles);
#                         matched (length x dS quintiles x annotation-richness terciles, 75 strata);
#                         goglm_len, goglm_ds (GOglm as published, enrich-paper-goglm.R, checked against goglm())
#   count-based           cb_len: Nd given Nd + Sd is binomial with p = omega N / (omega N + S) when
#                         substitutions are Poisson, whatever the divergence; a logistic model of Nd/(Nd+Sd)
#                         with offset log(N/S) and ns(log length, 3), beta-binomial overdispersion, one-sided
#                         score test of the term. cb_lenD adds ns(log(Nd + Sd), 3).
#                         nb_sd: Nd negative binomial, log link, offset log N, ns(log(Sd + 0.5), 3) and
#                         ns(log length, 3): the design's "condition on the observed synonymous count".
#   uncertainty-aware     soft: per gene q = P(omega > 1) from the binomial above with a Jeffreys prior on p
#                         (posterior P(p > N/(N+S))); term score of q against a linear model in ns(log length, 3)
#                         and ns(log(Nd + Sd + 1), 3), with variance from a model of the squared residuals.
#   reference             oracle_call: Fisher's test on the true call (true omega > 1), no estimation noise.
# Every score test is the efficient score with the nuisance model's estimation accounted for, read
# against the normal distribution; the term sums here run over all a term's substitutions, not over few
# calls, but small terms in sparse regimes may still be poorly approximated (the pilot looks for this).
# Output: one row per family, method and term with BH p_adj <= 0.05, plus a "(family)" row per family and
# method (n_tested, status, seconds); a full table of raw p-values beside it (full_<seed>.tsv.gz).
suppressMessages({ library(splines); library(Matrix) })
a <- commandArgs(TRUE); annot <- a[1]; ancestors <- a[2]; labels <- a[3]; out <- a[4]; cds_file <- if (length(a) >= 5) a[5] else ""
skip_goglm <- Sys.getenv("EP_SKIP_GOGLM") == "1"; kappa <- as.numeric(Sys.getenv("EP_KAPPA", "2"))

d <- read.table(annot, sep = "\t", header = TRUE, quote = "", comment.char = "", stringsAsFactors = FALSE)
d <- d[!duplicated(d$query_id), c("query_id", "q_len", "q_go", "q_ipr")]
s <- read.table(gzfile(labels), sep = "\t", header = TRUE, quote = "", comment.char = "#", stringsAsFactors = FALSE)
if (is.null(s$nonsyn_diff)) stop("labels lack counts: simulate with DNDSR_SIM_COUNTS=1")
d <- cbind(d[match(s$query_id, d$query_id), c("q_len", "q_go", "q_ipr")], s)
d <- d[!is.na(d$q_len), ]
d$S <- d$syn_sites; d$N <- 3 * d$codons_compared - d$syn_sites; d$Sd <- d$syn_diff; d$Nd <- d$nonsyn_diff; d$D <- d$Sd + d$Nd
if (nzchar(cds_file)) {   # kappa-weighted synonymous and nonsynonymous sites of each gene's own codons (the simulated ancestor)
  bases <- c("T", "C", "A", "G"); cod <- as.vector(outer(outer(bases, bases, paste0), bases, paste0)); cod <- cod[order(match(substr(cod, 1, 1), bases), match(substr(cod, 2, 2), bases), match(substr(cod, 3, 3), bases))]
  gc <- setNames(strsplit("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", "")[[1]], cod)
  ts <- function(x, y) paste(sort(c(x, y)), collapse = "") %in% c("AG", "CT")
  syn_frac <- vapply(cod, function(c0) { if (gc[[c0]] == "*") return(NA_real_); w <- 0; sy <- 0
    for (k in 1:3) for (b in setdiff(bases, substr(c0, k, k))) { c1 <- c0; substr(c1, k, k) <- b; if (gc[[c1]] == "*") next
      wt <- if (ts(substr(c0, k, k), b)) kappa else 1; w <- w + wt; if (gc[[c1]] == gc[[c0]]) sy <- sy + wt }
    3 * sy / w }, 0)
  fa <- Biostrings::readDNAStringSet(cds_file); names(fa) <- sub(" .*", "", names(fa)); sq <- toupper(as.character(fa[intersect(s$query_id, names(fa))]))
  sk <- vapply(sq, function(x) { cs <- substring(x, seq(1, nchar(x) - 2L, 3L), seq(3L, nchar(x), 3L)); v <- syn_frac[cs]; v <- v[!is.na(v)]; c(sum(v), 3 * length(v) - sum(v)) }, numeric(2))
  d$S_k <- sk[1, match(d$query_id, colnames(sk))]; d$N_k <- sk[2, match(d$query_id, colnames(sk))]
}
keep <- is.finite(d$dNdS) & d$dNdS < 10 & is.finite(d$dS) & d$dS > 0 & d$q_len > 0 & is.finite(d$D) & d$N > 0 & d$S > 0
d <- d[keep, ]
if (nzchar(cds_file)) d <- d[is.finite(d$N_k) & d$S_k > 0 & d$N_k > 0, ]

split_terms <- function(x) lapply(strsplit(ifelse(is.na(x), "", x), "[;,|]"), function(t) unique(t[nzchar(t) & t != "NA"]))
anc <- read.table(ancestors, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
direct <- split_terms(d$q_go); ipr <- split_terms(d$q_ipr); richness <- lengths(direct) + lengths(ipr)
go_terms <- lapply(c(BP = "BP", MF = "MF", CC = "CC"), function(o) { up <- split(anc$ancestor[anc$ontology == o], anc$term[anc$ontology == o])
  lapply(direct, function(t) unique(unlist(up[t], use.names = FALSE))) })

pb_tail <- function(p, k) { if (k <= 0L) return(1); if (k > length(p)) return(0)
  f <- c(1, numeric(k)); for (q in p) { top <- f[k + 1L] + f[k] * q; f[-1L] <- f[-1L] * (1 - q) + f[-(k + 1L)] * q; f[1L] <- f[1L] * (1 - q); f[k + 1L] <- top }
  min(1, f[k + 1L]) }
ntile <- function(x, k) cut(rank(x, ties.method = "first"), k, labels = FALSE)
stratified <- function(y, idx, bins) {
  obs <- sum(y[idx]); if (obs == 0L) return(1)
  sn <- table(bins); sk <- tapply(y, bins, sum); m <- table(bins[idx]); tail <- c(1, numeric(obs))
  for (st in names(m)[m > 0L]) {
    lo <- max(0L, m[[st]] + sk[[st]] - sn[[st]]); hi <- min(m[[st]], sk[[st]]); if (hi == 0L) next
    h <- stats::dhyper(lo:hi, sk[[st]], sn[[st]] - sk[[st]], m[[st]]); new <- numeric(obs + 1L)
    for (v in seq_along(h)) { j <- pmin(seq_len(obs + 1L) - 1L + (lo + v - 1L), obs) + 1L; add <- tail * h[v]; for (u in seq_along(j)) new[j[u]] <- new[j[u]] + add[u] }
    tail <- new }
  min(1, tail[obs + 1L]) }
# GOglm as published, by a lean IRLS equal to glm.fit's (quasibinomial Wald t-test of column 2, signed).
goglm_p <- function(X, y) {
  mu <- (y + 0.5) / 2; eta <- stats::qlogis(mu); dev_old <- Inf
  for (it in 1:50) {
    w <- mu * (1 - mu); z <- eta + (y - mu) / w
    XtW <- t(X * w); b <- tryCatch(solve(XtW %*% X, XtW %*% z), error = function(e) NULL); if (is.null(b)) return(NA_real_)
    eta <- drop(X %*% b); mu <- stats::plogis(eta)
    dev <- -2 * sum(ifelse(y == 1, log(mu), log(1 - mu)))
    if (abs(dev - dev_old) / (abs(dev) + 0.1) < 1e-8) break
    dev_old <- dev
  }
  w <- mu * (1 - mu); n <- length(y); disp <- sum((y - mu)^2 / w) / (n - ncol(X))
  se <- sqrt(disp * solve(t(X * w) %*% X)[2, 2]); p <- 2 * stats::pt(-abs(b[2] / se), n - ncol(X))
  if (b[2] > 0) p else 1
}
# Efficient score per term: U = M'(a r), nuisance model linearized (dmu: d mu / d eta, s: a^2 Var(r)).
score_terms <- function(M, X, r, dmu, s, a = rep(1, length(r))) {
  big <- Matrix::colSums(M) > nrow(M) / 2; sgn <- ifelse(big, -1, 1)
  if (any(big)) M[, big] <- 1 - M[, big]                               # complement: same statistic, opposite sign (X has an intercept)
  B <- crossprod(X, X * (a * dmu)); H <- X %*% solve(B)
  G <- as.matrix(crossprod(X * (a * dmu), M))                         # p x terms
  U <- sgn * drop(as.matrix(crossprod(M, a * r)))
  v <- drop(as.matrix(crossprod(M, s))) - 2 * rowSums(as.matrix(crossprod(M, H * s)) * t(G)) + colSums(G * (crossprod(H, H * s) %*% G))
  ok <- is.finite(v) & v > 1e-10 * drop(as.matrix(crossprod(M, s)))
  out <- rep(NA_real_, length(U)); out[ok] <- stats::pnorm(U[ok] / sqrt(v[ok]), lower.tail = FALSE); out
}

methods <- c("fisher", "pb_floor", "cmh_10x10", "matched", if (!skip_goglm) c("goglm_len", "goglm_ds"), "cb_len", if (nzchar(cds_file)) "cb_kap", "cb_lenD", "nb_sd", "soft", "soft_cond", "oracle_call")
test_family <- function(terms) {
  has <- lengths(terms) > 0L; g <- d[has, ]; terms <- terms[has]
  y <- g$dNdS > 1; yt <- g$true_omega > 1; ln <- log(g$q_len); lds <- log(g$dS); N <- nrow(g); K <- sum(y)
  members <- split(rep(seq_along(terms), lengths(terms)), unlist(terms, use.names = FALSE)); members <- members[lengths(members) >= 10L]
  if (!length(members)) return(NULL)
  M <- sparseMatrix(i = unlist(members), j = rep(seq_along(members), lengths(members)), x = 1, dims = c(N, length(members)))
  p <- matrix(NA_real_, length(members), length(methods), dimnames = list(names(members), methods)); secs <- setNames(numeric(length(methods)), methods)
  timed <- function(m, expr) { t0 <- proc.time()[["elapsed"]]; v <- tryCatch(expr, error = function(e) rep(NA_real_, length(members))); secs[[m]] <<- proc.time()[["elapsed"]] - t0; p[, m] <<- v }
  k_obs <- vapply(members, function(i) sum(y[i]), 0L)
  timed("fisher", stats::phyper(k_obs - 1L, K, N - K, lengths(members), lower.tail = FALSE))
  timed("oracle_call", { Kt <- sum(yt); kt <- vapply(members, function(i) sum(yt[i]), 0L); stats::phyper(kt - 1L, Kt, N - Kt, lengths(members), lower.tail = FALSE) })
  timed("pb_floor", { pf <- pmax(stats::fitted(suppressWarnings(stats::glm(y ~ ns(ln, 3) + ns(lds, 3), family = stats::binomial()))), 0.1 * K / N)
    vapply(seq_along(members), function(j) pb_tail(pf[members[[j]]], k_obs[[j]]), 0) })
  timed("cmh_10x10", { bins <- interaction(ntile(ln, 10), ntile(lds, 10), drop = TRUE); vapply(members, function(i) stratified(y, i, bins), 0) })
  timed("matched", { bins <- interaction(ntile(ln, 5), ntile(lds, 5), ntile(richness[has], 3), drop = TRUE); vapply(members, function(i) stratified(y, i, bins), 0) })
  if (!skip_goglm) timed("goglm_len", { X <- cbind(1, as.numeric(y), ln); vapply(members, function(i) goglm_p(X, as.numeric(seq_len(N) %in% i)), 0) })
  if (!skip_goglm) timed("goglm_ds", { X <- cbind(1, as.numeric(y), ln, lds); vapply(members, function(i) goglm_p(X, as.numeric(seq_len(N) %in% i)), 0) })
  inf <- g$D > 0                                                        # genes without substitutions carry no information here
  cb_fit <- function(extra, sites = "ng86") {
    X <- if (extra) stats::model.matrix(~ ns(ln, 3) + ns(log(g$D + 1), 3)) else stats::model.matrix(~ ns(ln, 3))
    off <- if (sites == "kappa") log(g$N_k / g$S_k) else log(g$N / g$S); prop <- ifelse(inf, g$Nd / pmax(g$D, 1e-9), 0)
    fit <- suppressWarnings(stats::glm.fit(X[inf, ], prop[inf], weights = g$D[inf], offset = off[inf], family = stats::quasibinomial()))
    pr <- stats::plogis(drop(X %*% fit$coefficients) + off); bv <- g$D * pr * (1 - pr)
    e <- ((g$Nd - g$D * pr)^2 / pmax(bv, 1e-12) - 1)[inf & g$D > 1]; rho <- max(0, sum(e) / sum((g$D - 1)[inf & g$D > 1]))
    list(X = X, pr = pr, bv = bv, rho = rho)
  }
  cb <- function(extra, sites = "ng86") { f <- cb_fit(extra, sites)
    score_terms(M, f$X, g$Nd - g$D * f$pr, dmu = f$bv, s = f$bv * (1 + (g$D - 1) * f$rho)) }
  timed("cb_len", cb(FALSE)); timed("cb_lenD", cb(TRUE))
  if (nzchar(cds_file)) timed("cb_kap", cb(FALSE, "kappa"))
  timed("soft_cond", {
    # q(x, D) = P(p > p0 | x of D nonsynonymous, Jeffreys prior); its null moments under the fitted beta-binomial
    f <- cb_fit(FALSE); p0 <- g$N / (g$N + g$S); Dr <- round(g$D); xr <- pmin(round(g$Nd), Dr)
    q <- 1 - stats::pbeta(p0, xr + 0.5, Dr - xr + 0.5)
    m0 <- v0 <- numeric(N)
    for (i in which(Dr > 0)) { x <- 0:Dr[i]; qq <- 1 - stats::pbeta(p0[i], x + 0.5, Dr[i] - x + 0.5)
      rho <- f$rho; pr <- f$pr[i]
      w <- if (rho > 0 && Dr[i] > 1) { a1 <- pr * (1 - rho) / rho; b1 <- (1 - pr) * (1 - rho) / rho; exp(lchoose(Dr[i], x) + lbeta(x + a1, Dr[i] - x + b1) - lbeta(a1, b1)) } else stats::dbinom(x, Dr[i], pr)
      w <- w / sum(w); m0[i] <- sum(w * qq); v0[i] <- sum(w * qq^2) - m0[i]^2 }
    # null moments are exact given the fitted model, so no projection: U = sum (q - m0), Var = sum v0
    U <- drop(as.matrix(crossprod(M, q - m0))); V <- drop(as.matrix(crossprod(M, pmax(v0, 0))))
    ifelse(V > 0, stats::pnorm(U / sqrt(V), lower.tail = FALSE), NA_real_)
  })
  timed("nb_sd", {
    X <- stats::model.matrix(~ ns(log(g$Sd + 0.5), 3) + ns(ln, 3)); off <- log(g$N)
    fit <- suppressWarnings(MASS::glm.nb(g$Nd ~ X - 1 + offset(off))); mu <- stats::fitted(fit); th <- fit$theta
    score_terms(M, X, g$Nd - mu, dmu = mu, s = (mu + mu^2 / th) / (1 + mu / th)^2, a = 1 / (1 + mu / th))
  })
  timed("soft", {
    q <- 1 - stats::pbeta(g$N / (g$N + g$S), g$Nd + 0.5, g$Sd + 0.5)
    X <- stats::model.matrix(~ ns(ln, 3) + ns(log(g$D + 1), 3)); fit <- stats::lm.fit(X, q); r <- fit$residuals
    v <- pmax(stats::lm.fit(X, r^2)$fitted.values, 1e-8)
    score_terms(M, X, r, dmu = rep(1, N), s = v)
  })
  list(p = p, secs = secs, size = lengths(members), k = k_obs, universe = N, positive = K)
}

head_line <- readLines(gzfile(labels), n = 1L)
truth <- function(key) { v <- sub(paste0("^.*", key, "=([^ ]*).*$"), "\\1", head_line); if (identical(v, head_line) || !nzchar(v)) character() else strsplit(v, ",")[[1]] }
spiked <- truth("spiked_terms"); halved <- truth("halved_terms")
fams <- list(GO = go_terms, IPR = list(ipr))
rows <- list(); full <- list()
for (fn in names(fams)) {
  parts <- Filter(Negate(is.null), lapply(fams[[fn]], test_family))
  if (!length(parts)) next
  p <- do.call(rbind, lapply(parts, `[[`, "p")); secs <- Reduce(`+`, lapply(parts, `[[`, "secs"))
  size <- unlist(lapply(parts, `[[`, "size")); k <- unlist(lapply(parts, `[[`, "k"))
  full[[fn]] <- data.frame(family = fn, term = rownames(p), size = size, k = k, signif(p, 6), row.names = NULL, check.names = FALSE)
  for (m in methods) {
    ok <- !is.na(p[, m]); q <- rep(NA_real_, nrow(p)); q[ok] <- stats::p.adjust(p[ok, m], "BH"); hit <- which(q <= 0.05)
    status <- if (all(!ok)) "method_unavailable" else if (any(!ok)) "partly_unavailable" else "ok"
    rows[[length(rows) + 1L]] <- data.frame(family = fn, method = m, term = "(family)", n_tested = sum(ok), seconds = round(secs[[m]], 2),
      universe = paste(vapply(parts, `[[`, 1, "universe"), collapse = ","), positive = paste(vapply(parts, `[[`, 1, "positive"), collapse = ","),
      truth = NA, p_adj = NA, status = status)
    if (length(hit)) rows[[length(rows) + 1L]] <- data.frame(family = fn, method = m, term = rownames(p)[hit], n_tested = NA, seconds = NA, universe = NA, positive = NA,
      truth = ifelse(rownames(p)[hit] %in% spiked, "planted", ifelse(rownames(p)[hit] %in% halved, "halved_null", "null")), p_adj = signif(q[hit], 4), status = "ok")
  }
}
con <- gzfile(sub("terms_([0-9]+)\\.tsv(\\.tmp)?$", "full_\\1.tsv.gz", out), "w"); write.table(do.call(rbind, full), con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)
write.table(do.call(rbind, rows), out, sep = "\t", quote = FALSE, row.names = FALSE)
