#!/usr/bin/env python3
"""Independent reimplementation of the conditional count test cb_len (enrichment paper, preparatory check).

Shares no code with enrich-paper-methods.R: its own natural cubic spline basis (Hastie, Tibshirani &
Friedman's truncated-power form, knots at the minimum, the 1/3 and 2/3 quantiles (R's type 7) and the
maximum of log length, so the same column space as R's ns(x, 3) with an intercept), its own IRLS for the
weighted quasibinomial fit with offset log(N/S), the same moment estimate of the beta-binomial rho, and the
projected variance of each term's score computed by explicitly residualizing the term indicator (R uses a
closed-form expansion). InterPro family only. Compares its one-sided p-values with R's full_<seed>.tsv.gz.
  python3 enrich-paper-cb-refit.py <dnds_annot.tsv> <labels.tsv.gz> <full_<seed>.tsv.gz>
numpy only; the normal tail is math.erfc.
"""
import csv, gzip, math, sys
import numpy as np

annot, labels, full = sys.argv[1:4]
csv.field_size_limit(10**9)
ann = {}
with open(annot, newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        ann.setdefault(r["query_id"], r)
rows = []
with gzip.open(labels, "rt") as f:
    lines = [l for l in f if not l.startswith("#")]
for r in csv.DictReader(lines, delimiter="\t"):
    a = ann.get(r["query_id"])
    if a is None:
        continue
    def num(x):
        try:
            return float(x)
        except ValueError:
            return float("nan")
    dnds, ds, qlen = num(r["dNdS"]), num(r["dS"]), num(a["q_len"])
    cc, ss, sd, nd = num(r["codons_compared"]), num(r["syn_sites"]), num(r["syn_diff"]), num(r["nonsyn_diff"])
    N, S, D = 3 * cc - ss, ss, sd + nd
    if not (math.isfinite(dnds) and dnds < 10 and math.isfinite(ds) and ds > 0 and qlen > 0 and math.isfinite(D) and N > 0 and S > 0):
        continue
    terms = sorted({t for t in (a.get("q_ipr") or "").replace(",", ";").replace("|", ";").split(";") if t and t != "NA"})
    if terms:
        rows.append((math.log(qlen), N, S, nd, D, terms))
n = len(rows)
ln = np.array([r[0] for r in rows]); N = np.array([r[1] for r in rows]); S = np.array([r[2] for r in rows])
Nd = np.array([r[3] for r in rows]); D = np.array([r[4] for r in rows])

def quantile7(x, p):
    xs = np.sort(x); h = (len(xs) - 1) * p; lo = int(math.floor(h))
    return xs[lo] + (h - lo) * (xs[min(lo + 1, len(xs) - 1)] - xs[lo])
knots = [ln.min(), quantile7(ln, 1 / 3), quantile7(ln, 2 / 3), ln.max()]
def dk(x, k):
    K = len(knots)
    return (np.maximum(x - knots[k], 0) ** 3 - np.maximum(x - knots[K - 1], 0) ** 3) / (knots[K - 1] - knots[k])
X = np.column_stack([np.ones(n), ln, dk(ln, 0) - dk(ln, 2), dk(ln, 1) - dk(ln, 2)])

inf = D > 0; off = np.log(N / S); prop = np.where(inf, Nd / np.maximum(D, 1e-9), 0.0)
beta = np.zeros(X.shape[1]); mu = np.full(n, 0.5)
mu[inf] = (D[inf] * prop[inf] + 0.5) / (D[inf] + 1)
eta = np.log(mu / (1 - mu)); first = True; dev_old = np.inf
for it in range(100):
    w = D * mu * (1 - mu); z = eta - off + np.where(w > 0, (D * prop - D * mu) / np.where(w > 0, w, 1), 0)
    Xi, wi, zi = X[inf], w[inf], z[inf]
    beta = np.linalg.solve(Xi.T @ (Xi * wi[:, None]), Xi.T @ (wi * zi))
    eta = X @ beta + off; mu = 1 / (1 + np.exp(-eta))
    with np.errstate(divide="ignore", invalid="ignore"):
        dev = 2 * np.sum(D[inf] * (np.where(prop[inf] > 0, prop[inf] * np.log(prop[inf] / mu[inf]), 0) + np.where(prop[inf] < 1, (1 - prop[inf]) * np.log((1 - prop[inf]) / (1 - mu[inf])), 0)))
    if abs(dev - dev_old) / (abs(dev) + 0.1) < 1e-10:
        break
    dev_old = dev
pr = mu; bv = D * pr * (1 - pr)
sel = inf & (D > 1)
rho = max(0.0, float(np.sum((Nd[sel] - D[sel] * pr[sel]) ** 2 / np.maximum(bv[sel], 1e-12) - 1) / np.sum(D[sel] - 1)))
s = bv * (1 + (D - 1) * rho); r = Nd - D * pr
A = X.T @ (X * bv[:, None]); Ainv = np.linalg.inv(A)

members = {}
for i, row in enumerate(rows):
    for t in row[5]:
        members.setdefault(t, []).append(i)
ours = {}
for t, idx in members.items():
    if len(idx) < 10:
        continue
    m = np.zeros(n); m[idx] = 1
    c = m - X @ (Ainv @ (X.T @ (bv * m)))              # the term indicator, residualized against the nuisance fit
    U = float(m @ r); v = float(np.sum(s * c * c))
    ours[t] = 0.5 * math.erfc(U / math.sqrt(2 * v)) if v > 0 else float("nan")

theirs = {}
with gzip.open(full, "rt") as f:
    for r2 in csv.DictReader(f, delimiter="\t"):
        if r2["family"] == "IPR":
            theirs[r2["term"]] = float(r2["cb_len"]) if r2["cb_len"] not in ("NA", "") else float("nan")
common = [t for t in ours if t in theirs and math.isfinite(ours[t]) and math.isfinite(theirs[t])]
diff = max(abs(ours[t] - theirs[t]) for t in common)
lrel = max(abs(math.log10(max(ours[t], 1e-300)) - math.log10(max(theirs[t], 1e-300))) for t in common)
print(f"terms: python {len(ours)}, R {len(theirs)}, compared {len(common)}; rho {rho:.5f}; "
      f"max |p difference| {diff:.3g}; max |log10 p difference| {lrel:.3g}")
