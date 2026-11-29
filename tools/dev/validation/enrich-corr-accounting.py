#!/usr/bin/env python3
"""Run accounting for the enrichment-correction study (docs/dev/enrichment-correction-study.md):
designed, completed, launched and remaining runs and core-hours, by phase, pair and cell type.
  python3 -I enrich-corr-accounting.py <study root> <out prefix>
The designed cells are written out below from the design text. Two readings, because the text does not
enumerate every planted cell: "built" = the cell types in the AtAl block file; "full" = those plus the
planted cells the text describes and the block file lacks (FULL_ONLY). Seconds per run are measured
(runs*/<pair>/*/timing.tsv, label seconds + method seconds); where a pair has no measurement of a kind,
AtAl's value scaled by the ratio of gene counts is used and marked "scaled"."""
import sys, csv, glob, os, collections
csv.field_size_limit(10**8)
root, prefix = sys.argv[1], sys.argv[2]
RATES3, RATES2 = ("obs", "0.05", "0.10"), ("obs", "0.05")
EX_NULL = ["N0", "N1_0.5", "N1_1", "N1_2", "N1x", "N1r", "N1c", "TL", "NOISY"]
EX_MAIN = ["N0", "N1_0.5", "N1_1", "N1_2", "N1x", "N1r", "N1c"]
EX_MIX = [f"{b}_{f}" for b in ("N0s", "N1s", "N1sds") for f in ("0.02", "0.05", "0.2")]
EST_NULL = [("long", "1"), ("bylen", "1"), ("bylen", "0.5"), ("bylen", "2"), ("tlds", "1")]
EST_MAIN = [("long", "1"), ("bylen", "1"), ("bylen", "0.5"), ("bylen", "2")]
EST_MIX = [("spike_0.05_3", "1"), ("spike_0.2_3", "1"), ("spikeds_0.05_3", "1")]
FULL_ONLY_EX = [(s, "0.10") for s in EX_MIX]
FULL_ONLY_EST = [("spike_0.02_3", "1"), ("spikeds_0.02_3", "1"), ("spikeds_0.2_3", "1")]

def cells(scope, reading):
    """(kind, scenario, rate, div, is_null) for one pair."""
    out = []
    if scope == "main":
        return [("exact", s, r, "1", True) for s in EX_MAIN for r in RATES3] + [("estimator", s, "3thr", d, True) for s, d in EST_MAIN]
    out += [("exact", s, r, "1", True) for s in EX_NULL for r in RATES3]
    out += [("exact", s, r, "1", False) for s in EX_MIX for r in RATES2]
    out += [("estimator", s, "3thr", d, True) for s, d in EST_NULL]
    out += [("estimator", s, "3thr", d, False) for s, d in EST_MIX]
    if reading == "full":
        out += [("exact", s, r, "1", False) for s, r in FULL_ONLY_EX] + [("estimator", s, "3thr", d, False) for s, d in FULL_ONLY_EST]
    return out

PHASES = {  # pair: (phase, scope, runs per null cell, runs per mixed cell)
    "AtAl": ("D", "every", 200, 100), "AtBr": ("D", "every", 200, 100), "AtCr": ("D", "main", 200, 100), "SlSt": ("D", "main", 200, 100),
    "GmPv": ("C", "every", 300, 150), "SbSi": ("C", "every", 300, 150), "PpMd": ("C", "every", 300, 150)}
TABLE = {p: f"{root}/pairs/{p}/{p}/{p}_dnds_annot.tsv" for p in PHASES}
TABLE["AtAl"] = os.path.dirname(root) + "/study-N/inputs/AtAl_dnds_annot.tsv"

def genes(p):
    if not os.path.exists(TABLE[p]): return None
    with open(TABLE[p]) as f:
        head = f.readline().rstrip("\n").split("\t"); i = head.index("query_id")
        return len({l.split("\t")[i] for l in f})

def cell_of(path):  # runs-*/<pair>/<kind>-<scenario>-<rate>-div<div>/
    pair, cell = path.split("/")[-3], path.split("/")[-2]
    kind, rest = cell.split("-", 1)
    body, div = rest.rsplit("-div", 1)
    scenario, rate = body.split("-", 1)
    return pair, kind, scenario, "3thr" if kind == "estimator" else rate, div

done = collections.Counter(); secs = collections.defaultdict(list)
# Only runs that produced a result count (a failed run ends early). Timing pilots' results are deleted
# unread after their times are copied to runs-timing/verified.tsv (pair, kind, seconds).
for f in glob.glob(f"{root}/runs*/*/*/timing.tsv"):
    pair, d = f.split("/")[-3], os.path.dirname(f)
    for l in open(f):
        x = l.rstrip("\n").split("\t")
        if os.path.exists(f"{d}/terms_{x[3]}.tsv"): secs[(pair, x[1])].append(int(x[4]) + int(x[5]))
if os.path.exists(f"{root}/runs-timing/verified.tsv"):
    for l in open(f"{root}/runs-timing/verified.tsv"):
        pair, kind, s_ = l.rstrip("\n").split("\t"); secs[(pair, kind)].append(int(s_))
for f in glob.glob(f"{root}/runs-D/*/*/terms_*.tsv"):
    done[cell_of(f)] += 1
launched = collections.Counter()
for b in ("blocksD-AtAl.tsv", "blocksD-others-null.tsv"):
    for r in csv.DictReader(open(f"{root}/{b}"), delimiter="\t"):
        k = (r["pair"], r["kind"], r["scenario"], "3thr" if r["kind"] == "estimator" else r["rate"], r["div"]); launched[k] += int(r["runs"])

ng = {p: genes(p) for p in PHASES}
known_genes = [v for v in ng.values() if v]
def sec(pair, kind):
    if secs[(pair, kind)]: return sum(secs[(pair, kind)]) / len(secs[(pair, kind)]), "measured", len(secs[(pair, kind)])
    base = sum(secs[("AtAl", kind)]) / len(secs[("AtAl", kind)])
    g = ng[pair] or max(known_genes)
    return base * g / ng["AtAl"], "scaled", 0

rows = []
for reading in ("built", "full"):
    for pair, (phase, scope, n0, n1) in PHASES.items():
        for kind in ("exact", "estimator"):
            cs = [c for c in cells(scope, reading) if c[0] == kind]
            designed = sum(n0 if c[4] else n1 for c in cs)
            key = lambda c: (pair, c[0], c[1], c[2], c[3])
            completed = sum(min(done[key(c)], n0 if c[4] else n1) for c in cs)
            pending = sum(max(min(launched[key(c)], n0 if c[4] else n1) - done[key(c)], 0) for c in cs)
            s, how, n = sec(pair, kind)
            rows.append(dict(reading=reading, phase=phase, pair=pair, kind=kind, cells=len(cs), designed=designed, completed=completed,
                             launched_pending=pending, remaining=designed - completed - pending, sec_per_run=round(s), timing=how, timing_runs=n,
                             genes=ng[pair] or "", core_h_designed=round(designed * s / 3600), core_h_completed=round(completed * s / 3600),
                             core_h_pending=round(pending * s / 3600), core_h_remaining=round((designed - completed - pending) * s / 3600)))
with open(f"{prefix}_cells.tsv", "w") as o:
    w = csv.DictWriter(o, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
tot = collections.defaultdict(collections.Counter)
for r in rows:
    for k in ("designed", "completed", "launched_pending", "remaining", "core_h_designed", "core_h_completed", "core_h_pending", "core_h_remaining"):
        tot[(r["reading"], r["phase"])][k] += r[k]; tot[(r["reading"], "all")][k] += r[k]
for k, v in sorted(tot.items()): print(k, dict(v))
print("files to be written (labels + terms per remaining run):", {rd: 2 * (tot[(rd, "all")]["remaining"] + tot[(rd, "all")]["launched_pending"]) for rd in ("built", "full")})
