#!/usr/bin/env python3
"""The whole designed enrichment-correction study, cell by cell: which runs exist, which cannot be generated,
which remain, their seeds, launch blocks, and cost from measured times
(docs/dev/enrichment-correction-study.md, "Reconciliation").
  python3 -I enrich-corr-design.py <study root> <preflight dir> <out prefix>
Writes <prefix>_cells.tsv, <prefix>_blocks-D.tsv, <prefix>_blocks-C.tsv (runs still missing; pairs whose table
is not built get no blocks), and <prefix>_cost.tsv. Fixed rules:
  pairs: development AtAl, AtBr (every cell), AtCr, SlSt (main nulls); confirmation GmPv, SbSi, PpMd (every
  cell) and the polyploid sensitivity GmPv-restricted (every cell, the same seeds as GmPv);
  runs per cell: development 200 null, 100 mixed; confirmation 300 null, 150 mixed;
  evaluable: an exact-label cell must pass enrich-corr-preflight.R (estimator cells always can be generated);
  seeds: development as recorded (AtAl's block file; cells added later 1,100,000 + 1,000 x position);
  confirmation 2,000,000 + 1,000 x position of the cell in the sorted list of all cells."""
import sys, csv, os, glob, collections
csv.field_size_limit(10**8)
root, preflight, prefix = sys.argv[1], sys.argv[2], sys.argv[3]
EST = "1,q0.9,q0.95"
RATES = ("obs", "0.05", "0.10")
null_exact = ["N0", "N1_0.5", "N1_1", "N1_2", "N1x", "N1r", "N1c", "TL", "NOISY", "LENNOISE"]
mix_exact = [f"{b}_{f}" for b in ("N0s", "N1s", "N1sds") for f in ("0.02", "0.05", "0.2")]
null_est = [("long", "1"), ("bylen", "1"), ("bylen", "0.5"), ("bylen", "2"), ("tlds", "1"), ("ng86_bylen", "1")]
mix_est = [(s, "1") for s in ("spike_0.02_3", "spike_0.05_3", "spike_0.2_3", "spikeds_0.02_3", "spikeds_0.05_3", "spikeds_0.2_3")]
CELLS = ([("exact", s, r, "1", True) for s in null_exact for r in RATES] + [("exact", s, r, "1", False) for s in mix_exact for r in RATES]
         + [("estimator", s, EST, d, True) for s, d in null_est] + [("estimator", s, EST, d, False) for s, d in mix_est])
MAIN = {c for c in CELLS if c[4] and ((c[0] == "exact" and c[1] in ("N0", "N1_0.5", "N1_1", "N1_2", "N1x", "N1r", "N1c"))
                                      or (c[0] == "estimator" and c[1] in ("long", "bylen")))}
PAIRS = [("D", "AtAl", "every"), ("D", "AtBr", "every"), ("D", "AtCr", "main"), ("D", "SlSt", "main"),
         ("C", "GmPv", "every"), ("C", "SbSi", "every"), ("C", "PpMd", "every"), ("C", "GmPv-restricted", "every")]
NRUN = {("D", True): 200, ("D", False): 100, ("C", True): 300, ("C", False): 150}
PER_BLOCK = {"exact": 25, "estimator": 10}

base = list(csv.DictReader(open(f"{root}/blocksD-AtAl.tsv"), delimiter="\t"))
first_d = {}
for r in base:
    k = (r["kind"], r["scenario"], r["rate"], r["div"]); first_d[k] = min(first_d.get(k, 10**9), int(r["first"]))
NEW = ([("exact", s, "0.10", "1") for s in mix_exact] + [("estimator", s, EST, "1") for s in ("spike_0.02_3", "spikeds_0.02_3", "spikeds_0.2_3")]
       + [("exact", "LENNOISE", rt, "1") for rt in RATES] + [("estimator", "ng86_bylen", EST, "1")])
for i, k in enumerate(NEW):
    assert k not in first_d, k
    first_d[k] = 1_100_000 + 1000 * i
first_c = {c[:4]: 2_000_000 + 1000 * i for i, c in enumerate(sorted(CELLS))}
assert all(c[:4] in first_d for c in CELLS), [c for c in CELLS if c[:4] not in first_d]

evaluable = {}
for f in glob.glob(f"{preflight}/*.tsv"):
    for r in csv.DictReader(open(f), delimiter="\t"):
        evaluable[(r["pair"], r["scenario"], r["rate"])] = (r["evaluable"] == "TRUE", r["reason"])

def annot(p):
    if p == "AtAl": return base[0]["annot"]
    return f"{root}/pairs/{p}/{p}/{p}_dnds_annot.tsv"
def cds(p):
    return base[0]["cds"] if p == "AtAl" else f"{root}/pairs/{p}/{p}/q_CDS.fasta"

# measured seconds per run (labels + methods); a pair without a measurement is scaled from AtAl by genes
secs = collections.defaultdict(list)
for f in glob.glob(f"{root}/runs*/*/*/timing.tsv"):
    pair = f.split("/")[-3]
    for l in open(f):
        x = l.rstrip("\n").split("\t"); secs[(pair, x[1])].append(int(x[4]) + int(x[5]))
if os.path.exists(f"{root}/runs-timing/verified.tsv"):
    for l in open(f"{root}/runs-timing/verified.tsv"):
        p, kind, s = l.rstrip("\n").split("\t"); secs[(p, kind)].append(int(s))
def genes(p):
    if not os.path.exists(annot(p)): return None
    with open(annot(p)) as f:
        i = f.readline().rstrip("\n").split("\t").index("query_id")
        return len({l.split("\t")[i] for l in f})
G = {p: genes(p) for _, p, _ in PAIRS}
largest = max(v for v in G.values() if v)
G["GmPv"] = G["GmPv"] or 25000                 # not yet built: reciprocal best hits cannot exceed Phaseolus genes (stated assumption)
G["GmPv-restricted"] = G["GmPv-restricted"] or G["GmPv"]
mean = lambda v: sum(v) / len(v)
def sec(p, kind):
    if secs[(p, kind)]: return mean(secs[(p, kind)]), "measured"
    return mean(secs[("AtAl", kind)]) * G[p] / G["AtAl"], "scaled"
NEW_CODE = 1.10                                   # full term tables and family rows added since the timings (assumption)
GODEF_ATAL = 44.0                                 # measured, one threshold

rows, blocks, cost = [], {"D": [], "C": []}, collections.defaultdict(float)
for phase, pair, scope in PAIRS:
    built = os.path.exists(annot(pair))
    for c in CELLS:
        kind, sc, rate, div, is_null = c
        if scope == "main" and c not in MAIN: continue
        n = NRUN[(phase, is_null)]
        ok, why = (True, "")
        if kind == "exact":
            key = (pair, sc, rate)                       # the restricted table needs its own preflight
            if key in evaluable: ok, why = evaluable[key]
            elif built: ok, why = False, "NO PREFLIGHT"
            else: why = "preflight pending (pair not built)"
        first = (first_d if phase == "D" else first_c)[c[:4]]
        cell = f"{root}/runs-D/{pair}/{kind}-{sc}-{rate}-div{div}" if phase == "D" else f"{root}/runs-C/{pair}/{kind}-{sc}-{rate}-div{div}"
        seeds = range(first, first + n)
        missing = [s for s in seeds if not os.path.exists(f"{cell}/terms_{s}.tsv")] if ok else []
        godef = [s for s in seeds if s % 5 == 0 and not os.path.exists(f"{cell}/godef_{s}.tsv")] if ok else []
        rows.append(dict(phase=phase, pair=pair, kind=kind, scenario=sc, rate=rate, div=div, type="null" if is_null else "mixed",
                         designed=n, evaluable=int(ok), reason=why, first_seed=first, missing_methods=len(missing), missing_go_default=len(godef)))
        if not ok: continue
        s, how = sec(pair, kind)
        cost[(phase, pair, "methods")] += len(missing) * s * NEW_CODE / 3600
        cost[(phase, pair, "go_default")] += len(godef) * GODEF_ATAL * (G[pair] / G["AtAl"]) * (1 if kind == "exact" else 3) / 3600
        todo = sorted(set(missing) | set(godef))
        run = []
        for x in todo + [None]:
            if run and (x is None or x != run[-1] + 1 or len(run) == PER_BLOCK[kind]):
                if built: blocks[phase].append(dict(pair=pair, annot=annot(pair), cds=cds(pair), custom=f"{root}/custom/{pair.replace('-restricted', '')}.tsv",
                                                    kind=kind, scenario=sc, rate=rate, div=div, first=run[0], runs=len(run)))
                run = []
            if x is not None: run.append(x)
for p in "DC":
    seen = collections.defaultdict(set)
    for b in blocks[p]:
        for s in range(b["first"], b["first"] + b["runs"]):
            assert s not in seen[b["pair"]], (b["pair"], s); seen[b["pair"]].add(s)

def write(path, data, cols):
    with open(path, "w") as o:
        w = csv.DictWriter(o, fieldnames=cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(data)
write(f"{prefix}_cells.tsv", rows, list(rows[0]))
for p in "DC":
    write(f"{prefix}_blocks-{p}.tsv", blocks[p], "pair annot cds custom kind scenario rate div first runs".split())
out = [dict(phase=k[0], pair=k[1], item=k[2], core_h=round(v, 1), timing="; ".join(f"{x}:{sec(k[1], x)[1]}" for x in ("exact", "estimator"))) for k, v in sorted(cost.items())]
write(f"{prefix}_cost.tsv", out, ["phase", "pair", "item", "core_h", "timing"])
tot = collections.Counter()
for r in rows:
    tot[(r["phase"], "designed")] += r["designed"]; tot[(r["phase"], "not evaluable")] += r["designed"] * (1 - r["evaluable"]); tot[(r["phase"], "to run")] += r["missing_methods"]
for k in sorted(tot): print(*k, tot[k])
for phase in "DC":
    for item in ("methods", "go_default"):
        print(phase, item, "core-hours", round(sum(v for k, v in cost.items() if k[0] == phase and k[2] == item)))
print("blocks D", len(blocks["D"]), "blocks C (built pairs only)", len(blocks["C"]), "cells per pair", len(CELLS), "main", len(MAIN))
