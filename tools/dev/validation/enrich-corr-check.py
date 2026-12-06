#!/usr/bin/env python3
"""Completeness of every result file of the enrichment-correction study.
  python3 -I enrich-corr-check.py <runs dir> [--move]
A terms_<seed>.tsv is complete when every expected method has its "(family)" row for each family and
threshold. Files written before 2026-11-28 have no status column; a missing row there is incomplete.
With --move, incomplete files are renamed *.incomplete (labels kept), so they are recomputed."""
import sys, glob, os, csv, collections
runs, move = sys.argv[1], "--move" in sys.argv
METHODS = {"fisher", "pb_floor", "pb_floor05", "pb_floor20", "pb_gam", "pb_rich", "pb_len", "goglm", "cmh_10x10", "goseq_len", "goseq_both"}
tot = collections.Counter(); bad = []
for f in glob.glob(f"{runs}/*/*/terms_*.tsv"):
    cell = f.split("/")[-2]; pair = f.split("/")[-3]
    exact = cell.startswith("exact-")
    methods = METHODS | ({"oracle"} if exact else set())
    thr = {"1"} if exact else {"1", "q0.9", "q0.95"}
    with open(f) as fh:
        have = {(r["family"], r["threshold"], r["method"]) for r in csv.DictReader(fh, delimiter="\t") if r["term"] == "(family)"}
    need = {(fam, t, m) for fam in ("GO", "IPR", "CUSTOM") for t in thr for m in methods}
    tot[pair] += 1
    if need - have: bad.append(f); tot[pair + " incomplete"] += 1
for k in sorted(tot): print(k, tot[k])
if move:
    for f in bad: os.rename(f, f + ".incomplete")
    print("moved", len(bad))
