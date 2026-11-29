#!/usr/bin/env python3
"""Only a validated, sealed, unchanged run is accepted; every way of being unfinished is caught."""
import os, sys, gzip, json, shutil, tempfile, importlib.util
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("l", os.path.join(here, "enrich-corr-ledger.py")); l = importlib.util.module_from_spec(spec); spec.loader.exec_module(l)
base = tempfile.mkdtemp()
inputs = {k: os.path.join(base, k) for k in ("annot", "custom", "go_ancestors")}
for p in inputs.values(): open(p, "w").write("x\n")
cols = "kind family threshold method term n_tested universe positive diag_p cut size term_positive expected raw_p p_adj status".split()
def run_dir(kind, scenario, status="ok", seed=10, godef=True, full=True, hit=True):
    d = tempfile.mkdtemp(dir=base)
    with gzip.open(f"{d}/labels_{seed}.tsv.gz", "wt") as f:
        spiked = "IPR1,IPR2" if "s_" in scenario else ""
        f.write((f"# kind=exact scenario={scenario} rate=0.1" if kind == "exact" else f"# scenario={scenario} seed=1 kappa=2") + f" seed={seed} spiked_terms={spiked} null_shifted_terms=\nquery_id\tdNdS\n" + "g\t0.5\n" * 1200)
    rows = []
    for fam in ("GO", "IPR", "CUSTOM"):
        for t in l.thresholds(kind):
            for m in l.METHODS + (["oracle"] if kind == "exact" else []):
                r = dict.fromkeys(cols, "NA"); r.update(kind=kind, family=fam, threshold=t, method=m, term="(family)", status=status); rows.append(r)
    if hit: r = dict(rows[0]); r.update(term="IPR1", status="ok"); rows.append(r)
    open(f"{d}/terms_{seed}.tsv", "w").write("\t".join(cols) + "\n" + "".join("\t".join(r[c] for c in cols) + "\n" for r in rows))
    if full: gzip.open(f"{d}/full_{seed}.tsv.gz", "wt").write("family\n")
    if godef: open(f"{d}/godef_{seed}.tsv", "w").write("threshold\tmethod\tterm\tstatus\n" + "".join(f"{t}\tgo_default\t(family)\tok\n" for t in l.thresholds(kind)))
    return d
def state(d, kind, scenario, seal=False, seed=10): return l.verify(d, seed, kind, scenario, inputs, seal_now=seal)[0]
for kind, sc in (("exact", "N0"), ("estimator", "bylen"), ("exact", "N0s_0.05")):
    d = run_dir(kind, sc)
    assert state(d, kind, sc) == "unsealed"
    assert state(d, kind, sc, seal=True) == "accepted" and state(d, kind, sc) == "accepted"
    # truncation at a line boundary: the lost significant term changes the checksum
    t = open(f"{d}/terms_10.tsv").read().split("\n"); open(f"{d}/terms_10.tsv", "w").write("\n".join(t[:-2]) + "\n")
    assert state(d, kind, sc) == "invalid", state(d, kind, sc)
    d = run_dir(kind, sc); state(d, kind, sc, seal=True)
    open(inputs["annot"], "a").write("changed\n"); assert state(d, kind, sc) == "stale"; open(inputs["annot"], "w").write("x\n")
    assert state(run_dir(kind, sc, status="method_unavailable"), kind, sc, seal=True) == "method_failed"
    assert state(run_dir(kind, sc, status="weird"), kind, sc, seal=True) == "invalid"
    assert state(run_dir(kind, sc, godef=False), kind, sc, seal=True) == "invalid"                      # comparator missing
    assert state(run_dir(kind, sc, godef=False, seed=11), kind, sc, seal=True, seed=11) == "accepted"   # not required for seed 11
    assert state(run_dir(kind, sc, full=False), kind, sc, seal=True) == "invalid"
    assert state(run_dir(kind, sc, status="no_positive", full=False, hit=False), kind, sc, seal=True) == "accepted_empty"
    assert state(run_dir(kind, sc), kind, "N1_1" if sc != "N1_1" else "N0", seal=True) == "invalid"    # labels for another cell
d = run_dir("estimator", "bylen"); open(f"{d}/godef_10.tsv", "w").write("threshold\tmethod\tterm\tstatus\nq0.9\tgo_default\t(family)\tok\n")
assert state(d, "estimator", "bylen", seal=True) == "invalid"                                         # comparator lacks thresholds
d = run_dir("exact", "N0"); t = open(f"{d}/terms_10.tsv").read().split("\n"); open(f"{d}/terms_10.tsv", "w").write("\n".join(t[:2] + t[1:]))
assert state(d, "exact", "N0", seal=True) == "invalid"                                                # a repeated family row
d = run_dir("exact", "N0s_0.05"); gzip.open(f"{d}/labels_10.tsv.gz", "wt").write("# kind=exact scenario=N0s_0.05 spiked_terms=\nquery_id\n")
assert state(d, "exact", "N0s_0.05", seal=True) == "invalid"                                          # planted metadata or labels replaced
d = run_dir("exact", "N0"); state(d, "exact", "N0", seal=True)
s = json.load(open(f"{d}/terms_10.seal.json")); s["code"] = "0" * 64; json.dump(s, open(f"{d}/terms_10.seal.json", "w"))
assert state(d, "exact", "N0") == "stale"                                                             # made by other code
d = run_dir("exact", "N0"); assert state(d, "exact", "N0") == "unsealed"
legacy = run_dir("exact", "N0"); t = open(f"{legacy}/terms_10.tsv").read().replace("\tstatus\n", "\n", 1); open(f"{legacy}/terms_10.tsv", "w").write(t)
assert state(legacy, "exact", "N0") == "legacy"
print("ledger tests passed")
