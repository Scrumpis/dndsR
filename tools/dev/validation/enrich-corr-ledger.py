#!/usr/bin/env python3
"""The state of every designed run of the enrichment-correction study. Expected runs come from the design
enumeration itself (enrich-corr-design.py), never from what was launched or what files exist.
  python3 -I enrich-corr-ledger.py <study root> <preflight dir> <out prefix> [--runs-c runs-C]
  python3 -I enrich-corr-ledger.py --file <terms_seed.tsv> <exact|estimator>     exit 0 only if complete
States per run: complete; complete_empty (every method no_positive: a legitimate result); incomplete (a file
lacks a required row or the go_default result); legacy (complete rows, but written by the earlier code:
recompute from its labels); failed (labels or a failure record, no result); not_run;
non_evaluable (the generator cannot make the cell; outputs, if any, are excluded and counted).
<prefix>_ledger.tsv has one row per cell; <prefix>_open.tsv lists every run that is not finished.
Exit status 0 only if every evaluable designed run is complete or complete_empty."""
import sys, os, csv, glob, subprocess, tempfile, collections
METHODS = ["fisher", "pb_floor", "pb_floor05", "pb_floor20", "pb_gam", "pb_rich", "pb_len", "goglm", "cmh_10x10", "goseq_len", "goseq_both"]
STATUSES = {"ok", "no_positive", "method_unavailable"}

def file_state(path, kind):
    need = {(fam, t, m) for fam in ("GO", "IPR", "CUSTOM") for t in (["1"] if kind == "exact" else ["1", "q0.9", "q0.95"]) for m in METHODS + (["oracle"] if kind == "exact" else [])}
    try:
        with open(path) as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
    except OSError:
        return "incomplete", 0
    if rows and "status" not in rows[0]:
        # Written before results carried a status. All family rows present: "legacy" (to be recomputed with the
        # current code from its saved labels); any missing (a universe with no positive wrote nothing): incomplete.
        present = {(r["family"], r["threshold"], r["method"]) for r in rows if r.get("term") == "(family)"}
        return ("incomplete" if need - present else "legacy"), 0
    have = {}
    for r in rows:
        if r.get("term") == "(family)" and r.get("status") in STATUSES:
            have[(r["family"], r["threshold"], r["method"])] = r["status"]
    if need - set(have) or (rows and any(len([v for v in r.values() if v is None]) for r in rows)):
        return "incomplete", 0
    unavailable = sum(have[k] == "method_unavailable" for k in need)
    return ("complete_empty" if all(have[k] == "no_positive" for k in need) else "complete"), unavailable

if __name__ == "__main__":
    if sys.argv[1] == "--file":
        sys.exit(0 if file_state(sys.argv[2], sys.argv[3])[0].startswith("complete") else 1)
    root, preflight, prefix = sys.argv[1:4]
    runs_c = sys.argv[sys.argv.index("--runs-c") + 1] if "--runs-c" in sys.argv else "runs-C"
    here = os.path.dirname(os.path.abspath(__file__))
    tmp = tempfile.mkdtemp()
    subprocess.run([sys.executable, "-I", f"{here}/enrich-corr-design.py", root, preflight, f"{tmp}/d"], check=True, capture_output=True)
    cells = list(csv.DictReader(open(f"{tmp}/d_cells.tsv"), delimiter="\t"))
    out, open_runs = [], []
    total = collections.Counter()
    for c in cells:
        d = f"{root}/{'runs-D' if c['phase'] == 'D' else runs_c}/{c['pair']}/{c['kind']}-{c['scenario']}-{c['rate']}-div{c['div']}"
        failed_seeds = set()
        if os.path.exists(f"{d}/failures.tsv"):
            failed_seeds = {l.rstrip("\n").split("\t")[3] for l in open(f"{d}/failures.tsv")}
        n = collections.Counter()
        for seed in range(int(c["first_seed"]), int(c["first_seed"]) + int(c["designed"])):
            terms = f"{d}/terms_{seed}.tsv"
            if c["evaluable"] != "1":
                state = "non_evaluable"; n["excluded_outputs_present"] += os.path.exists(terms)
            elif os.path.exists(terms):
                state, un = file_state(terms, c["kind"])
                n["method_unavailable_rows"] += un
                if state.startswith("complete") and seed % 5 == 0 and not os.path.exists(f"{d}/godef_{seed}.tsv"): state = "incomplete"
            elif str(seed) in failed_seeds or os.path.exists(f"{d}/labels_{seed}.tsv.gz"):
                state = "failed"
            else:
                state = "not_run"
            n[state] += 1
            if state in ("legacy", "incomplete", "failed", "not_run"): open_runs.append((c["phase"], c["pair"], os.path.basename(d), seed, state))
        row = {k: c[k] for k in ("phase", "pair", "kind", "scenario", "rate", "div", "type", "designed", "evaluable", "reason", "first_seed")}
        for k in ("complete", "complete_empty", "legacy", "incomplete", "failed", "not_run", "non_evaluable", "excluded_outputs_present", "method_unavailable_rows"):
            row[k] = n[k]; total[(c["phase"], k)] += n[k]
        total[(c["phase"], "designed")] += int(c["designed"])
        out.append(row)
    with open(f"{prefix}_ledger.tsv", "w") as o:
        w = csv.DictWriter(o, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(out)
    with open(f"{prefix}_open.tsv", "w") as o:
        o.write("phase\tpair\tcell\tseed\tstate\n")
        for r in open_runs: o.write("\t".join(map(str, r)) + "\n")
    for k in sorted(total): print(*k, total[k])
    print("OPEN", len(open_runs))
    sys.exit(0 if not open_runs else 1)
