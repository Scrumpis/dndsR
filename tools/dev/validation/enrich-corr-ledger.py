#!/usr/bin/env python3
"""The state of every designed run of the enrichment-correction study, from a seal per run.
Expected runs come from the design enumeration (enrich-corr-design.py), never from what exists.

A run is accepted only if its seal (terms_<seed>.seal.json, written by --seal after the run) exists and still
matches: checksums of its labels, result, full table and go_default comparator; the hash of the harness code
and of the inputs; and every artifact passes its content checks. Nothing else counts as finished.
  python3 -I enrich-corr-ledger.py <study root> <preflight dir> <out prefix> [--runs-c runs-C]
      writes <prefix>_ledger.tsv (per cell), <prefix>_open.tsv and <prefix>_blocks-{D,C}.tsv (every run to redo);
      exit 0 only if every designed run is accepted or excluded by a recorded preflight decision.
  python3 -I enrich-corr-ledger.py --seal <cell dir> <seed> <kind> <scenario> <annot> <custom> <go_ancestors>
      validates one run and writes its seal; exit 1 (no seal) if anything is wrong.
States: accepted, accepted_empty (no positive anywhere: a legitimate result), method_failed, invalid (a content
check fails), stale (code or inputs changed since the seal), legacy (written before seals), unsealed, failed,
not_run, preflight_missing (blocks completion), non_evaluable (preflight says the generator cannot make it)."""
import sys, os, csv, gzip, json, hashlib, subprocess, tempfile, collections
HERE = os.path.dirname(os.path.abspath(__file__))
METHODS = ["fisher", "pb_floor", "pb_floor05", "pb_floor20", "pb_gam", "pb_rich", "pb_len", "goglm", "cmh_10x10", "goseq_len", "goseq_both"]
CODE = ["enrich-corr-labels.R", "enrich-corr-methods.R", "enrich-corr-godefault.R", "enrich-corr-goseq.R", "sim-genome.R", "codon-model.R"]

def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()
def code_hash():
    return hashlib.sha256("".join(sha(os.path.join(HERE, c)) for c in CODE).encode()).hexdigest()
def thresholds(kind): return ["1"] if kind == "exact" else ["1", "q0.9", "q0.95"]

def check_labels(path, kind, scenario):
    try:
        with gzip.open(path, "rt") as f:
            head = f.readline(); cols = f.readline().rstrip("\n").split("\t"); n = sum(1 for _ in f)
    except (OSError, EOFError):
        return "labels unreadable"
    # Exact labels say kind=exact; estimator labels (sim-genome.R) carry no kind field.
    if (kind == "exact") != ("kind=exact" in head) or f"scenario={scenario} " not in head + " ": return "labels made for another cell"
    if n < 1000 or "query_id" not in cols: return "labels too short"
    import re
    m = re.search(r"(?:^|\s)spiked_terms=(\S*)", head)
    spiked = m.group(1) if m else ""
    planted = any(t in scenario for t in ("s_", "sds_", "spike"))
    if planted != bool(spiked): return "planted metadata does not match the scenario"
    return None

def check_terms(path, kind):
    try:
        rows = list(csv.DictReader(open(path), delimiter="\t"))
    except OSError:
        return "result unreadable", None
    if not rows or "status" not in rows[0]: return "result without status column", None
    fam = collections.Counter((r["family"], r["threshold"], r["method"]) for r in rows if r["term"] == "(family)")
    need = {(f, t, m) for f in ("GO", "IPR", "CUSTOM") for t in thresholds(kind) for m in METHODS + (["oracle"] if kind == "exact" else [])}
    if set(fam) != need or any(v != 1 for v in fam.values()): return "family rows missing, extra or repeated", None
    status = {k: r["status"] for r in rows if r["term"] == "(family)" for k in [(r["family"], r["threshold"], r["method"])]}
    if any(s not in ("ok", "no_positive", "method_unavailable") for s in status.values()): return "unknown status", None
    if any(None in r.values() or len(r) != len(rows[0]) for r in rows): return "ragged rows", None
    return None, status

def check_godef(path, kind):
    try:
        rows = list(csv.DictReader(open(path), delimiter="\t"))
    except OSError:
        return "comparator unreadable"
    fam = collections.Counter(r["threshold"] for r in rows if r.get("term") == "(family)")
    if set(fam) != set(thresholds(kind)) or any(v != 1 for v in fam.values()): return "comparator thresholds missing or repeated"
    if any(r.get("status") not in ("ok", "no_positive") for r in rows if r.get("term") == "(family)"): return "comparator failed"
    return None

def verify(d, seed, kind, scenario, inputs, seal_now=False):
    """Returns (state, detail, seal dict or None)."""
    terms, labels, full, godef = (f"{d}/terms_{seed}.tsv", f"{d}/labels_{seed}.tsv.gz", f"{d}/full_{seed}.tsv.gz", f"{d}/godef_{seed}.tsv")
    if not os.path.exists(terms):
        return ("failed" if os.path.exists(labels) else "not_run"), "", None
    why = check_labels(labels, kind, scenario)
    if why: return "invalid", why, None
    why, status = check_terms(terms, kind)
    if why == "result without status column": return "legacy", why, None
    if why: return "invalid", why, None
    if any(s == "method_unavailable" for s in status.values()): return "method_failed", "a method failed", None
    empty = all(s == "no_positive" for s in status.values())
    if not empty and not os.path.exists(full): return "invalid", "full table missing", None
    if seed % 5 == 0:
        why = check_godef(godef, kind)
        if why: return "invalid", why, None
    files = {"labels": labels, "terms": terms}
    if os.path.exists(full): files["full"] = full
    if seed % 5 == 0: files["godef"] = godef
    now = {"files": {k: sha(v) for k, v in files.items()}, "code": code_hash(), "inputs": {k: sha(v) for k, v in inputs.items()}}
    seal_path = f"{d}/terms_{seed}.seal.json"
    if seal_now:
        json.dump(now, open(seal_path + ".tmp", "w")); os.replace(seal_path + ".tmp", seal_path)
    if not os.path.exists(seal_path): return "unsealed", "", None
    seal = json.load(open(seal_path))
    if seal["files"] != now["files"]: return "invalid", "an artifact changed after sealing", None
    if seal["code"] != now["code"] or seal["inputs"] != now["inputs"]: return "stale", "code or inputs changed", None
    return ("accepted_empty" if empty else "accepted"), "", seal

def main():
    if sys.argv[1] == "--seal":
        d, seed, kind, scenario, annot, custom, anc = sys.argv[2:9]
        state, why, _ = verify(d, int(seed), kind, scenario, {"annot": annot, "custom": custom, "go_ancestors": anc}, seal_now=True)
        if not state.startswith("accepted"):
            os.path.exists(f"{d}/terms_{seed}.seal.json") and os.unlink(f"{d}/terms_{seed}.seal.json")
            print(f"not sealed: {state} {why}", file=sys.stderr); sys.exit(1)
        return
    root, preflight, prefix = sys.argv[1:4]
    runs_c = sys.argv[sys.argv.index("--runs-c") + 1] if "--runs-c" in sys.argv else "runs-C"
    tmp = tempfile.mkdtemp()
    subprocess.run([sys.executable, "-I", f"{HERE}/enrich-corr-design.py", root, preflight, f"{tmp}/d"], check=True, capture_output=True)
    cells = list(csv.DictReader(open(f"{tmp}/d_cells.tsv"), delimiter="\t"))
    go_anc = f"{root}/inputs/go_ancestors.tsv"
    out, open_runs, blocks = [], [], {"D": [], "C": []}
    total = collections.Counter()
    for c in cells:
        pair = c["pair"]; d = f"{root}/{'runs-D' if c['phase'] == 'D' else runs_c}/{pair}/{c['kind']}-{c['scenario']}-{c['rate']}-div{c['div']}"
        annot = f"{root}/pairs/{pair}/{pair}/{pair}_dnds_annot.tsv"
        if pair == "AtAl": annot = os.path.dirname(root) + "/study-N/inputs/AtAl_dnds_annot.tsv"
        inputs = {"annot": annot, "custom": f"{root}/custom/{pair.replace('-restricted', '')}.tsv", "go_ancestors": go_anc}
        built = all(os.path.exists(v) for v in inputs.values())
        n = collections.Counter(); todo = []
        for seed in range(int(c["first_seed"]), int(c["first_seed"]) + int(c["designed"])):
            if c["reason"] in ("NO PREFLIGHT", "preflight pending (pair not built)"):
                state = "preflight_missing"
            elif c["evaluable"] != "1":
                state = "non_evaluable"
            elif not built:
                state = "not_run"
            else:
                state = verify(d, seed, c["kind"], c["scenario"], inputs)[0]
            n[state] += 1
            if state not in ("accepted", "accepted_empty", "non_evaluable"):
                open_runs.append((c["phase"], pair, os.path.basename(d), seed, state))
                if built and state != "preflight_missing": todo.append(seed)
        run = []
        per = 25 if c["kind"] == "exact" else 10
        for s in todo + [None]:
            if run and (s is None or s != run[-1] + 1 or len(run) == per):
                blocks[c["phase"]].append(dict(pair=pair, annot=inputs["annot"], cds=f"{root}/pairs/{pair}/{pair}/q_CDS.fasta", custom=inputs["custom"], kind=c["kind"],
                                               scenario=c["scenario"], rate=c["rate"], div=c["div"], first=run[0], runs=len(run))); run = []
            if s is not None: run.append(s)
        row = {k: c[k] for k in ("phase", "pair", "kind", "scenario", "rate", "div", "type", "designed", "evaluable", "reason", "first_seed")}
        for k in ("accepted", "accepted_empty", "method_failed", "invalid", "stale", "legacy", "unsealed", "failed", "not_run", "preflight_missing", "non_evaluable"):
            row[k] = n[k]; total[(c["phase"], k)] += n[k]
        total[(c["phase"], "designed")] += int(c["designed"])
        out.append(row)
    with open(f"{prefix}_ledger.tsv", "w") as o:
        w = csv.DictWriter(o, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(out)
    with open(f"{prefix}_open.tsv", "w") as o:
        o.write("phase\tpair\tcell\tseed\tstate\n")
        for r in open_runs: o.write("\t".join(map(str, r)) + "\n")
    for p in "DC":
        with open(f"{prefix}_blocks-{p}.tsv", "w") as o:
            cols = "pair annot cds custom kind scenario rate div first runs".split()
            o.write("\t".join(cols) + "\n")
            for b in blocks[p]: o.write("\t".join(str(b[k]) for k in cols) + "\n")
    for k in sorted(total): print(*k, total[k])
    print("OPEN", len(open_runs), "| to schedule D", sum(b["runs"] for b in blocks["D"]), "C", sum(b["runs"] for b in blocks["C"]))
    sys.exit(0 if not open_runs else 1)

if __name__ == "__main__":
    main()
