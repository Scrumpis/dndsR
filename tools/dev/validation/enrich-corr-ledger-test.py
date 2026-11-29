#!/usr/bin/env python3
"""An incomplete, truncated, legacy or failed result must never count as complete."""
import os, sys, tempfile, importlib.util
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("l", os.path.join(here, "enrich-corr-ledger.py")); l = importlib.util.module_from_spec(spec); spec.loader.exec_module(l)
d = tempfile.mkdtemp()
cols = "kind family threshold method term n_tested universe positive diag_p cut size term_positive expected raw_p p_adj status".split()
def rows(kind, status="ok", status_col=True):
    out = []
    for fam in ("GO", "IPR", "CUSTOM"):
        for t in (["1"] if kind == "exact" else ["1", "q0.9", "q0.95"]):
            for m in l.METHODS + (["oracle"] if kind == "exact" else []):
                r = dict.fromkeys(cols, "NA"); r.update(family=fam, threshold=t, method=m, term="(family)", status=status); out.append(r)
    return out
def write(name, rs, drop_status=False, truncate=0):
    c = [x for x in cols if not (drop_status and x == "status")]
    text = "\t".join(c) + "\n" + "".join("\t".join(str(r[x]) for x in c) + "\n" for r in rs)
    p = os.path.join(d, name); open(p, "w").write(text[:len(text) - truncate]); return p
for kind in ("exact", "estimator"):
    full = rows(kind)
    assert l.file_state(write("a", full), kind)[0] == "complete"
    assert l.file_state(write("b", rows(kind, "no_positive")), kind)[0] == "complete_empty"
    assert l.file_state(write("c", full[:-1]), kind)[0] == "incomplete"                  # one method missing
    assert l.file_state(write("d", [r for r in full if r["family"] != "IPR"]), kind)[0] == "incomplete"
    assert l.file_state(write("e", full, truncate=len("ok\n") + 3), kind)[0] == "incomplete"   # cut mid-row
    assert l.file_state(write("f", rows(kind, "")), kind)[0] == "incomplete"             # unknown status
    assert l.file_state(write("g", full, drop_status=True), kind)[0] == "legacy"
    assert l.file_state(write("h", full[:-1], drop_status=True), kind)[0] == "incomplete"
    assert l.file_state(write("i", []), kind)[0] == "incomplete"
    assert l.file_state(os.path.join(d, "absent"), kind)[0] == "incomplete"
    r = rows(kind); r[0]["status"] = "method_unavailable"; assert l.file_state(write("j", r), kind) == ("complete", 1)
assert l.file_state(write("k", rows("exact")), "estimator")[0] == "incomplete"           # thresholds missing
for n in ("a", "g"):
    import subprocess
    rc = subprocess.run([sys.executable, "-I", os.path.join(here, "enrich-corr-ledger.py"), "--file", write(n, rows("exact"), drop_status=(n == "g")), "exact"]).returncode
    assert rc == (0 if n == "a" else 1), (n, rc)
print("ledger tests passed")
