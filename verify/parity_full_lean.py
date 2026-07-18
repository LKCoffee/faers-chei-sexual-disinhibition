# -*- coding: utf-8 -*-
"""Full-scale double-blind parity check: Python lean vs R lean (all 47 zips).
Compares all_ror_tests.csv row-by-row. Reports cell-exact matches, significance
verdict flips, and max BH-FDR q divergence. Stdlib only."""
import csv, json, math, sys

import os
_ROOT = os.environ.get("FAERS_REPO_ROOT",
                       os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PY = os.path.join(_ROOT, "results", "python", "all_ror_tests.csv")
R  = os.path.join(_ROOT, "results", "R", "all_ror_tests.csv")

KEY = ("comparator", "exposure", "vs", "family", "window", "stratum")
CELL = ("a", "b", "c", "d")                       # exact integer match required
STAT = ("ror", "ci_lo", "ci_hi", "p")             # near-exact float (independent calc)
ADJ  = ("p_bh_fdr",)                              # BH cascade: tolerate float-order noise
VERD = "significant_fdr05"

def load(path):
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    d = {}
    for row in rows:
        d[tuple(row.get(k, "") for k in KEY)] = row
    return rows, d

def fnum(s):
    s = (s or "").strip()
    if s == "":
        return None
    try:
        return float(s)
    except ValueError:
        return None

py_rows, py = load(PY)
r_rows, rd = load(R)

report = {
    "n_rows_python": len(py_rows),
    "n_rows_r": len(r_rows),
    "keys_only_in_python": [],
    "keys_only_in_r": [],
    "cell_mismatches": [],          # a/b/c/d differ -> HARD FAIL
    "stat_mismatches": [],          # ror/ci/p differ beyond tol -> investigate
    "verdict_flips": [],            # significance disagreement -> HARD FAIL
    "max_q_abs_diff": 0.0,
    "max_q_rel_diff": 0.0,
    "max_q_diff_row": None,
    "max_stat_rel_diff": 0.0,
    "n_compared": 0,
}

for k in py:
    if k not in rd:
        report["keys_only_in_python"].append(k)
for k in rd:
    if k not in py:
        report["keys_only_in_r"].append(k)

STAT_TOL = 1e-6   # relative tol for independently-computed ROR/CI/p

for k, prow in py.items():
    rrow = rd.get(k)
    if rrow is None:
        continue
    report["n_compared"] += 1
    # cells: exact
    for c in CELL:
        if (prow.get(c, "").strip()) != (rrow.get(c, "").strip()):
            report["cell_mismatches"].append({"key": k, "col": c, "py": prow.get(c), "r": rrow.get(c)})
    # stats: relative tol
    for c in STAT:
        pv, rv = fnum(prow.get(c)), fnum(rrow.get(c))
        if pv is None and rv is None:
            continue
        if pv is None or rv is None:
            report["stat_mismatches"].append({"key": k, "col": c, "py": prow.get(c), "r": rrow.get(c)})
            continue
        denom = max(abs(pv), abs(rv), 1e-300)
        rel = abs(pv - rv) / denom
        report["max_stat_rel_diff"] = max(report["max_stat_rel_diff"], rel)
        if rel > STAT_TOL and abs(pv - rv) > 1e-9:
            report["stat_mismatches"].append({"key": k, "col": c, "py": pv, "r": rv, "rel": rel})
    # BH q: track divergence (not a fail, cascade float-order)
    for c in ADJ:
        pv, rv = fnum(prow.get(c)), fnum(rrow.get(c))
        if pv is not None and rv is not None:
            ad = abs(pv - rv)
            rl = ad / max(abs(pv), abs(rv), 1e-300)
            if ad > report["max_q_abs_diff"]:
                report["max_q_abs_diff"] = ad
                report["max_q_diff_row"] = {"key": k, "py": pv, "r": rv, "abs": ad, "rel": rl}
            report["max_q_rel_diff"] = max(report["max_q_rel_diff"], rl)
    # verdict flip
    if (prow.get(VERD, "").strip()) != (rrow.get(VERD, "").strip()):
        report["verdict_flips"].append({"key": k, "py": prow.get(VERD), "r": rrow.get(VERD)})

hard_fail = bool(report["cell_mismatches"] or report["verdict_flips"]
                 or report["keys_only_in_python"] or report["keys_only_in_r"])
report["VERDICT"] = "HARD_FAIL" if hard_fail else (
    "PASS_EXACT" if not report["stat_mismatches"] else "PASS_WITH_STAT_NOTE")

out = os.path.join(_ROOT, "results", "parity_full_lean.json")
with open(out, "w", encoding="utf-8") as f:
    json.dump(report, f, ensure_ascii=False, indent=2)

print("VERDICT:", report["VERDICT"])
print("rows  py=%d  r=%d  compared=%d" % (report["n_rows_python"], report["n_rows_r"], report["n_compared"]))
print("keys only py:", len(report["keys_only_in_python"]), " only r:", len(report["keys_only_in_r"]))
print("CELL mismatches (a/b/c/d):", len(report["cell_mismatches"]))
print("STAT mismatches (ror/ci/p >1e-6 rel):", len(report["stat_mismatches"]))
print("VERDICT flips (significant_fdr05):", len(report["verdict_flips"]))
print("max stat rel diff:", report["max_stat_rel_diff"])
print("max BH-q abs diff:", report["max_q_abs_diff"], " rel:", report["max_q_rel_diff"])
print("max-q row:", report["max_q_diff_row"])
if report["stat_mismatches"][:5]:
    print("first stat mismatches:", report["stat_mismatches"][:5])
