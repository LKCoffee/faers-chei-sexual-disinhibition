#!/usr/bin/env python3
# parity_check.py - compares the Python and R result sets cell by cell (R = reference)
# Run from the repository root:  python3 verify/parity_check.py
import csv, sys, os
_ROOT = os.environ.get("FAERS_REPO_ROOT",
                       os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PY = os.path.join(_ROOT, "results", "python", "all_ror_tests.csv")
R  = os.path.join(_ROOT, "results", "R",      "all_ror_tests.csv")
KEY  = ("comparator","exposure","vs","family","window","stratum")
CELL = ("a","b","c","d")
def load(p):
    with open(p, encoding="utf-8-sig", newline="") as fh:
        return {tuple((row[c] or "").strip() for c in KEY): {c:(row[c] or "").strip() for c in CELL}
                for row in csv.DictReader(fh)}
py, r = load(PY), load(R)
only_py, only_r = set(py)-set(r), set(r)-set(py)
for k in sorted(only_py): print("[KEY only Python]", k)
for k in sorted(only_r):  print("[KEY only R]", k)
mismatch = 0
for k in sorted(set(py)&set(r)):
    for c in CELL:
        if py[k][c] != r[k][c]:
            mismatch += 1; print(f"[CELL DIFF] {k} {c}: py={py[k][c]} R={r[k][c]}")
gk = ("C1","donepezil","memantine","sexual","all","all"); g = py.get(gk)
gate_ok = g is not None and (g["a"],g["b"],g["c"],g["d"])==("65","32417","6","15432")
print(f"[GATE] C1 sexual all = {(g['a'],g['b'],g['c'],g['d']) if g else '?'} expect (65,32417,6,15432) -> {'OK' if gate_ok else 'FAIL'}")
ok = mismatch==0 and not only_py and not only_r and gate_ok
print(f"\n=== CELL mismatch = {mismatch} (must be 0) ===")
print("Python == R : exact match" if ok else ">>> PARITY FAIL - must not be reported as passing <<<")
sys.exit(0 if ok else 1)
