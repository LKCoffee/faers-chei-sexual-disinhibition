# -*- coding: utf-8 -*-
"""DEDUP-ONLY diagnostic (Python arm).
Reproduces the arm's DEMO dedup over all 47 zips and dumps per-caseid survivor
(pid, fda, year, q). DEMO-only -> light. Faithful: imports the arm's own
helpers (list_zips / scan_demo_quarter), so read+dedup are byte-identical to
focus_chei_lean.py. No DRUG/REAC/INDI read."""
import os, sys, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import focus_chei_lean as F
F.check_inputs()               # same explanatory exit as the pipeline if the data are absent

best = {}                      # best[caseid] = (fda_int, pid_int, year, q, age, sex)
zips = F.list_zips()
print("zips: %d" % len(zips), flush=True)
for i, fn in enumerate(zips, 1):
    n = F.scan_demo_quarter(os.path.join(F.FAERS_RAW, fn), best)
    print("  [%2d/%d] %-26s rows=%-9d survivors=%d" % (i, len(zips), fn, n, len(best)), flush=True)

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "dedup_py.csv")
with open(out, "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f)
    w.writerow(["caseid", "pid", "fda", "year", "q"])
    for cid, v in best.items():
        w.writerow([cid, v[1], v[0], v[2], v[3]])      # pid_int, fda_int, year, q
print("WROTE %s  (%d caseids)" % (out, len(best)), flush=True)
