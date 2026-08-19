#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""compare_all_tables.py - compare EVERY result table that both implementations
produce (not only all_ror_tests.csv), plus the shared fields of run_summary.json.

This is the broad check that README.md refers to. It runs from a clean clone
without the FAERS data and without re-running either pipeline. Stdlib only.

What is compared, and how
-------------------------
Rows are matched by key (never by position; column order differs between arms).
  * integer count columns            exact string equality
  * statistics (ror, ci, p, wald, mid-p exact CI)
                                     relative difference <= 1e-6
  * p_bh_fdr                         relative difference <= 1e-6
  * flag columns (significant_fdr05, in_fdr, haldane, skipped)
                                     '' and '0' are treated as the same value
                                     (Python leaves a flag empty where R writes 0;
                                     both mean "not set")
  * c1_exact_ci.csv or_point         DOCUMENTED difference, reported not failed:
                                     Python writes the sample odds ratio (with the
                                     Haldane +0.5 correction only when a cell is
                                     zero); R writes the conditional maximum-
                                     likelihood estimate from fisher.test(), which
                                     is Inf for a zero cell. Finite values are
                                     required to agree to 1e-3 relative.
  * c1_exact_ci.csv fisher_exact_*   DOCUMENTED difference, tolerance 5e-3 relative:
                                     the two arms locate the (non-mid-p) Fisher
                                     bounds with different root finders (bisection
                                     on the NCHG tail vs fisher.test / uniroot).
                                     The mid-p columns - the ones the article
                                     reports - are held to 1e-6 like everything else.
  * rows present in R only whose comparator is SENS_noco (the co-report exclusion
    sensitivity analysis, Supplementary Table S5) are listed as R-only and are
    not a failure; any other one-sided row is a failure.
  * columns present in one arm only (R writes no p_bh_fdr / significant_fdr05
    for leave_one_pt_out.csv and negative_controls.csv, which are outside the
    FDR family) are listed and skipped.
  * run_summary.json: the shared descriptive fields (cohort sizes, quarter list,
    cluster definitions, windows, families, strata definition, exposure census,
    the two gate records, negative-control counts) must agree; nested dicts are
    compared on their shared keys. In the two 'gate' records the R arm rounds p
    and p_bh_fdr to 4 decimals (the CSVs carry full precision), so those two
    numbers are compared to 5e-5; the free-text 'note' each arm writes into
    negative_controls is not compared. The seeds
    differ (20260615 vs 20260614) and are not compared: neither arm samples
    anywhere - random.seed()/set.seed() are called and never used - so the seed
    is a run label, not an input.

Usage (from the repository root):
    python3 verify/compare_all_tables.py            # prints a report; exit 0 = PASS
    python3 verify/compare_all_tables.py --json out.json
"""
import argparse
import csv
import json
import math
import os
import sys

_ROOT = os.environ.get("FAERS_REPO_ROOT",
                       os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PY_DIR = os.path.join(_ROOT, "results", "python")
R_DIR = os.path.join(_ROOT, "results", "R")

TOL_STAT = 1e-6
TOL_ORPOINT = 1e-3     # documented estimator difference (see module docstring)
TOL_FISHER = 5e-3      # documented root-finder difference (see module docstring)

INT_COLS = {"a", "b", "c", "d",
            "donepezil", "memantine", "rivastigmine", "galantamine", "chei_class"}
FLAG_COLS = {"significant_fdr05", "in_fdr", "haldane", "skipped"}
STAT_COLS = {"ror", "ci_lo", "ci_hi", "p", "p_bh_fdr", "wald_lo", "wald_hi",
             "fisher_midp_lo", "fisher_midp_hi"}
DOC_ORPOINT = {"or_point"}
DOC_FISHER = {"fisher_exact_lo", "fisher_exact_hi"}

# key columns per file (default: the six-column disproportionality key)
DEFAULT_KEY = ("comparator", "exposure", "vs", "family", "window", "stratum")
KEYS = {
    "c1_exact_ci.csv": ("exposure", "vs", "level", "family", "window"),
    "c1_smallcell_sensitivity.csv": ("exposure", "vs", "family", "window", "scenario"),
    "leave_one_pt_out.csv": DEFAULT_KEY + ("left_out_pt",),
    "negative_controls.csv": DEFAULT_KEY + ("control_type", "control_target"),
    "per_pt_raw_counts.csv": ("pt", "family"),
}

# fields of run_summary.json that must agree between arms
SUMMARY_FIELDS = ["n_zips", "n_unique_reports", "n_cohort_reports", "n_endpoint_pts",
                  "sexual_cluster", "secondary_reward_impulse", "exposure_main",
                  "exposure_class", "comparator", "windows", "families",
                  "total_disproportionality_tests", "dedup_rule", "strata_definition",
                  "exposure_census", "c1_decisive_gate_sexual_all",
                  "c1_chei_class_gate_sexual_all", "negative_controls"]


def load(path, key):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        rdr = csv.DictReader(fh)
        rows = list(rdr)
        cols = list(rdr.fieldnames or [])
    d = {}
    for r in rows:
        k = tuple((r.get(c) or "").strip() for c in key)
        if k in d:
            sys.exit("duplicate key %r in %s" % (k, path))
        d[k] = r
    return d, cols


def fnum(s):
    s = (s or "").strip()
    if s == "":
        return None
    if s.lower() in ("inf", "infinity"):
        return math.inf
    try:
        v = float(s)
    except ValueError:
        return None
    return None if math.isnan(v) else v   # a NaN cell is reported, never silently accepted


def rel(x, y):
    if x == y:
        return 0.0
    if math.isinf(x) or math.isinf(y):
        return math.inf
    return abs(x - y) / max(abs(x), abs(y), 1e-300)


class Report:
    def __init__(self):
        self.files = {}
        self.fail = 0
        self.summary = {}

    def file(self, name):
        return self.files.setdefault(name, {
            "rows_python": 0, "rows_r": 0, "compared": 0,
            "r_only_sens_noco": 0, "cols_python_only": [], "cols_r_only": [],
            "mismatches": [], "documented": [], "max_rel": {}})


def compare_file(name, rep):
    key = KEYS.get(name, DEFAULT_KEY)
    py, pcols = load(os.path.join(PY_DIR, name), key)
    r, rcols = load(os.path.join(R_DIR, name), key)
    f = rep.file(name)
    f["rows_python"], f["rows_r"] = len(py), len(r)
    f["cols_python_only"] = [c for c in pcols if c not in rcols]
    f["cols_r_only"] = [c for c in rcols if c not in pcols]
    shared_cols = [c for c in pcols if c in rcols and c not in key]

    for k in py:
        if k not in r:
            f["mismatches"].append({"key": k, "col": "<row>", "note": "row only in Python"})
    for k in r:
        if k not in py:
            if k[0] == "SENS_noco":
                f["r_only_sens_noco"] += 1
            else:
                f["mismatches"].append({"key": k, "col": "<row>", "note": "row only in R"})

    for k in py:
        if k not in r:
            continue
        f["compared"] += 1
        prow, rrow = py[k], r[k]
        for c in shared_cols:
            pv, rv = (prow.get(c) or "").strip(), (rrow.get(c) or "").strip()
            if c in INT_COLS:
                if pv != rv:
                    f["mismatches"].append({"key": k, "col": c, "py": pv, "r": rv})
            elif c in FLAG_COLS:
                if (pv or "0") != (rv or "0"):
                    f["mismatches"].append({"key": k, "col": c, "py": pv, "r": rv})
            elif c in STAT_COLS or c in DOC_ORPOINT or c in DOC_FISHER:
                pf, rf = fnum(pv), fnum(rv)
                if pf is None and rf is None:
                    continue
                if pf is None or rf is None:
                    f["mismatches"].append({"key": k, "col": c, "py": pv, "r": rv})
                    continue
                d = rel(pf, rf)
                bucket = ("or_point" if c in DOC_ORPOINT else
                          "fisher_exact" if c in DOC_FISHER else "stat")
                if not math.isinf(d):
                    f["max_rel"][bucket] = max(f["max_rel"].get(bucket, 0.0), d)
                if c in DOC_ORPOINT:
                    if math.isinf(pf) != math.isinf(rf):
                        has_zero = any((prow.get(x) or "").strip() == "0" for x in ("a", "b", "c", "d"))
                        if has_zero:
                            f["documented"].append({"key": k, "col": c, "py": pv, "r": rv,
                                                    "note": "zero-cell point estimate: Haldane (Python) vs Inf (R)"})
                        else:
                            f["mismatches"].append({"key": k, "col": c, "py": pv, "r": rv,
                                                    "note": "Inf vs finite without a zero cell"})
                    elif d > TOL_ORPOINT:
                        f["mismatches"].append({"key": k, "col": c, "py": pv, "r": rv, "rel": d})
                    elif d > TOL_STAT:
                        f["documented"].append({"key": k, "col": c, "py": pv, "r": rv, "rel": d,
                                                "note": "sample OR (Python) vs conditional MLE (R)"})
                elif c in DOC_FISHER:
                    if d > TOL_FISHER:
                        f["mismatches"].append({"key": k, "col": c, "py": pv, "r": rv, "rel": d})
                    elif d > TOL_STAT:
                        f["documented"].append({"key": k, "col": c, "py": pv, "r": rv, "rel": d,
                                                "note": "Fisher (non-mid-p) bound, different root finder"})
                else:
                    if d > TOL_STAT:
                        f["mismatches"].append({"key": k, "col": c, "py": pv, "r": rv, "rel": d})
            else:
                # free-text columns (control_type, control_target, ...): exact
                if pv != rv:
                    f["mismatches"].append({"key": k, "col": c, "py": pv, "r": rv})
    rep.fail += len(f["mismatches"])


def deep_equal(a, b):
    """Equality for the JSON fields: numbers to 1e-9 relative, lists element-wise,
    dicts on their shared keys (a key present in one arm only is not compared;
    the one such case in the committed files is exposure_census.chei_class,
    which only the R arm records)."""
    if isinstance(a, dict) and isinstance(b, dict):
        return all(deep_equal(a[k], b[k]) for k in a if k in b)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(deep_equal(x, y) for x, y in zip(a, b))
    if isinstance(a, bool) or isinstance(b, bool):
        return a == b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return rel(float(a), float(b)) <= 1e-9
    return a == b


def gate_equal(a, b):
    """The two 'gate' records: counts, ROR, CI and the verdict must agree exactly;
    the R arm rounds p and p_bh_fdr to 4 decimals in its summary (the CSVs carry
    full precision and are compared above), so those two are compared to 5e-5."""
    for k in ("a", "b", "c", "d", "ror", "ci_lo", "ci_hi", "significant_fdr05", "in_fdr"):
        if not deep_equal(a.get(k), b.get(k)):
            return False
    for k in ("p", "p_bh_fdr"):
        if abs(float(a.get(k)) - float(b.get(k))) > 5e-5:
            return False
    return True


def compare_summary(rep):
    with open(os.path.join(PY_DIR, "run_summary.json"), encoding="utf-8-sig") as fh:
        p = json.load(fh)
    with open(os.path.join(R_DIR, "run_summary.json"), encoding="utf-8-sig") as fh:
        r = json.load(fh)
    out = {}
    for k in SUMMARY_FIELDS:
        if k not in p or k not in r:
            out[k] = "MISSING in %s" % ("Python" if k not in p else "R")
            rep.fail += 1
            continue
        pv, rv = p[k], r[k]
        if k in ("c1_decisive_gate_sexual_all", "c1_chei_class_gate_sexual_all"):
            ok = gate_equal(pv, rv)
        elif k == "negative_controls":
            # compare the data, not the free-text 'note' each arm writes about itself
            ok = all(deep_equal(pv.get(f), rv.get(f))
                     for f in ("event_pts", "event_corpus_counts", "drug_aliases", "rows"))
        else:
            ok = deep_equal(pv, rv)
        out[k] = "agree" if ok else {"python": pv, "r": rv}
        if not ok:
            rep.fail += 1
    # the quarter lists: same set of files regardless of the case of the name
    zp = sorted(z.lower() for z in p.get("zips", []))
    zr = sorted(z.lower() for z in r.get("zips", []))
    out["zips"] = "agree (%d quarters)" % len(zp) if zp == zr else {"python": zp, "r": zr}
    if zp != zr:
        rep.fail += 1
    out["seed (not compared - the seed is a run label, no analysis step samples)"] = \
        {"python": p.get("seed"), "r": r.get("seed")}
    rep.summary = out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--json", metavar="PATH", help="also write the full report as JSON")
    args = ap.parse_args()

    shared = sorted(n for n in os.listdir(PY_DIR)
                    if n.endswith(".csv") and os.path.exists(os.path.join(R_DIR, n)))
    py_only = sorted(n for n in os.listdir(PY_DIR)
                     if n.endswith(".csv") and not os.path.exists(os.path.join(R_DIR, n)))
    r_only = sorted(n for n in os.listdir(R_DIR)
                    if n.endswith(".csv") and not os.path.exists(os.path.join(PY_DIR, n)))

    rep = Report()
    for name in shared:
        compare_file(name, rep)
    compare_summary(rep)

    print("compare_all_tables: %d shared tables + run_summary.json" % len(shared))
    print("%-32s %6s %6s %8s %8s %6s %6s" %
          ("table", "py", "r", "compared", "SENSnoco", "docd", "FAIL"))
    for name in shared:
        f = rep.files[name]
        print("%-32s %6d %6d %8d %8d %6d %6d" %
              (name, f["rows_python"], f["rows_r"], f["compared"],
               f["r_only_sens_noco"], len(f["documented"]), len(f["mismatches"])))
        for c in f["cols_python_only"]:
            print("      column only in Python (skipped): %s" % c)
        for c in f["cols_r_only"]:
            print("      column only in R (skipped): %s" % c)
        for m in f["mismatches"][:20]:
            print("      MISMATCH %s" % m)
        for m in f["documented"][:20]:
            print("      documented %s" % m)
        if f["max_rel"]:
            print("      max relative difference: %s" %
                  ", ".join("%s=%.3g" % kv for kv in sorted(f["max_rel"].items())))
    if py_only:
        print("tables only in results/python/ (derived, not compared here; see "
              "verify/derive_tables.py): %s" % ", ".join(py_only))
    if r_only:
        print("tables only in results/R/: %s" % ", ".join(r_only))
    print("run_summary.json shared fields:")
    for k, v in rep.summary.items():
        print("      %-32s %s" % (k, v if isinstance(v, str) else json.dumps(v)))

    verdict = "PASS" if rep.fail == 0 else "FAIL (%d)" % rep.fail
    print("\nALL-TABLE PARITY: %s" % verdict)

    if args.json:
        payload = {"verdict": verdict, "files": rep.files, "run_summary": rep.summary,
                   "python_only_tables": py_only, "r_only_tables": r_only}
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(payload, fh, ensure_ascii=False, indent=2, default=list)
        print("wrote %s" % args.json)
    return 0 if rep.fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
