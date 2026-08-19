#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""derive_tables.py - regenerate the derived tables under results/python/ from
the committed pipeline output, and check them cell by cell.

Three tables are covered. None of them needs the raw FAERS data: every input is
a committed file under results/python/, and every statistic is computed by the
same functions the pipeline itself uses (imported from python/focus_chei_lean.py,
never re-implemented here).

  table_m60_family.csv
      The m = 60 Benjamini-Hochberg family: the rows of all_ror_tests.csv with
      in_fdr = 1, with the bookkeeping columns (stratum / haldane / in_fdr /
      skipped) dropped. (Replaces table_m60_family_20260619.csv of v1.0.0/1.0.1,
      which had been derived from a run predating the 2026-06-19 survivor-quarter
      fix and disagreed with all_ror_tests.csv in 26 rows - see CHANGELOG.md.)

  c1_exact_ci_classext_20260619.csv
      Wald and exact (mid-p NCHG and Fisher) 95% CIs for the sexual disinhibition
      cluster, all-window, for each CHEI exposure vs memantine. The 2x2 cells are
      read from c1_donepezil_vs_memantine.csv, c1_chei_class_vs_memantine.csv and
      class_robustness.csv. This is the source of the mid-p intervals quoted for
      rivastigmine (2.02-14.98) and of the galantamine cross-check (2.17-17.90) in
      the article and in README.md.

  exact_ci_supplement.csv        (new in v1.0.2)
      Exact CIs that the article reports but that the pipelines' own exact-CI
      branch - which is restricted to family = "sexual" - never wrote to disk:
        * galantamine vs memantine, reward/impulse cluster, all-window
          (article: ROR 0.50, mid-p exact 95% CI 0.15-1.29)
        * donepezil vs memantine, sexual disinhibition, indication-restricted C2
          (article: ROR 19.08, mid-p exact 95% CI 3.69-390.4; Fisher 3.24-772)
      The cells come from class_robustness.csv and c2_indication_restricted.csv.

Usage (from the repository root):
    python3 verify/derive_tables.py            # --check: regenerate in memory and
                                               #   compare with the committed files
    python3 verify/derive_tables.py --write    # overwrite the three files

Exit status is 0 only if every regenerated cell equals the committed one.
"""
import argparse
import csv
import os
import sys

_ROOT = os.environ.get("FAERS_REPO_ROOT",
                       os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RESULTS = os.path.join(_ROOT, "results", "python")

# The pipeline's own estimators. python/focus_chei_lean.py checks for the FAERS
# download inside main(), so importing it here does not require the raw data.
sys.path.insert(0, os.path.join(_ROOT, "python"))
import focus_chei_lean as F  # noqa: E402

M60_FILE  = "table_m60_family.csv"
CLASSEXT  = "c1_exact_ci_classext_20260619.csv"
SUPPL     = "exact_ci_supplement.csv"

M60_FIELDS = ["comparator", "exposure", "vs", "family", "window",
              "a", "b", "c", "d", "ror", "ci_lo", "ci_hi", "p", "p_bh_fdr",
              "significant_fdr05"]
CI_FIELDS = ["exposure", "vs", "family", "window", "a", "b", "c", "d",
             "ror_wald", "wald_lo", "wald_hi", "midp_lo", "midp_hi",
             "exact_lo", "exact_hi"]
SUPPL_FIELDS = ["comparator"] + CI_FIELDS + ["article_location"]


def read_rows(name):
    path = os.path.join(RESULTS, name)
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def write_rows(name, rows, fields):
    """Same encoding as the pipeline's writer (UTF-8 with BOM) but LF line endings,
    which is what the repository stores (.gitattributes: eol=lf), so that --write
    reproduces the committed bytes on every platform."""
    path = os.path.join(RESULTS, name)
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


def find_row(rows, **where):
    hits = [r for r in rows if all(r.get(k) == v for k, v in where.items())]
    if len(hits) != 1:
        sys.exit("expected exactly one row matching %r, found %d" % (where, len(hits)))
    return hits[0]


def r4(x):
    if x is None:
        return ""
    if x == float("inf"):
        return "inf"
    return round(x, 4)


def exact_ci_row(a, b, c, d):
    """Wald + mid-p NCHG + Fisher intervals, exactly as the pipeline computes them."""
    wald = F.ror_with_ci(a, b, c, d)
    _, lo_mid, hi_mid = F.fisher_midp_or_ci(a, b, c, d, midp=True)
    _, lo_f, hi_f = F.fisher_midp_or_ci(a, b, c, d, midp=False)
    return {
        "a": a, "b": b, "c": c, "d": d,
        "ror_wald": r4(wald[0]), "wald_lo": r4(wald[1]), "wald_hi": r4(wald[2]),
        "midp_lo": r4(lo_mid), "midp_hi": r4(hi_mid),
        "exact_lo": r4(lo_f), "exact_hi": r4(hi_f),
    }


def cells(row):
    return tuple(int(row[k]) for k in ("a", "b", "c", "d"))


# ---------------------------------------------------------------- generators
def gen_m60():
    rows = read_rows("all_ror_tests.csv")
    fam = [r for r in rows if (r.get("in_fdr") or "").strip() == "1"]
    if len(fam) != 60:
        sys.exit("all_ror_tests.csv: expected 60 rows with in_fdr = 1, found %d" % len(fam))
    return [{k: r.get(k, "") for k in M60_FIELDS} for r in fam]


def gen_classext():
    don = find_row(read_rows("c1_donepezil_vs_memantine.csv"),
                   comparator="C1", exposure="donepezil", family="sexual",
                   window="all", stratum="all")
    cls = find_row(read_rows("c1_chei_class_vs_memantine.csv"),
                   comparator="C1_CHEI", exposure="chei_class", family="sexual",
                   window="all", stratum="all")
    rob = read_rows("class_robustness.csv")
    riv = find_row(rob, comparator="C1", exposure="rivastigmine", family="sexual",
                   window="all", stratum="all")
    gal = find_row(rob, comparator="C1", exposure="galantamine", family="sexual",
                   window="all", stratum="all")
    out = []
    for exposure, src in (("donepezil", don), ("chei_class", cls),
                          ("rivastigmine", riv), ("galantamine", gal)):
        rec = {"exposure": exposure, "vs": "memantine", "family": "sexual", "window": "all"}
        rec.update(exact_ci_row(*cells(src)))
        out.append(rec)
    return out


def gen_supplement():
    gal = find_row(read_rows("class_robustness.csv"),
                   comparator="C1", exposure="galantamine", family="reward_impulse",
                   window="all", stratum="all")
    c2 = find_row(read_rows("c2_indication_restricted.csv"),
                  comparator="C2", exposure="donepezil", family="sexual",
                  window="all", stratum="all")
    out = []
    for comparator, exposure, family, src, where in (
        ("C1", "galantamine", "reward_impulse", gal,
         "Results - Phenotype contrast; Table 3 (galantamine reward/impulse, mid-p exact CI)"),
        ("C2", "donepezil", "sexual", c2,
         "Results - Indication-restricted sensitivity (C2); Discussion (mid-p exact and Fisher CIs)"),
    ):
        rec = {"comparator": comparator, "exposure": exposure, "vs": "memantine",
               "family": family, "window": "all"}
        rec.update(exact_ci_row(*cells(src)))
        rec["article_location"] = where
        out.append(rec)
    return out


TABLES = [
    (M60_FILE, M60_FIELDS, gen_m60),
    (CLASSEXT, CI_FIELDS, gen_classext),
    (SUPPL, SUPPL_FIELDS, gen_supplement),
]


# ---------------------------------------------------------------- comparison
def same(x, y):
    """Cell equality: exact string match, else numeric equality (1e-9 relative)."""
    xs, ys = str(x).strip(), str(y).strip()
    if xs == ys:
        return True
    try:
        xf, yf = float(xs), float(ys)
    except ValueError:
        return False
    if xf == yf:
        return True
    return abs(xf - yf) <= 1e-9 * max(abs(xf), abs(yf))   # relative, no absolute floor


def compare(name, fields, regenerated):
    path = os.path.join(RESULTS, name)
    if not os.path.exists(path):
        print("[%s] MISSING - run with --write to create it" % name)
        return False
    committed = read_rows(name)
    ok = True
    if list(committed[0].keys()) != fields:
        print("[%s] header differs:\n   committed: %s\n   expected : %s"
              % (name, list(committed[0].keys()), fields))
        ok = False
    if len(committed) != len(regenerated):
        print("[%s] row count differs: committed %d, regenerated %d"
              % (name, len(committed), len(regenerated)))
        ok = False
    n_cells = 0
    for i, (c, g) in enumerate(zip(committed, regenerated)):
        for k in fields:
            n_cells += 1
            if not same(c.get(k, ""), g.get(k, "")):
                ok = False
                print("[%s] row %d col %s: committed=%r regenerated=%r"
                      % (name, i + 1, k, c.get(k, ""), g.get(k, "")))
    print("[%s] %s  (%d rows, %d cells compared)"
          % (name, "OK - regenerated == committed" if ok else "MISMATCH",
             len(committed), n_cells))
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--write", action="store_true",
                    help="write the three tables (default: check only)")
    args = ap.parse_args()

    all_ok = True
    for name, fields, gen in TABLES:
        rows = gen()
        if args.write:
            write_rows(name, rows, fields)
            print("[%s] written (%d rows)" % (name, len(rows)))
        else:
            all_ok = compare(name, fields, rows) and all_ok

    if args.write:
        return 0
    print("\nDERIVED TABLES:", "OK" if all_ok else "MISMATCH")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
