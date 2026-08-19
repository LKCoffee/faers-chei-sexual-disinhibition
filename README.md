# Cholinesterase inhibitors and sexual disinhibition in dementia — FAERS disproportionality analysis

Analysis code, verification scripts, and derived result tables for:

> Sayion K. **Cholinesterase inhibitors and sexual disinhibition in dementia: a FAERS disproportionality study.** *Naunyn-Schmiedeberg's Archives of Pharmacology*. Published online 17 August 2026. doi:[10.1007/s00210-026-05748-1](https://doi.org/10.1007/s00210-026-05748-1) · PMID [42604874](https://pubmed.ncbi.nlm.nih.gov/42604874/)

Archived at Zenodo: [10.5281/zenodo.21430585](https://doi.org/10.5281/zenodo.21430585)
— this is the concept DOI and always resolves to the most recent version.

Repository version **1.0.2** (2026-08-19). Changes since the version archived at publication are listed in
[`CHANGELOG.md`](CHANGELOG.md); in short, the pipeline code and every pipeline-produced result table are
unchanged, the verification tooling was extended so that every claim below can be checked from a clean
clone, and one stale derived table was regenerated.

---

## What this analysis does

A disproportionality analysis of the US FDA Adverse Event Reporting System (FAERS) asking whether
sexual disinhibition is reported disproportionately for cholinesterase inhibitors (CHEIs — donepezil,
rivastigmine, galantamine) **relative to memantine**, a same-indication dementia drug acting through a
distinct mechanism.

The comparator choice is the point of the design: memantine is used as a **within-class active
comparator** so that the contrast rests on pharmacological difference rather than on the elevated
baseline reporting of behavioural symptoms in dementia generally.

### Interpretive boundary — please read before reusing anything here

Every estimate in this repository is a **reporting** quantity, not a patient-level one. A reporting odds
ratio measures how often a drug–event pair appears in a spontaneous reporting database relative to
expectation. FAERS has no exposure denominator, so nothing here estimates **incidence, absolute risk, or
causation**, and no analysis in this repository is capable of doing so. The work is
**hypothesis-generating**. Reporting follows the READUS-PV recommendations.

---

## Headline results

| Comparison (vs memantine, all-window) | ROR | 95% CI | CI method | FDR *q* | Where the numbers are |
|---|---|---|---|---|---|
| Donepezil — sexual disinhibition cluster | 5.16 | 2.23–11.90 | Wald | 0.00036 | `c1_donepezil_vs_memantine.csv` (both arms) |
| Donepezil — reward/impulse cluster | 1.57 | 0.95–2.59 | Wald | 0.097 (ns) | `c1_donepezil_vs_memantine.csv` (both arms) |
| Whole CHEI class — sexual disinhibition | 5.58 | 2.24–17.89 | mid-p exact (c = 4) | 0.0017 | CI: `c1_exact_ci.csv` (both arms); *q*: `c1_chei_class_vs_memantine.csv` |
| Rivastigmine — sexual disinhibition | 5.07 | 2.02–14.98 | mid-p exact (c = 5) | 0.002 | CI: `python/c1_exact_ci_classext_20260619.csv`, R re-computation in `verify/exact_ci_classext_crosscheck.R`; *q*: `class_robustness.csv` |
| Galantamine — sexual disinhibition | 6.18 | 2.24–17.05 | Wald (min cell 7); mid-p cross-check 2.17–17.90 | 0.0011 | `class_robustness.csv` (both arms); cross-check in `python/c1_exact_ci_classext_20260619.csv` |

Multiplicity was controlled by Benjamini–Hochberg FDR over a family of m = 60 tests (listed in
`results/python/table_m60_family.csv`). Confidence intervals are Wald except where the minimum cell count
is ≤ 5, in which case a mid-p noncentral hypergeometric (NCHG) exact interval is reported. Two further
exact intervals quoted in the article — galantamine, reward/impulse cluster (ROR 0.50, mid-p 0.15–1.29)
and the indication-restricted C2 comparison (ROR 19.08, mid-p 3.69–390.4, Fisher 3.24–772) — are in
`results/python/exact_ci_supplement.csv`; see [Provenance](#provenance-of-every-file-under-results)
for how that file is produced and checked.

Cohort: 47 quarters (2014Q3–2026Q1), 15,901,334 de-duplicated reports, analytic cohort 788,815 reports.

---

## Data

The analysis consumes the **public FAERS quarterly data files**, which are not redistributed here.
Download them free of charge from the FDA:

<https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html>

- Quarters used: **2014Q3 through 2026Q1**
- Retrieved: **13 June 2026**
- Place the quarterly ZIP files in a directory and point the pipeline at it (see below).

Adverse-event terms are matched on the exact uppercase MedDRA Preferred Term string as coded by the FDA
in each release, **without** re-mapping to a single MedDRA version; historical quarters are not
retrospectively recoded. The study period spans MedDRA v17.1 through v29.0.

De-duplication keeps the most recent record per `CASEID` (latest `fda_dt`, ties broken on the largest
`PRIMARYID`).

---

## Layout

```
python/     focus_chei_lean.py     main analysis pipeline (Python implementation)
            dedup_only.py          standalone de-duplication step
R/          focus_chei_lean.R      main analysis pipeline (R implementation)
            dedup_only.R           standalone de-duplication step
verify/     compare_all_tables.py  every shared result table + run_summary.json, Python vs R
            derive_tables.py       regenerates / checks the three derived tables under results/python/
            parity_check.py        cell-by-cell Python vs R comparison of all_ror_tests.csv
            parity_full_lean.py    idem, with statistics, FDR verdicts and a JSON report
            c2_exact_impl_a.py     independent re-implementation A of the C2 mid-p exact CI
            c2_exact_impl_b.py     independent re-implementation B of the same
            exact_ci_classext_crosscheck.R   R re-computation of the six mid-p exact CIs
figures/    flow_diagram.py        participant-flow figure (Figure 1)
results/    python/                result tables, Python run (+ three derived tables, see Provenance)
            R/                     result tables, R run
requirements.txt                   the two optional third-party packages (peripheral scripts only)
CHANGELOG.md                       what changed in each tagged version
```

`results/` contains only **aggregate, de-identified** tables: 2×2 contingency counts, RORs, confidence
intervals, FDR-adjusted q values, per-Preferred-Term counts, stratified estimates, negative controls,
and leave-one-out estimates. No case-level data are included, and none are required to check the
published numbers.

### Provenance of every file under `results/`

| File | Present in | Produced by | Machine-checked by |
|---|---|---|---|
| `all_ror_tests.csv` | both arms | pipeline | `parity_check.py`, `parity_full_lean.py`, `compare_all_tables.py` |
| `c1_donepezil_vs_memantine.csv`, `c1_chei_class_vs_memantine.csv`, `c2_indication_restricted.csv`, `c3_background.csv`, `class_robustness.csv`, `strata_age_sex.csv`, `leave_one_pt_out.csv`, `negative_controls.csv`, `per_pt_raw_counts.csv`, `c1_smallcell_sensitivity.csv` | both arms | pipeline | `compare_all_tables.py` |
| `c1_exact_ci.csv` | both arms | pipeline | `compare_all_tables.py` — mid-p and Wald columns held to 1e-6; `or_point` and the non-mid-p Fisher columns are documented differences (see below) |
| `run_summary.json` | both arms | pipeline | `compare_all_tables.py` (shared descriptive fields) |
| rows with `comparator = SENS_noco` inside `all_ror_tests.csv` and `class_robustness.csv` | R only | R pipeline (co-report exclusion sensitivity, Supplementary Table S5) | none — single implementation, listed as R-only by every comparison script |
| `python/c1_exact_ci_classext_20260619.csv` | Python only | `verify/derive_tables.py`, from the committed 2×2 cells and the pipeline's own estimator; `--write` reproduces the committed bytes exactly (`git diff` reports nothing afterwards) | `verify/exact_ci_classext_crosscheck.R` (R estimator; `MATCH` for every row on the mid-p columns) |
| `python/table_m60_family.csv` | Python only | `verify/derive_tables.py`: the 60 rows of `all_ror_tests.csv` with `in_fdr = 1` | `verify/derive_tables.py` (check mode) |
| `python/exact_ci_supplement.csv` | Python only, added in v1.0.2 | `verify/derive_tables.py` | `verify/exact_ci_classext_crosscheck.R` (`MATCH` on the mid-p columns; the C2 Fisher upper bound differs between arms — see below) |

Two labelling notes on pipeline outputs, left exactly as produced:

- the three rows of `leave_one_pt_out.csv` carry `in_fdr = 1` although the leave-one-out estimates are
  outside the m = 60 family and no *q* value is written for them (`fdr_denominator_note` in
  `run_summary.json` states the family composition; `table_m60_family.csv` lists it);
- the two seeds recorded in `run_summary.json` differ (Python 20260615, R 20260614). Neither pipeline
  samples anywhere — the seed calls are never consumed — so the seed is a run label, not an input;
- the `outputs` list in `results/python/run_summary.json` is a directory listing taken when the pipeline
  finished on 2026-06-19; it therefore still names `table_m60_family_20260619.csv` (replaced in v1.0.2 by
  `table_m60_family.csv`) and does not name `exact_ci_supplement.csv`. The list is a snapshot inside a
  pipeline output and was not edited.

---

## Environment

| | Version | Note |
|---|---|---|
| Python | **3.14.3** | see warning below |
| R | 4.6.0 | |
| data.table | 1.18.4 | |

> **Do not run the Python pipeline on 3.10.x.** CPython 3.10.11 carries a non-deterministic heap bug in
> the `SRE` regex engine that caused the full-corpus run to fail five times out of five on this dataset.
> The published results were produced on CPython 3.14.3, on which the pipeline completes cleanly.

**Dependencies.** The Python pipeline and the four comparison/derivation scripts (`compare_all_tables.py`,
`derive_tables.py`, `parity_check.py`, `parity_full_lean.py`) use the **standard library only**
(`argparse, csv, json, math, os, re, sys, zipfile, collections, random, tracemalloc`) — nothing needs to be installed
to reproduce the analysis or to run the checks. Three peripheral scripts need third-party packages, listed
in [`requirements.txt`](requirements.txt):

| Script | Requires |
|---|---|
| `verify/c2_exact_impl_a.py`, `verify/c2_exact_impl_b.py` | `scipy` |
| `figures/flow_diagram.py` | `matplotlib` |
| `R/focus_chei_lean.R`, `R/dedup_only.R` | `data.table`, `jsonlite` |

Both `run_summary.json` files record the interpreter and package versions of the published run.

---

## Reproducing

Both pipelines read their input and output locations from environment variables, so nothing is tied to
one machine. Run everything from the repository root.

| Variable | Read by | Default | Meaning |
|---|---|---|---|
| `FAERS_DATA_ROOT` | both pipelines, `R/dedup_only.R` | `data/faers_raw` | directory holding the FAERS quarterly ZIP files |
| `FAERS_RESULTS_DIR` | both pipelines | `results/python` / `results/R` | where the result tables are written |
| `FAERS_REPO_ROOT` | both pipelines, the four comparison/derivation scripts | Python: the repository root, derived from the script's location; R: the working directory (hence: run from the repository root) | base directory for the defaults above |
| `FAERS_PT_SCAN` | both pipelines | `data/reference/meddra_pt_scan.json` | curated MedDRA PT reference (shipped) |
| `FAERS_DEDUP_OUT` | `R/dedup_only.R` | `results/dedup_r.csv` | output of the standalone de-duplication step |
| `FAERS_FIG_DIR` | `figures/flow_diagram.py` | `figures/` | where Figure 1 is written |

```bash
# 1. Point at your FAERS download (the directory holding the quarterly ZIPs)
export FAERS_DATA_ROOT=/path/to/faers

# 2. Run each implementation independently
python3 python/focus_chei_lean.py     # writes results/python/
Rscript  R/focus_chei_lean.R          # writes results/R/

# 3. Compare the two, and rebuild the derived tables from the new output
python3 verify/compare_all_tables.py  # every shared table + run_summary.json
python3 verify/derive_tables.py --write && python3 verify/derive_tables.py
python3 verify/parity_check.py        # all_ror_tests.csv, cell by cell
python3 verify/parity_full_lean.py    # idem, with statistics and a JSON report
```

Both pipelines fail immediately with an explanatory message if the FAERS directory or the MedDRA
reference is missing, rather than producing empty output.

Expect roughly 25–30 minutes per implementation. Peak memory differs between the two arms: the recorded
full-run figures are **≈4.8 GB for the Python implementation and ≈2.8 GB for R**.

> **Note on re-running:** step 2 overwrites the committed result files in place. If you want to compare
> your own run against the distributed one, copy `results/` aside first, or point `FAERS_RESULTS_DIR` at
> a different directory.

### Verifying from a clean clone — no FAERS data needed

Every comparison script reads only the committed tables, so cloning is enough to check that the two
implementations agree and that the derived tables follow from the pipeline output:

```bash
git clone https://github.com/LKCoffee/faers-chei-sexual-disinhibition
cd faers-chei-sexual-disinhibition
python3 verify/compare_all_tables.py            # -> ALL-TABLE PARITY: PASS
python3 verify/derive_tables.py                 # -> DERIVED TABLES: OK
python3 verify/parity_check.py                  # -> CELL mismatch = 0 (and the FAIL flag explained below)
python3 verify/parity_full_lean.py              # -> VERDICT: HARD_FAIL (explained below), CELL/STAT mismatches 0
Rscript verify/exact_ci_classext_crosscheck.R   # -> six rows, each MATCH
```

Expected tail of `compare_all_tables.py` (12 shared tables, 0 mismatches; the 14 "documented" entries are
the `or_point` / Fisher-bound differences in `c1_exact_ci.csv` described below):

```
table                                py      r compared SENSnoco   docd   FAIL
all_ror_tests.csv                    72     84       72       12      0      0
...
c1_exact_ci.csv                       8      8        8        0     14      0
...
class_robustness.csv                 12     18       12        6      0      0
...
ALL-TABLE PARITY: PASS
```

### Expected output of the two historical parity scripts — please read before interpreting it

`verify/parity_check.py` and `verify/parity_full_lean.py` are the scripts used before submission and are
kept unchanged. Both raise a failure flag on the committed results, and the flag is **not** a numerical
disagreement. `parity_full_lean.py` prints (first seven lines):

```
VERDICT: HARD_FAIL
rows  py=72  r=84  compared=72
keys only py: 0  only r: 12                       <- (i) below
CELL mismatches (a/b/c/d): 0                      <- every contingency-table cell agrees
STAT mismatches (ror/ci/p >1e-6 rel): 0           <- every ROR, CI and p value agrees
VERDICT flips (significant_fdr05): 12             <- (ii) below
max stat rel diff: 3.58211791889996e-14           <- floating-point noise only
```

The two 12s are **two unrelated things**; that they are equal is a coincidence.

- **(i) `keys only r: 12`.** The R implementation additionally runs the co-report exclusion sensitivity
  analysis (`SENS_noco`, 12 rows, reported as Supplementary Table S5). The Python implementation does not
  implement that branch, so those 12 rows exist on the R side only. The script lists them and skips them;
  they take no part in any comparison.
- **(ii) `VERDICT flips: 12`.** These are the 12 age × sex stratum rows of the donepezil comparison
  (6 strata × 2 families: sexual and combined). Both arms mark them `in_fdr = 0` — they are outside the FDR family and have no
  *q* value — but in the `significant_fdr05` column the Python arm writes an empty string where the R arm
  writes `0`. The script compares the strings and counts a "flip". The statistical content is identical;
  only the serialisation of an unset flag differs. `compare_all_tables.py` treats `''` and `0` as the same
  unset value, which is why it reports `PASS` on the same files.

`verify/parity_check.py` reports (i) in its own words: twelve `[KEY only R]` lines followed by
`PARITY FAIL`, next to `CELL mismatch = 0`. Read the two lines together — the cells agree everywhere they
can be compared; the flag is raised by the twelve rows that exist on one side only.

**Coverage by implementation:**

| Analysis | Python | R |
|---|:--:|:--:|
| De-duplication and cohort construction | ✅ | ✅ |
| Primary gate (C1), whole-class, component-wise | ✅ | ✅ |
| Indication-restricted (C2) | ✅ | ✅ |
| Whole-database background (C3) | ✅ | ✅ |
| Time-window and age × sex stratification | ✅ | ✅ |
| Negative controls, leave-one-out, per-PT | ✅ | ✅ |
| Exact (mid-p NCHG) confidence intervals | ✅ | ✅ |
| **Co-report exclusion sensitivity (`SENS_noco`)** | — | ✅ |
| Derived tables (`table_m60_family`, `c1_exact_ci_classext`, `exact_ci_supplement`) | ✅ (built by `derive_tables.py`) | R re-computation of the exact CIs only |

Every result reported in the main text rests on analyses present in **both** implementations.

### What "reproducible" means here — and the scope of the checks

The pipeline was implemented **twice and independently**, in Python and in R. On every table both
implementations produce, **every 2×2 contingency-table cell matches exactly**, and every ROR, confidence
bound, *p* and *q* value matches to within 4×10⁻¹⁴ relative — floating-point representation noise, not
numerical disagreement. Since v1.0.2 this is checked across all twelve shared tables and the shared fields
of `run_summary.json` by `verify/compare_all_tables.py`, not only on `all_ror_tests.csv`.

Two documented differences between the arms, neither touching a mid-p or Wald interval:

- **`or_point`.** The Python arm writes the sample odds ratio (with the Haldane +0.5 correction only when a
  cell is zero); the R arm writes the conditional maximum-likelihood estimate from `fisher.test()`, which
  is `Inf` for a zero cell. Hence the five finite rows differ by ≤ 0.01 % and the two zero-cell rows
  (compulsive sexual behaviour, donepezil and whole class) read 3.33 / 2.75 in Python and `Inf` in R.
  This is why the article reports that PT as *not estimable* rather than substituting either value.
- **`fisher_exact_lo` / `fisher_exact_hi`** (the non-mid-p Fisher bounds). The two arms locate the bound
  with different root finders (bisection on the NCHG tail in Python; `fisher.test()` in R). In
  `c1_exact_ci.csv`, 7 of the 16 bounds differ, by ≤ 0.23 % (largest: the whole-class hypersexuality
  upper bound, 553.93 vs 552.70). The same difference reaches one article-quoted number: the Fisher
  interval for the indication-restricted C2 comparison, reported as 3.24–772. The Python pipeline and the
  two independent scipy re-implementations (`verify/c2_exact_impl_a.py`, `_b.py`) all give 3.2350–771.91;
  R's `fisher.test()` gives 3.2349–769.39 (upper bound 0.33 % lower). The mid-p interval for the same
  cell — the primary one in the article, 3.69–390.4 — agrees between the arms to four decimals.

The **mid-p** and **Wald** columns of `c1_exact_ci.csv` — the ones the article uses — are identical in all
eight rows, and every mid-p interval in the two derived exact-CI tables is reproduced by the R estimator.

This establishes computational re-runnability. It does **not** establish causal identifiability, and it is
not evidence about the underlying clinical question.

---

## Citation

If you use this code or these tables, please cite the article (see top of this file). Machine-readable
metadata is in [`CITATION.cff`](CITATION.cff).

## Licence

- **Code** — MIT (see [`LICENSE`](LICENSE))
- **Derived result tables under `results/`** — CC BY 4.0

The underlying FAERS data are a public-domain US Government work and are not covered by either licence;
obtain them from the FDA at the link above.

## Contact

Kaofei Sayion — Department of Family Medicine, Hualien Tzu Chi Medical Center, Hualien, Taiwan
ORCID [0009-0006-2270-9370](https://orcid.org/0009-0006-2270-9370)
