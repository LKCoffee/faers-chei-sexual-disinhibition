# Cholinesterase inhibitors and sexual disinhibition in dementia — FAERS disproportionality analysis

Analysis code, verification scripts, and derived result tables for:

> Sayion K. **Cholinesterase inhibitors and sexual disinhibition in dementia: a FAERS disproportionality study.** *Naunyn-Schmiedeberg's Archives of Pharmacology*. 2026. doi:[10.1007/s00210-026-05748-1](https://doi.org/10.1007/s00210-026-05748-1)

Archived release: <!-- ZENODO_DOI_PLACEHOLDER --> _(Zenodo DOI to be inserted on release)_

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

| Comparison (vs memantine, all-window) | ROR | 95% CI | FDR *q* |
|---|---|---|---|
| Donepezil — sexual disinhibition cluster | 5.16 | 2.23–11.90 | 0.00036 |
| Donepezil — reward/impulse cluster | 1.57 | 0.95–2.59 | 0.097 (ns) |
| Whole CHEI class — sexual disinhibition | 5.58 | 2.24–17.89 | 0.0017 |
| Rivastigmine — sexual disinhibition | 5.07 | 2.02–14.98 | 0.002 |
| Galantamine — sexual disinhibition | 6.18 | 2.24–17.05 | 0.0011 |

Multiplicity was controlled by Benjamini–Hochberg FDR over a family of m = 60 tests. Confidence
intervals are Wald except where the minimum cell count is ≤ 5, in which case a mid-p noncentral
hypergeometric (NCHG) exact interval is reported.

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
verify/     parity_check.py        cell-by-cell Python vs R comparison
            parity_full_lean.py    full parity report incl. FDR verdict flips
            c2_exact_impl_a.py     independent re-implementation A of the C2 mid-p exact CI
            c2_exact_impl_b.py     independent re-implementation B of the same
            exact_ci_classext_crosscheck.R   exact-CI cross-check, class extension
figures/    flow_diagram.py        participant-flow figure (Figure 1)
results/    python/                derived result tables, Python run
            R/                     derived result tables, R run
```

`results/` contains only **aggregate, de-identified** tables: 2×2 contingency counts, RORs, confidence
intervals, FDR-adjusted q values, per-Preferred-Term counts, stratified estimates, negative controls,
and leave-one-out estimates. No case-level data are included, and none are required to check the
published numbers.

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

Python dependencies are standard library only for the verification scripts; the main pipeline additionally
uses the scientific stack declared at the top of `python/focus_chei_lean.py`.

---

## Reproducing

Both pipelines read their input location from environment variables so that nothing is tied to one
machine.

```bash
# 1. Point at your FAERS download and run the Python implementation
export FAERS_DATA_ROOT=/path/to/faers        # contains the quarterly ZIPs
python3 python/focus_chei_lean.py

# 2. Run the R implementation independently
export FAERS_RAW_DIR=/path/to/faers/faers_raw
Rscript R/focus_chei_lean.R

# 3. Compare the two, cell by cell
python3 verify/parity_check.py
python3 verify/parity_full_lean.py
```

Step 3 runs **without** re-running the pipelines, because both result sets are committed under
`results/`. Cloning this repository and running the parity check is therefore sufficient to confirm that
the two implementations agree on every shared analysis.

Expect roughly 25–30 minutes and under 3 GB of memory for a full run of either implementation.

### Expected parity output — please read before interpreting it

`verify/parity_full_lean.py` prints `VERDICT: HARD_FAIL`. This is expected, and it is a coverage
difference rather than a numerical disagreement. The relevant lines are:

```
CELL mismatches (a/b/c/d): 0        <- every contingency-table cell agrees
STAT mismatches:           0        <- every ROR, CI and p value agrees
max stat rel diff:         3.6e-14  <- floating-point noise only
keys only r:               12       <- see below
VERDICT flips:             12       <- consequence of the line above
```

The R implementation additionally produces the **co-report exclusion sensitivity analysis**
(`SENS_noco`, 12 rows, reported as Supplementary Table S5). The Python implementation does not implement
that branch, so those 12 rows exist on one side only, and the script counts each of them as a verdict
flip because there is nothing to compare them against.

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

Every result reported in the main text rests on analyses present in **both** implementations. The
byte-identical agreement claimed in the article refers to those shared analyses, which is what the
`CELL mismatches: 0` and `STAT mismatches: 0` lines above verify.

### What "reproducible" means here

The pipeline was implemented **twice and independently**, in Python and in R, and the main results agree
byte for byte. That establishes computational re-runnability. It does **not** establish causal
identifiability, and it is not evidence about the underlying clinical question.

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
