#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
FOCUS_CHEI -- LEAN single-stream re-architecture (OOM / segfault fix).

SAME ANALYSIS / SAME NUMBERS as focus_chei.py. The statistical logic
(C1 donepezil vs memantine / C2 indication-restricted / C3 vs whole-database
background / CHEI class / class robustness / 17-endpoint per-PT / negative-
control events (Pneumonia, Rash, Hip fracture) + drugs (metformin, atorvastatin)
/ ROR + Wald + Haldane + negative-d guard + exact mid-p CI / BH-FDR family-level
m=60 / four windows / age(<65/65-74/>=75) x sex strata / leave-one-PT-out) is
copied VERBATIM from the verified arm -- not a single number changed. Only the
DATA ARCHITECTURE is rewritten.

WHY THE ORIGINAL OOMs
---------------------
The original holds per-report detail (REAC PT sets, INDI sets, drug strings,
age/sex/case_meta) for EVERY de-duplicated report -- the entire 15.9M-report
corpus -- because C3 background and the neg-control somatic events are computed
by walking the whole corpus from the same in-memory Corpus object. tracemalloc
measured 5.5 GB on the 8-zip smoke (2.34M reports) -> ~36 GB extrapolated full.
That is the segfault / OOM.

LEAN INSIGHT
------------
Only reports that mention a RELEVANT drug (donepezil / rivastigmine /
galantamine / memantine / metformin / atorvastatin) ever need per-report
detail -- every head-to-head 2x2 (C1, C2, class, CHEI-class, strata, LOO,
neg-control drug) is computed inside that cohort, which is a few thousand
reports. The ONLY whole-corpus consumers are:
  (b1) C3 background: needs, per window, the TOTAL report count and the count
       of reports carrying >=1 PT of each endpoint family;
  (b2) neg-control EVENT 2x2 (donepezil vs memantine on Pneumonia/Rash/Hip
       fracture): fully head-to-head INSIDE the cohort -> needs only the 3
       somatic PT flags on cohort reports, plus a corpus-wide existence assert
       (count >0) for the build-time check.
Both of those are AGGREGATE COUNTERS -- O(windows x families) integers -- never
per-report. So we keep:
  * full per-report detail for the ~tens-of-thousands of cohort reports, and
  * a handful of aggregate counters for the 15.9M-report background,
never the per-report background. Target peak < 2-3 GB full corpus.

Same 2-pass streaming dedup (latest fda_dt per CASEID, numeric-max PRIMARYID
tiebreak). PASS 1 = DEMO survivor map (unchanged). PASS 2 streams DRUG/REAC/INDI
once: it decides cohort membership per report on the fly (needs the drug string,
so DRUG is buffered per-quarter for survivors only -- bounded by one quarter's
survivor count, then dropped), folds cohort reports into full detail, and folds
every surviving report into the C3 aggregate counters.

Pure Python 3.10 stdlib only. Deterministic, fixed seed.

Usage:
  python focus_chei_lean.py --zips 8   # smoke (first 8 quarters); must match
                                       #   verified C1 sexual all: a=17 b=4592
                                       #   c=1 d=2209 ROR=8.1779
  python focus_chei_lean.py            # full 47 quarters
"""

import argparse
import csv
import json
import math
import os
import re
import sys
import zipfile
from collections import defaultdict

# --------------------------------------------------------------------------
# Deterministic config / seed   (VERBATIM from verified arm)
# --------------------------------------------------------------------------
SEED = 20260615
import random
random.seed(SEED)

_TRACEMALLOC_ON = False

HERE = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.environ.get("FAERS_REPO_ROOT", os.path.dirname(HERE))

# Directory holding the FAERS quarterly ZIP files. These are not distributed with
# this repository; download them from the FDA and point FAERS_DATA_ROOT at them.
FAERS_RAW = os.environ.get("FAERS_DATA_ROOT",
                           os.path.join(REPO_ROOT, "data", "faers_raw"))

# Curated MedDRA Preferred Term reference; shipped with the repository.
PT_SCAN = os.environ.get("FAERS_PT_SCAN",
                         os.path.join(REPO_ROOT, "data", "reference", "meddra_pt_scan.json"))

RESULTS_DIR = os.environ.get("FAERS_RESULTS_DIR",
                             os.path.join(REPO_ROOT, "results", "python"))

def check_inputs():
    """Fail immediately with an explanatory message if the FAERS download or the
    MedDRA reference is missing. Called at the start of main() (v1.0.2: moved
    here from module level so that verify/derive_tables.py can import the
    estimator functions below without needing the raw data on disk; the
    command-line behaviour is unchanged)."""
    if not os.path.isdir(FAERS_RAW):
        sys.exit(
            "FAERS quarterly files not found at: %s\n"
            "Download them free of charge from the FDA and set FAERS_DATA_ROOT to that directory:\n"
            "  https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html" % FAERS_RAW
        )
    if not os.path.isfile(PT_SCAN):
        sys.exit("MedDRA PT reference not found at: %s" % PT_SCAN)

# ==========================================================================
# Endpoint PTs -- VERBATIM
# ==========================================================================
SEXUAL_CLUSTER = [
    "HYPERSEXUALITY",
    "LIBIDO INCREASED",
    "COMPULSIVE SEXUAL BEHAVIOUR",
]
SECONDARY_REWARD_IMPULSE = [
    "GAMBLING DISORDER", "PATHOLOGICAL GAMBLING", "GAMBLING",
    "COMPULSIVE SHOPPING", "BINGE EATING", "HYPERPHAGIA",
    "IMPULSE-CONTROL DISORDER", "DISINHIBITION", "COMPULSIONS",
    "IMPULSIVE BEHAVIOUR", "KLEPTOMANIA", "PYROMANIA",
    "TRICHOTILLOMANIA", "DOPAMINE DYSREGULATION SYNDROME",
]
ENDPOINT_FAMILIES = {
    "sexual": list(SEXUAL_CLUSTER),
    "reward_impulse": list(SECONDARY_REWARD_IMPULSE),
    "combined_all": list(SEXUAL_CLUSTER) + list(SECONDARY_REWARD_IMPULSE),
}
ALL_ENDPOINT_PTS = list(SEXUAL_CLUSTER) + list(SECONDARY_REWARD_IMPULSE)
ALL_ENDPOINT_SET = set(ALL_ENDPOINT_PTS)

# ==========================================================================
# Exposure / comparator drugs -- VERBATIM
# ==========================================================================
CHEI_ALIASES = {
    "donepezil": ["donepezil", "aricept"],
    "rivastigmine": ["rivastigmine", "exelon"],
    "galantamine": ["galantamine", "razadyne", "reminyl"],
}
COMPARATOR_ALIASES = {
    "memantine": ["memantine", "namenda"],
}
ALL_DRUG_ALIASES = {}
ALL_DRUG_ALIASES.update(CHEI_ALIASES)
ALL_DRUG_ALIASES.update(COMPARATOR_ALIASES)

CHEI_CLASS = ["donepezil", "rivastigmine", "galantamine"]
MAIN_EXPOSURE = "donepezil"
COMPARATOR = "memantine"

# ==========================================================================
# v1.3 NEGATIVE CONTROLS -- VERBATIM
# ==========================================================================
NEG_CONTROL_EVENT_PTS = [
    "PNEUMONIA",
    "RASH",
    "HIP FRACTURE",
]
NEG_CONTROL_EVENT_SET = set(NEG_CONTROL_EVENT_PTS)
NEG_CONTROL_DRUG_ALIASES = {
    "metformin": ["metformin", "glucophage"],
    "atorvastatin": ["atorvastatin", "lipitor"],
}
ALL_DRUG_ALIASES.update(NEG_CONTROL_DRUG_ALIASES)

# the set of drug keys that define COHORT membership (everything that ever needs
# per-report detail). memantine + all CHEI + both neg-control drugs.
COHORT_DRUG_KEYS = set(ALL_DRUG_ALIASES.keys())

DEMENTIA_INDI_RE = re.compile(
    r"DEMENTIA|ALZHEIMER|COGNITIVE\s+DISORDER|MEMORY\s+IMPAIR", re.I)
VACCINE_PT_RE = re.compile(r"COVID|SARS-COV|VACCIN", re.I)
GENERIC_DISC_YEAR = 2019

# --------------------------------------------------------------------------
# Time windows -- VERBATIM
# --------------------------------------------------------------------------
def parse_quarter(qlabel):
    m = re.match(r"(\d{4})[qQ]([1-4])", qlabel)
    if not m:
        raise ValueError("bad quarter label: %s" % qlabel)
    return int(m.group(1)), int(m.group(2))


def in_window(year, q, window):
    if window == "all":
        return True
    if window == "pre_warning":
        return year <= GENERIC_DISC_YEAR
    if window == "covid_excluded":
        if (year == 2020) or (year == 2021):
            return False
        return True
    if window == "late":
        return year >= 2022
    raise ValueError("unknown window: %s" % window)


WINDOWS = ["all", "pre_warning", "covid_excluded", "late"]

# ==========================================================================
# Build-time assertion -- VERBATIM
# ==========================================================================
def build_assert_event_terms():
    with open(PT_SCAN, "r", encoding="utf-8") as fh:
        scan = json.load(fh)
    present = set()
    for fam, d in scan.get("current_terms", {}).items():
        for pt, cnt in d.items():
            if cnt and cnt > 0:
                present.add(pt.upper())
    for pt, cnt in scan.get("candidates", {}).items():
        if cnt and cnt > 0:
            present.add(pt.upper())
    for stem, lst in scan.get("fuzzy_by_stem", {}).items():
        for pair in lst:
            if len(pair) == 2 and pair[1] and pair[1] > 0:
                present.add(str(pair[0]).upper())
    missing = [t for t in ALL_ENDPOINT_PTS if t.upper() not in present]
    if missing:
        raise SystemExit(
            "BUILD-TIME ASSERT FAILED: endpoint PTs not present in "
            "meddra_pt_scan.json: %s" % missing)
    return len(ALL_ENDPOINT_PTS), present


# ==========================================================================
# Alias matching -- VERBATIM
# ==========================================================================
def _compile_alias_regex(aliases):
    parts = []
    for a in aliases:
        a = a.strip().upper()
        esc = re.escape(a).replace(r"\ ", r"\s+").replace(r"\-", r"[-\s]?")
        parts.append(esc)
    pat = r"(?<![A-Z])(?:%s)(?![A-Z])" % "|".join(parts)
    return re.compile(pat)


DRUG_ALIAS_RE = {drug: _compile_alias_regex(al)
                 for drug, al in ALL_DRUG_ALIASES.items()}


def match_drugs(drugtext):
    hits = set()
    for drug, rx in DRUG_ALIAS_RE.items():
        if rx.search(drugtext):
            hits.add(drug)
    return hits


# ==========================================================================
# FAERS loading helpers -- VERBATIM
# ==========================================================================
def list_zips():
    fns = [f for f in os.listdir(FAERS_RAW) if f.lower().endswith(".zip")]
    def keyf(f):
        m = re.search(r"(\d{4})[qQ]([1-4])", f)
        return (int(m.group(1)), int(m.group(2))) if m else (9999, 9)
    return sorted(fns, key=keyf)


def _find_table(namelist, prefix):
    for n in namelist:
        bn = n.split("/")[-1]
        if bn.upper().startswith(prefix) and bn.upper().endswith(".TXT"):
            return n
    return None


def _col_idx(header, name):
    name = name.lower()
    for i, h in enumerate(header):
        if h.strip().lower() == name:
            return i
    return None


def _iter_table_rows(z, member):
    """VERBATIM I/O from the verified arm. Read the whole member, decode latin1,
    split on newline, then yield rows. The decompression COMPLETES before any
    downstream regex/work runs.

    Why not a lazy TextIOWrapper-over-zipfile.open generator: holding a live
    zlib decompression stream open while downstream code runs match_drugs()
    triggered 'RuntimeError: internal error in regular expression engine' on
    Windows CPython -- nondeterministic, crash point moved between runs, and
    the SAME drugtext matched fine in isolation (0/419272 standalone). That is
    the signature of heap corruption from interleaving the live decompressor
    with the SRE engine, NOT a regex/input bug. The verified arm reads eagerly
    (proven safe, 308/308 parity), so lean does the same. The per-quarter
    decoded-text + line-list is a bounded transient (one quarter, freed at
    quarter end), so the cohort/aggregate memory model is unaffected."""
    with z.open(member) as fh:
        data = fh.read().decode("latin1")
    lines = data.split("\n")
    if not lines:
        return [], iter(())
    header = lines[0].rstrip("\r").split("$")

    def gen():
        for ln in lines[1:]:
            if not ln.strip():
                continue
            yield ln.rstrip("\r").split("$")
    return header, gen()


def _quarter_members(zip_path):
    qlabel = re.search(r"ascii_(\d{4}[qQ][1-4])", os.path.basename(zip_path))
    qlabel = qlabel.group(1)
    year, q = parse_quarter(qlabel)
    z = zipfile.ZipFile(zip_path)
    nl = z.namelist()
    members = {
        "DEMO": _find_table(nl, "DEMO"),
        "DRUG": _find_table(nl, "DRUG"),
        "REAC": _find_table(nl, "REAC"),
        "INDI": _find_table(nl, "INDI"),
    }
    return year, q, z, members


def _norm_age_years(age_str, age_cod):
    try:
        v = float(age_str)
    except (ValueError, TypeError):
        return None
    cod = (age_cod or "").strip().upper()
    if cod in ("YR", ""):
        return v
    if cod == "DEC":
        return v * 10.0
    if cod == "MON":
        return v / 12.0
    if cod == "WK":
        return v / 52.0
    if cod == "DY":
        return v / 365.0
    if cod == "HR":
        return v / 8760.0
    return v


# ==========================================================================
# PASS 1: DEMO survivor map  (VERBATIM dedup; age/sex captured for survivor).
# LEAN memory: age/sex are stored INLINE in the survivor tuple rather than in
# two extra whole-corpus dicts (age_map/sex_map keyed by every observed pid).
# This is numerically identical -- age/sex are captured at the instant a new
# survivor wins the (fda_dt, pid) comparison, exactly as the verified arm did
# in age_map[pid]/sex_map[pid] -- but it drops ~2x 2.4M-entry side dicts, the
# dominant residual footprint. Sex packed as a single char ('M'/'F'/''), age
# kept as the float-or-None it already was.
#   best[caseid] = (fda_int, pid_int, pid, year, q, age_years_or_None, sex_char)
# ==========================================================================
def scan_demo_quarter(zip_path, best):
    year, q, z, members = _quarter_members(zip_path)
    h, rows = _iter_table_rows(z, members["DEMO"])
    i_pid = _col_idx(h, "primaryid")
    i_cid = _col_idx(h, "caseid")
    i_fda = _col_idx(h, "fda_dt")
    i_age = _col_idx(h, "age")
    i_agc = _col_idx(h, "age_cod")
    i_sex = _col_idx(h, "sex")
    if i_sex is None:
        i_sex = _col_idx(h, "gndr_cod")
    n_rows = 0
    for r in rows:
        if i_pid is None or i_pid >= len(r):
            continue
        pid = r[i_pid].strip()
        if not pid:
            continue
        n_rows += 1
        cid = r[i_cid].strip() if i_cid is not None and i_cid < len(r) else ""
        fda = r[i_fda].strip() if i_fda is not None and i_fda < len(r) else ""
        cid = cid or pid
        try:
            fda_int = int(fda) if fda else 0
        except ValueError:
            fda_int = 0
        try:
            pid_int = int(pid)
        except ValueError:
            pid_int = 0
        # dedup tiebreak: identical to verified arm -> latest fda_dt, then
        # numeric-max primaryid, compared lexicographically as (fda_int,pid_int).
        # Keys (caseid) and value comparison are stored as ints. The survivor
        # pid STRING is reconstructed as str(pid_int) at collapse: FAERS
        # primaryids are purely numeric (verified 0/2420915 with str!=str(int)),
        # so this is lossless and drops a duplicate ~50-byte str per case.
        cur = best.get(cid)
        if cur is None or (fda_int, pid_int) > (cur[0], cur[1]):
            age_raw = r[i_age].strip() if i_age is not None and i_age < len(r) else ""
            agc = r[i_agc].strip() if i_agc is not None and i_agc < len(r) else ""
            sx = r[i_sex].strip().upper() if i_sex is not None and i_sex < len(r) else ""
            age_yr = _norm_age_years(age_raw, agc)
            sex_ch = sx if sx in ("M", "F") else ""
            best[cid] = (fda_int, pid_int, year, q, age_yr, sex_ch)
    z.close()
    return n_rows


# ==========================================================================
# Lean cohort report -- per-report detail ONLY for relevant-drug reports.
# Equivalent in content to what the verified Corpus held per report, but kept
# only for the small cohort.
# ==========================================================================
class CohortReport:
    __slots__ = ("pid", "year", "q", "drug_hits", "endpoint_pts",
                 "neg_event_pts", "indis", "age", "sex", "is_dementia")

    def __init__(self, pid, year, q, age, sex):
        self.pid = pid
        self.year = year
        self.q = q
        self.age = age
        self.sex = sex
        self.drug_hits = frozenset()       # subset of COHORT_DRUG_KEYS
        self.endpoint_pts = set()          # endpoint PTs present on REAC
        self.neg_event_pts = set()         # neg-control somatic PTs present
        self.indis = set()                 # INDI_PT set (for C2 dementia gate)
        self.is_dementia = False


# ==========================================================================
# C3 / neg-control-event whole-corpus AGGREGATE state.
# These are the ONLY whole-corpus consumers, and they need ONLY counters.
#   bg_total[window]            -> total surviving reports in window
#   bg_fam_event[window][fam]   -> reports with >=1 PT of family `fam` in window
#   neg_event_corpus[pt]        -> corpus-wide count of each somatic PT (assert)
# memory = O(4 windows x 3 families) ints + 3 ints. constant.
# ==========================================================================
class BackgroundAgg:
    def __init__(self):
        self.bg_total = {w: 0 for w in WINDOWS}
        self.bg_fam_event = {w: {f: 0 for f in ENDPOINT_FAMILIES} for w in WINDOWS}
        self.neg_event_corpus = {pt: 0 for pt in NEG_CONTROL_EVENT_PTS}

    def add_report(self, year, q, endpoint_pts_present, neg_pts_present,
                   is_vaccine_report):
        """Fold ONE surviving report into the background counters.
        endpoint_pts_present: set of endpoint PTs on this report (subset).
        neg_pts_present: set of neg-control somatic PTs on this report.
        is_vaccine_report: True if any REAC/INDI matched the vaccine regex
                           (used to drop it from the covid_excluded window,
                           identical rule to collect_window_pids)."""
        # corpus-wide neg-control existence counters (assert ground truth)
        for pt in neg_pts_present:
            self.neg_event_corpus[pt] += 1
        # precompute which families this report triggers (>=1 member present)
        fam_hit = {}
        for fam, pts in ENDPOINT_FAMILIES.items():
            hit = False
            for t in pts:
                if t in endpoint_pts_present:
                    hit = True
                    break
            fam_hit[fam] = hit
        for w in WINDOWS:
            if not in_window(year, q, w):
                continue
            if w == "covid_excluded" and is_vaccine_report:
                continue
            self.bg_total[w] += 1
            fe = self.bg_fam_event[w]
            for fam in ENDPOINT_FAMILIES:
                if fam_hit[fam]:
                    fe[fam] += 1


# ==========================================================================
# PASS 2: single stream over DRUG/REAC/INDI of surviving reports.
# Builds the small cohort (full detail) + the background aggregate counters
# in ONE walk per quarter. Never stores per-report detail for non-cohort
# reports. DRUG is buffered for survivors of the CURRENT quarter only (so we
# know cohort membership before reading that quarter's REAC/INDI), then freed.
# ==========================================================================
def process_quarter_pass2(zip_path, keep_pids, survivor_demo,
                          cohort, bg):
    """keep_pids: set of surviving primaryids (whole corpus).
    survivor_demo: dict pid -> (year, q, age_or_None, sex_char) for survivors.
    cohort: dict pid -> CohortReport (relevant-drug reports only) -- mutated.
    bg: BackgroundAgg -- mutated.

    CRITICAL ORDERING (root-cause fix): ALL three tables are read into
    per-quarter raw buffers and the ZipFile is CLOSED *before* any regex runs.
    Running match_drugs() / VACCINE_PT_RE / DEMENTIA_INDI_RE while a
    zipfile/zlib decompression object was still open intermittently raised
    'RuntimeError: internal error in regular expression engine' on Windows
    CPython 3.10.11 -- nondeterministic, crash quarter moved between runs, the
    same drugtext matched fine in isolation (0/419272), `re` survived 3,000,000
    standalone searches, and the verified arm (which only ever runs regex in
    finalize(), with NO zip open) never crashed. So the trigger is regex
    executing concurrently with a live decompressor's heap state, not the
    pattern or the input. Read-all-then-close-then-match removes the overlap.
    Buffers are bounded by ONE quarter's survivor rows (freed at return), so the
    lean memory model is preserved."""
    year, q, z, members = _quarter_members(zip_path)

    # ---- READ PHASE: pull raw bytes/rows for survivors into bounded per-quarter
    #      buffers. NO regex here -- only set membership / index work. ----

    # DRUG: concatenated drug string per surviving pid (for cohort decision)
    drug_parts_q = defaultdict(list)
    h, rows = _iter_table_rows(z, members["DRUG"])
    i_pid = _col_idx(h, "primaryid")
    i_dn = _col_idx(h, "drugname")
    i_ai = _col_idx(h, "prod_ai")
    for r in rows:
        if i_pid is None or i_pid >= len(r):
            continue
        pid = r[i_pid].strip()
        if not pid or pid not in keep_pids:
            continue
        dn = r[i_dn].strip().upper() if i_dn is not None and i_dn < len(r) else ""
        ai = r[i_ai].strip().upper() if i_ai is not None and i_ai < len(r) else ""
        drug_parts_q[pid].append(dn + " " + ai)

    # REAC: per surviving pid, keep endpoint PTs + neg-control PTs (exact set
    # membership, no regex) and the RAW pt strings only when a vaccine substring
    # is plausibly needed. We defer the VACCINE regex to the match phase, so we
    # collect all raw REAC PTs per surviving pid here. To stay bounded we keep
    # raw PTs only for survivors (one quarter). This is a handful of short
    # strings per report.
    reac_endpoint = defaultdict(set)   # pid -> endpoint PTs present (exact)
    reac_neg = defaultdict(set)        # pid -> neg-control PTs present (exact)
    reac_raw = defaultdict(list)       # pid -> [raw PT, ...] (for vaccine regex)
    h, rows = _iter_table_rows(z, members["REAC"])
    i_pid = _col_idx(h, "primaryid")
    i_pt = _col_idx(h, "pt")
    for r in rows:
        if i_pid is None or i_pid >= len(r):
            continue
        pid = r[i_pid].strip()
        if not pid or pid not in keep_pids:
            continue
        pt = r[i_pt].strip().upper() if i_pt is not None and i_pt < len(r) else ""
        if not pt:
            continue
        if pt in ALL_ENDPOINT_SET:
            reac_endpoint[pid].add(pt)
        if pt in NEG_CONTROL_EVENT_SET:
            reac_neg[pid].add(pt)
        reac_raw[pid].append(pt)

    # INDI: raw indi PTs per surviving pid (for vaccine + dementia regex later)
    indi_raw = defaultdict(list)       # pid -> [raw INDI_PT, ...]
    h, rows = _iter_table_rows(z, members["INDI"])
    i_pid = _col_idx(h, "primaryid")
    i_ipt = _col_idx(h, "indi_pt")
    for r in rows:
        if i_pid is None or i_pid >= len(r):
            continue
        pid = r[i_pid].strip()
        if not pid or pid not in keep_pids:
            continue
        ipt = r[i_ipt].strip().upper() if i_ipt is not None and i_ipt < len(r) else ""
        if not ipt:
            continue
        indi_raw[pid].append(ipt)

    # *** CLOSE THE ZIP BEFORE ANY REGEX RUNS *** (the fix)
    z.close()
    z = None

    # ---- MATCH PHASE: all regex now runs with NO open decompressor. ----

    # cohort membership via match_drugs on the buffered drug strings
    cohort_pids_q = {}     # pid -> drug_hits (frozenset of COHORT_DRUG_KEYS)
    for pid, parts in drug_parts_q.items():
        drugtext = " | ".join(parts)
        hits = match_drugs(drugtext)
        cohort_hits = hits & COHORT_DRUG_KEYS
        if cohort_hits:
            cohort_pids_q[pid] = frozenset(cohort_hits)
    drug_parts_q = None
    cohort_set_q = set(cohort_pids_q.keys())

    # instantiate cohort reports (age/sex AND survivor quarter from PASS-1 tuple)
    # FIX 20260619: the cohort report's window MUST use the SURVIVOR quarter
    # (_sy,_sq from dedup), NOT the loop quarter (year,q) which is merely the
    # last quarterly file this pid appears in. Using year,q mis-assigned the
    # pre_warning / covid_excluded windows (b/d cell off-by-one); R already used
    # the survivor quarter. all/late windows unaffected (window value is
    # irrelevant to all-window membership). Confirmed against the R implementation.
    for pid, hits in cohort_pids_q.items():
        sd = survivor_demo.get(pid)
        if sd is not None:
            _sy, _sq, sage, ssex = sd
        else:
            _sy, _sq, sage, ssex = year, q, None, ""
        cr = CohortReport(pid, _sy, _sq, sage, ssex)
        cr.drug_hits = hits
        cohort[pid] = cr

    # vaccine flag (whole corpus, covid_excluded rule): REAC or INDI matches
    vaccine_seen = set()
    for pid, pts in reac_raw.items():
        for pt in pts:
            if VACCINE_PT_RE.search(pt):
                vaccine_seen.add(pid)
                break
    indi_vaccine = set()
    for pid, ipts in indi_raw.items():
        for ipt in ipts:
            if VACCINE_PT_RE.search(ipt):
                indi_vaccine.add(pid)
                break

    # cohort INDI set + dementia gate (cohort reports only)
    for pid in cohort_set_q:
        cr = cohort.get(pid)
        if cr is None:
            continue
        for ipt in indi_raw.get(pid, ()):
            cr.indis.add(ipt)
            if DEMENTIA_INDI_RE.search(ipt):
                cr.is_dementia = True

    # fold cohort REAC detail (endpoint + neg PTs) into cohort reports
    for pid in cohort_set_q:
        cr = cohort.get(pid)
        if cr is None:
            continue
        if pid in reac_endpoint:
            cr.endpoint_pts |= reac_endpoint[pid]
        if pid in reac_neg:
            cr.neg_event_pts |= reac_neg[pid]

    # The background aggregate fold (bg.add_report for EVERY surviving report
    # whose survivor quarter is this quarter) is done by the CALLER, which owns
    # the survivor_demo map and can enumerate exactly the survivors of this
    # quarter -- including survivors with NO drug/reac/indi rows (they still
    # count toward bg_total denominators). We return the per-quarter PT /
    # vaccine lookups the caller needs for that fold. reac_raw/indi_raw are
    # dropped here (not returned) -> freed at quarter end. year/q are returned
    # so the caller never reopens the zip just to learn the quarter.
    return year, q, reac_endpoint, reac_neg, vaccine_seen, indi_vaccine


# ==========================================================================
# Statistics -- VERBATIM
# ==========================================================================
def ror_with_ci(a, b, c, d):
    if d < 0 or b < 0 or a < 0 or c < 0:
        return None
    used_haldane = False
    if min(a, b, c, d) == 0:
        a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        used_haldane = True
    ror = (a * d) / (b * c)
    se = math.sqrt(1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d)
    z = 1.959963984540054
    lo = math.exp(math.log(ror) - z * se)
    hi = math.exp(math.log(ror) + z * se)
    chi = abs(math.log(ror)) / se
    p = math.erfc(chi / math.sqrt(2.0))
    return ror, lo, hi, p, used_haldane


def bh_fdr(pvals):
    m = len(pvals)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda i: pvals[i])
    adj = [0.0] * m
    prev = 1.0
    for rank in range(m - 1, -1, -1):
        i = order[rank]
        val = pvals[i] * m / (rank + 1)
        prev = min(prev, val)
        adj[i] = min(prev, 1.0)
    return adj


# ---- exact mid-p conditional CI -- VERBATIM ----
def _log_binom(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return (math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1))


def _nchg_logpmf(k, n1, n2, m1, log_psi):
    return _log_binom(n1, k) + _log_binom(n2, m1 - k) + k * log_psi


def _nchg_support(n1, n2, m1):
    lo = max(0, m1 - n2)
    hi = min(n1, m1)
    return lo, hi


def _nchg_cdf_terms(n1, n2, m1, log_psi):
    lo, hi = _nchg_support(n1, n2, m1)
    logs = {}
    mx = float("-inf")
    for k in range(lo, hi + 1):
        lp = _nchg_logpmf(k, n1, n2, m1, log_psi)
        logs[k] = lp
        if lp > mx:
            mx = lp
    tot = 0.0
    for k in logs:
        tot += math.exp(logs[k] - mx)
    ltot = mx + math.log(tot)
    return {k: math.exp(logs[k] - ltot) for k in logs}


def fisher_midp_or_ci(a, b, c, d, alpha=0.05, midp=True):
    n1 = a + b
    n2 = c + d
    m1 = a + c
    N = a + b + c + d
    if n1 == 0 or n2 == 0 or m1 == 0 or (b + d) == 0 or N == 0:
        orpt = None
        return orpt, 0.0, float("inf")
    lo_k, hi_k = _nchg_support(n1, n2, m1)

    def _tail_le(log_psi):
        probs = _nchg_cdf_terms(n1, n2, m1, log_psi)
        s = sum(probs[k] for k in probs if k <= a)
        if midp:
            s -= 0.5 * probs.get(a, 0.0)
        return s

    def _tail_ge(log_psi):
        probs = _nchg_cdf_terms(n1, n2, m1, log_psi)
        s = sum(probs[k] for k in probs if k >= a)
        if midp:
            s -= 0.5 * probs.get(a, 0.0)
        return s

    target = alpha / 2.0
    if a <= lo_k:
        lo = 0.0
    else:
        f = lambda lp: _tail_ge(lp) - target
        lo_lp, hi_lp = -50.0, 50.0
        flo = f(lo_lp)
        if flo > 0:
            lo = 0.0
        else:
            for _ in range(200):
                mid = 0.5 * (lo_lp + hi_lp)
                if f(mid) < 0:
                    lo_lp = mid
                else:
                    hi_lp = mid
            lo = math.exp(0.5 * (lo_lp + hi_lp))
    if a >= hi_k:
        hi = float("inf")
    else:
        f = lambda lp: _tail_le(lp) - target
        lo_lp, hi_lp = -50.0, 50.0
        fhi = f(hi_lp)
        if fhi > 0:
            hi = float("inf")
        else:
            for _ in range(200):
                mid = 0.5 * (lo_lp + hi_lp)
                if f(mid) > 0:
                    lo_lp = mid
                else:
                    hi_lp = mid
            hi = math.exp(0.5 * (lo_lp + hi_lp))
    aa, bb, cc, dd = a, b, c, d
    if min(aa, bb, cc, dd) == 0:
        aa, bb, cc, dd = aa + 0.5, bb + 0.5, cc + 0.5, dd + 0.5
    orpt = (aa * dd) / (bb * cc)
    return orpt, lo, hi


# ==========================================================================
# Cohort-side helpers (operate on the small list of CohortReport objects)
# ==========================================================================
def cr_has_drug(cr, drug):
    return drug in cr.drug_hits


def cr_has_chei_class(cr):
    for drug in CHEI_CLASS:
        if drug in cr.drug_hits:
            return True
    return False


def cr_event(cr, pts_set, exclude_pt=None):
    """True if this cohort report has any endpoint PT in pts_set (drop
    exclude_pt). cr.endpoint_pts already holds only endpoint PTs."""
    for t in cr.endpoint_pts:
        if t == exclude_pt:
            continue
        if t in pts_set:
            return True
    return False


def cr_neg_event(cr, npt):
    return npt in cr.neg_event_pts


def cr_in_window(cr, window, is_vaccine):
    if not in_window(cr.year, cr.q, window):
        return False
    if window == "covid_excluded" and is_vaccine:
        return False
    return True


def age_band(a):
    if a is None:
        return None
    if a < 65:
        return "lt65"
    if a < 75:
        return "65_74"
    return "ge75"


AGE_BANDS = ["lt65", "65_74", "ge75"]
SEX_LEVELS = ["M", "F"]
CROSS_STRATA = ["age_%s_sex_%s" % (ab, sx)
                for ab in AGE_BANDS for sx in SEX_LEVELS]


def cr_in_stratum(cr, stratum):
    if stratum is None or stratum == "all":
        return True
    if stratum.startswith("age_") and "_sex_" in stratum:
        body = stratum[len("age_"):]
        sex_tag = "_sex_"
        i = body.rfind(sex_tag)
        ab = body[:i]
        sx = body[i + len(sex_tag):]
        if age_band(cr.age) != ab:
            return False
        return cr.sex == sx
    raise ValueError("unknown stratum: %s" % stratum)


# ==========================================================================
# 2x2 builders over the cohort list (head-to-head: C1/C2/class/CHEI/strata/LOO)
# Each builder filters the cohort by window/stratum/indication on the fly.
# Numerically identical to the verified arm's builders restricted to the cohort
# (the verified builders also only ever count reports mentioning exposure OR
# comparator, all of which are in our cohort by construction).
# ==========================================================================
def build_2x2_comparator(cohort_list, vaccine_set, window, exposure, comparator,
                         pts_set, exclude_pt=None, indication_restricted=False,
                         stratum=None):
    a = b = c = d = 0
    for cr in cohort_list:
        has_exp = cr_has_drug(cr, exposure)
        has_cmp = cr_has_drug(cr, comparator)
        if not (has_exp or has_cmp):
            continue
        if not cr_in_window(cr, window, cr.pid in vaccine_set):
            continue
        if stratum is not None and not cr_in_stratum(cr, stratum):
            continue
        if indication_restricted and not cr.is_dementia:
            continue
        ev = cr_event(cr, pts_set, exclude_pt=exclude_pt)
        if has_exp:
            if ev:
                a += 1
            else:
                b += 1
        else:
            if ev:
                c += 1
            else:
                d += 1
    return a, b, c, d


def build_2x2_chei_class(cohort_list, vaccine_set, window, pts_set,
                         exclude_pt=None, indication_restricted=False):
    a = b = c = d = 0
    for cr in cohort_list:
        has_chei = cr_has_chei_class(cr)
        has_mem = cr_has_drug(cr, COMPARATOR)
        if not (has_chei or has_mem):
            continue
        if not cr_in_window(cr, window, cr.pid in vaccine_set):
            continue
        if indication_restricted and not cr.is_dementia:
            continue
        ev = cr_event(cr, pts_set, exclude_pt=exclude_pt)
        if has_chei:
            if ev:
                a += 1
            else:
                b += 1
        else:
            if ev:
                c += 1
            else:
                d += 1
    return a, b, c, d


def build_2x2_background(cohort_list, vaccine_set, window, exposure, family,
                         bg):
    """C3 classic ROR vs whole-database background, reconstructed from
    aggregate counters:
      a = exposure & event       (from cohort, exposure-arm in window)
      b = exposure & no-event    (from cohort)
      total_event = bg_fam_event[window][family]  (whole corpus)
      total       = bg_total[window]              (whole corpus)
      c = total_event - a        (non-exposure & event)
      d = total - a - b - c      (non-exposure & no-event)
    Identical to the verified build_2x2_background which scanned all reports;
    here exposure reports live in the cohort and everything else is captured by
    the corpus counters (exposure reports were ALSO folded into bg, so we
    subtract a/b back out)."""
    pts_set = set(ENDPOINT_FAMILIES[family])
    a = b = 0
    for cr in cohort_list:
        if not cr_has_drug(cr, exposure):
            continue
        if not cr_in_window(cr, window, cr.pid in vaccine_set):
            continue
        ev = cr_event(cr, pts_set)
        if ev:
            a += 1
        else:
            b += 1
    total = bg.bg_total[window]
    total_event = bg.bg_fam_event[window][family]
    c = total_event - a
    d = total - a - b - c
    return a, b, c, d


def make_ror_row(comparator_tag, exposure, comparator, family, window, stratum,
                 a, b, c, d, extra=None, in_fdr=True):
    res = ror_with_ci(a, b, c, d)
    row = {
        "comparator": comparator_tag,
        "exposure": exposure,
        "vs": comparator,
        "family": family,
        "window": window,
        "stratum": stratum if stratum else "all",
        "a": a, "b": b, "c": c, "d": d,
        "in_fdr": 1 if in_fdr else 0,
    }
    if res is None:
        row.update({"ror": "", "ci_lo": "", "ci_hi": "", "p": "",
                    "haldane": "", "skipped": "negative_d_guard"})
    else:
        ror, lo, hi, p, hald = res
        row.update({"ror": round(ror, 4), "ci_lo": round(lo, 4),
                    "ci_hi": round(hi, 4), "p": p, "haldane": int(hald),
                    "skipped": ""})
    if extra:
        row.update(extra)
    return row


# ==========================================================================
# Per-PT raw counts / per-PT 2x2 over cohort -- VERBATIM logic
# ==========================================================================
def per_pt_counts_cohort(cohort_list, drug):
    counts = {pt: 0 for pt in ALL_ENDPOINT_PTS}
    for cr in cohort_list:
        if not cr_has_drug(cr, drug):
            continue
        for pt in cr.endpoint_pts:
            if pt in counts:
                counts[pt] += 1
    return counts


def per_pt_counts_chei(cohort_list):
    counts = {pt: 0 for pt in ALL_ENDPOINT_PTS}
    for cr in cohort_list:
        if not cr_has_chei_class(cr):
            continue
        for pt in cr.endpoint_pts:
            if pt in counts:
                counts[pt] += 1
    return counts


def per_pt_2x2_h2h(cohort_list, exposure_mode, pts):
    def _exp(cr):
        if exposure_mode == "chei_class":
            return cr_has_chei_class(cr)
        return cr_has_drug(cr, exposure_mode)
    out = {}
    for pt in pts:
        a = b = c = d = 0
        for cr in cohort_list:
            has_exp = _exp(cr)
            has_mem = cr_has_drug(cr, COMPARATOR)
            if not (has_exp or has_mem):
                continue
            ev = pt in cr.endpoint_pts
            if has_exp:
                if ev:
                    a += 1
                else:
                    b += 1
            else:
                if ev:
                    c += 1
                else:
                    d += 1
        out[pt] = (a, b, c, d)
    return out


# ==========================================================================
# CSV writer -- VERBATIM
# ==========================================================================
def write_csv(path, rows, fieldnames):
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fieldnames})


# ==========================================================================
# Lean streaming build: PASS1 survivor map, PASS2 single stream.
# Returns (cohort_list, vaccine_set, bg, n_unique, census).
# ==========================================================================
def build_lean(zip_paths):
    # ---- PASS 1: DEMO survivor map. ONE whole-corpus dict (no separate age/sex
    #      side dicts). best[caseid] = (fda_int, pid_int, pid, year, q, age, sex)
    best = {}
    for zp in zip_paths:
        n = scan_demo_quarter(zp, best)
        print("  [pass1] %s: demo_rows=%d running_cases=%d" %
              (os.path.basename(zp), n, len(best)))

    # Collapse the CASEID-keyed survivor map into a single PID-keyed demo map
    # AND a per-quarter survivor index (for the O(N) background fold). DRAIN
    # `best` with popitem() as we go so the old and new structures never both
    # hold the full corpus at once (that transient double was the lean peak --
    # measured ~1.07 GB on smoke vs ~0.52 GB steady). keep_pids IS the
    # survivor_demo dict (membership via `in`), so we never build a 3rd
    # whole-corpus set.
    survivor_demo = {}                 # pid -> (year, q, age_or_None, sex_char)
    survivors_by_q = defaultdict(list) # (year,q) -> [pid, ...]  for bg fold
    while best:
        cid, tup = best.popitem()
        fda_int, pid_int, year, q, age_yr, sex_ch = tup
        pid = str(pid_int)             # lossless: FAERS primaryids are numeric
        survivor_demo[pid] = (year, q, age_yr, sex_ch)
        survivors_by_q[(year, q)].append(pid)
    keep_pids = survivor_demo            # dict supports `pid in keep_pids`
    n_unique = len(survivor_demo)
    del best

    # ---- PASS 2: single stream over DRUG/REAC/INDI per quarter ----
    cohort = {}                 # pid -> CohortReport (relevant-drug reports)
    bg = BackgroundAgg()
    vaccine_all = set()         # survivor pids flagged vaccine (whole corpus)
    for zp in zip_paths:
        (zyear, zq, reac_endpoint, reac_neg,
         vaccine_seen, indi_vaccine) = process_quarter_pass2(
            zp, keep_pids, survivor_demo, cohort, bg)

        # vaccine flag union for this quarter's reports
        q_vaccine = vaccine_seen | indi_vaccine
        vaccine_all |= q_vaccine

        # Fold EVERY surviving report whose SURVIVOR quarter is this quarter
        # into the background aggregate (incl. survivors with no relevant PTs,
        # which contribute to denominators only). O(survivors-of-this-quarter)
        # via the prebuilt index -- not O(whole corpus) per quarter. Matches the
        # verified arm, which folds all case_meta into the background. year/q
        # come back from pass2 -> no zip reopen here.
        for pid in survivors_by_q.get((zyear, zq), ()):
            ep = reac_endpoint.get(pid, ())
            ng = reac_neg.get(pid, ())
            is_vax = pid in q_vaccine
            bg.add_report(zyear, zq, ep, ng, is_vax)
        print("  [pass2] %s folded (cohort_so_far=%d)" %
              (os.path.basename(zp), len(cohort)))

    cohort_list = list(cohort.values())

    # exposure census (cohort-side counts, identical definition to verified arm)
    census = {
        "donepezil": sum(1 for cr in cohort_list if cr_has_drug(cr, "donepezil")),
        "memantine": sum(1 for cr in cohort_list if cr_has_drug(cr, "memantine")),
        "rivastigmine": sum(1 for cr in cohort_list
                            if cr_has_drug(cr, "rivastigmine")),
        "galantamine": sum(1 for cr in cohort_list
                           if cr_has_drug(cr, "galantamine")),
    }
    return cohort_list, vaccine_all, bg, n_unique, census


# ==========================================================================
# Main
# ==========================================================================
def main():
    check_inputs()
    ap = argparse.ArgumentParser()
    ap.add_argument("--zips", type=int, default=0,
                    help="run only first N zips (0 = all)")
    args = ap.parse_args()

    global _TRACEMALLOC_ON
    try:
        import tracemalloc as _tm
        globals()["tracemalloc"] = _tm
        _tm.start()
        _TRACEMALLOC_ON = True
    except Exception:
        _TRACEMALLOC_ON = False

    os.makedirs(RESULTS_DIR, exist_ok=True)

    n_terms, _present = build_assert_event_terms()
    print("[assert] endpoint PTs present in pt_scan: %d/%d OK" %
          (n_terms, len(ALL_ENDPOINT_PTS)))

    zips = list_zips()
    if args.zips and args.zips > 0:
        zips = zips[:args.zips]
    print("[load] %d zip(s): %s%s" % (
        len(zips), ", ".join(zips[:4]), " ..." if len(zips) > 4 else ""))

    zip_paths = [os.path.join(FAERS_RAW, zf) for zf in zips]
    (cohort_list, vaccine_set, bg, n_unique,
     census) = build_lean(zip_paths)
    print("[dedup] %d unique reports (post case-level dedup)" % n_unique)
    print("[cohort] %d relevant-drug reports retained in full detail" %
          len(cohort_list))

    # ---- build-time assert: neg-control EVENT PTs exist in REAC corpus ----
    nc_event_seen = dict(bg.neg_event_corpus)
    missing = [pt for pt in NEG_CONTROL_EVENT_PTS if nc_event_seen.get(pt, 0) == 0]
    if missing:
        raise SystemExit(
            "BUILD-TIME ASSERT FAILED: negative-control event PT(s) not present "
            "in FAERS REAC corpus: %s" % missing)
    print("[assert] neg-control event PTs present in FAERS REAC corpus: %s OK" %
          ", ".join("%s=%d" % (k, nc_event_seen[k]) for k in NEG_CONTROL_EVENT_PTS))

    n_don = census["donepezil"]; n_mem = census["memantine"]
    n_riv = census["rivastigmine"]; n_gal = census["galantamine"]
    print("[census] donepezil=%d memantine=%d rivastigmine=%d galantamine=%d" %
          (n_don, n_mem, n_riv, n_gal))

    # precompute family PT sets
    FAM_SET = {f: set(pts) for f, pts in ENDPOINT_FAMILIES.items()}

    all_rows = []
    main_pvals = []

    # ---------- C1: donepezil vs memantine ----------
    c1_rows = []
    for window in WINDOWS:
        for fam in ENDPOINT_FAMILIES:
            a, b, c, d = build_2x2_comparator(
                cohort_list, vaccine_set, window, MAIN_EXPOSURE, COMPARATOR,
                FAM_SET[fam])
            row = make_ror_row("C1", MAIN_EXPOSURE, COMPARATOR, fam, window,
                               "all", a, b, c, d)
            c1_rows.append(row); all_rows.append(row)

    # ---------- C2: indication-restricted ----------
    c2_rows = []
    for window in WINDOWS:
        for fam in ENDPOINT_FAMILIES:
            a, b, c, d = build_2x2_comparator(
                cohort_list, vaccine_set, window, MAIN_EXPOSURE, COMPARATOR,
                FAM_SET[fam], indication_restricted=True)
            row = make_ror_row("C2", MAIN_EXPOSURE, COMPARATOR, fam, window,
                               "all", a, b, c, d)
            c2_rows.append(row); all_rows.append(row)

    # ---------- C3: vs whole-database background ----------
    c3_rows = []
    for window in WINDOWS:
        for fam in ENDPOINT_FAMILIES:
            a, b, c, d = build_2x2_background(
                cohort_list, vaccine_set, window, MAIN_EXPOSURE, fam, bg)
            row = make_ror_row("C3", MAIN_EXPOSURE, "background", fam, window,
                               "all", a, b, c, d)
            c3_rows.append(row); all_rows.append(row)

    # ---------- class robustness: rivastigmine / galantamine ----------
    class_rows = []
    for drug in ("rivastigmine", "galantamine"):
        for fam in ENDPOINT_FAMILIES:
            a, b, c, d = build_2x2_comparator(
                cohort_list, vaccine_set, "all", drug, COMPARATOR, FAM_SET[fam])
            r1 = make_ror_row("C1", drug, COMPARATOR, fam, "all", "all",
                              a, b, c, d)
            class_rows.append(r1); all_rows.append(r1)
            a, b, c, d = build_2x2_background(
                cohort_list, vaccine_set, "all", drug, fam, bg)
            r3 = make_ror_row("C3", drug, "background", fam, "all", "all",
                              a, b, c, d)
            class_rows.append(r3); all_rows.append(r3)

    # ---------- CHEI CLASS vs memantine ----------
    chei_class_rows = []
    for window in WINDOWS:
        for fam in ENDPOINT_FAMILIES:
            a, b, c, d = build_2x2_chei_class(
                cohort_list, vaccine_set, window, FAM_SET[fam])
            row = make_ror_row("C1_CHEI", "chei_class", COMPARATOR, fam,
                               window, "all", a, b, c, d)
            chei_class_rows.append(row); all_rows.append(row)

    # ---------- strata: crossed age x sex ----------
    strata_rows = []
    for stratum in CROSS_STRATA:
        for fam in ("sexual", "combined_all"):
            a, b, c, d = build_2x2_comparator(
                cohort_list, vaccine_set, "all", MAIN_EXPOSURE, COMPARATOR,
                FAM_SET[fam], stratum=stratum)
            r = make_ror_row("C1", MAIN_EXPOSURE, COMPARATOR, fam, "all",
                             stratum, a, b, c, d, in_fdr=False)
            strata_rows.append(r); all_rows.append(r)

    # ---------- NEGATIVE CONTROLS -- NOT in FDR, own csv ----------
    neg_rows = []
    # (a) events: somatic PT as single-PT family, donepezil vs memantine.
    #     Head-to-head inside cohort using cr.neg_event_pts.
    for npt in NEG_CONTROL_EVENT_PTS:
        a = b = c = d = 0
        for cr in cohort_list:
            has_exp = cr_has_drug(cr, MAIN_EXPOSURE)
            has_cmp = cr_has_drug(cr, COMPARATOR)
            if not (has_exp or has_cmp):
                continue
            if not cr_in_window(cr, "all", cr.pid in vaccine_set):
                continue
            ev = cr_neg_event(cr, npt)
            if has_exp:
                if ev: a += 1
                else: b += 1
            else:
                if ev: c += 1
                else: d += 1
        r = make_ror_row("NC_EVENT", MAIN_EXPOSURE, COMPARATOR,
                         "neg_event", "all", "all", a, b, c, d, in_fdr=False,
                         extra={"control_target": npt, "control_type": "event"})
        neg_rows.append(r)
    # (b) drugs: metformin / atorvastatin vs memantine on sexual cluster
    for ndrug in NEG_CONTROL_DRUG_ALIASES:
        a, b, c, d = build_2x2_comparator(
            cohort_list, vaccine_set, "all", ndrug, COMPARATOR,
            FAM_SET["sexual"])
        r = make_ror_row("NC_DRUG", ndrug, COMPARATOR,
                         "sexual", "all", "all", a, b, c, d, in_fdr=False,
                         extra={"control_target": ndrug, "control_type": "drug"})
        neg_rows.append(r)

    # ---------- leave-one-PT-out on sexual cluster ----------
    loo_rows = []
    for pt in SEXUAL_CLUSTER:
        a, b, c, d = build_2x2_comparator(
            cohort_list, vaccine_set, "all", MAIN_EXPOSURE, COMPARATOR,
            FAM_SET["sexual"], exclude_pt=pt)
        r = make_ror_row("C1", MAIN_EXPOSURE, COMPARATOR, "sexual", "all",
                         "all", a, b, c, d, extra={"left_out_pt": pt})
        loo_rows.append(r)

    # ---------- BH-FDR across family-level MAIN tests only ----------
    def _in_fdr(r):
        return (r.get("in_fdr", 1) == 1 and r.get("skipped") == ""
                and r.get("p") != "")
    for r in all_rows:
        if _in_fdr(r):
            main_pvals.append(float(r["p"]))
    total_tests = len(main_pvals)
    adj = bh_fdr(main_pvals)
    ai = 0
    for r in all_rows:
        if _in_fdr(r):
            p_bh = adj[ai]
            r["p_bh_fdr"] = p_bh
            try:
                sig = (p_bh < 0.05 and float(r["ror"]) > 1.0
                       and float(r["ci_lo"]) > 1.0)
            except (TypeError, ValueError):
                sig = False
            r["significant_fdr05"] = int(sig)
            ai += 1
        else:
            r["p_bh_fdr"] = ""
            r["significant_fdr05"] = ""
    print("[fdr] total MAIN disproportionality tests (BH denominator): %d"
          % total_tests)

    # ---------- per-PT raw counts ----------
    don_counts = per_pt_counts_cohort(cohort_list, "donepezil")
    mem_counts = per_pt_counts_cohort(cohort_list, "memantine")
    riv_counts = per_pt_counts_cohort(cohort_list, "rivastigmine")
    gal_counts = per_pt_counts_cohort(cohort_list, "galantamine")
    chei_counts = per_pt_counts_chei(cohort_list)
    pt_rows = []
    for pt in ALL_ENDPOINT_PTS:
        fam = "sexual" if pt in SEXUAL_CLUSTER else "reward_impulse"
        pt_rows.append({
            "pt": pt, "family": fam,
            "donepezil": don_counts[pt], "memantine": mem_counts[pt],
            "rivastigmine": riv_counts[pt], "galantamine": gal_counts[pt],
            "chei_class": chei_counts[pt],
        })

    # ---------- exact mid-p CI (C1 main comparison) ----------
    exact_rows = []

    def _exact_row(exposure_mode, label, family, a, b, c, d):
        orpt, lo_mid, hi_mid = fisher_midp_or_ci(a, b, c, d, midp=True)
        _, lo_f, hi_f = fisher_midp_or_ci(a, b, c, d, midp=False)
        wald = ror_with_ci(a, b, c, d)
        return {
            "exposure": exposure_mode, "vs": COMPARATOR, "level": label,
            "family": family, "window": "all",
            "a": a, "b": b, "c": c, "d": d,
            "or_point": ("" if orpt is None else round(orpt, 4)),
            "wald_lo": ("" if wald is None else round(wald[1], 4)),
            "wald_hi": ("" if wald is None else round(wald[2], 4)),
            "fisher_midp_lo": round(lo_mid, 4),
            "fisher_midp_hi": (round(hi_mid, 4) if hi_mid != float("inf") else "inf"),
            "fisher_exact_lo": round(lo_f, 4),
            "fisher_exact_hi": (round(hi_f, 4) if hi_f != float("inf") else "inf"),
        }

    for mode in ("donepezil", "chei_class"):
        if mode == "chei_class":
            a, b, c, d = build_2x2_chei_class(
                cohort_list, vaccine_set, "all", FAM_SET["sexual"])
        else:
            a, b, c, d = build_2x2_comparator(
                cohort_list, vaccine_set, "all", mode, COMPARATOR,
                FAM_SET["sexual"])
        exact_rows.append(_exact_row(mode, "cluster", "sexual", a, b, c, d))
        pt2x2 = per_pt_2x2_h2h(cohort_list, mode, SEXUAL_CLUSTER)
        for pt in SEXUAL_CLUSTER:
            a, b, c, d = pt2x2[pt]
            exact_rows.append(_exact_row(mode, "PT:" + pt, "sexual", a, b, c, d))

    # ---------- small-cell sensitivity: c=0 / observed / c=2 ----------
    sens_rows = []
    for mode in ("donepezil", "chei_class"):
        if mode == "chei_class":
            a, b, c, d = build_2x2_chei_class(
                cohort_list, vaccine_set, "all", FAM_SET["sexual"])
        else:
            a, b, c, d = build_2x2_comparator(
                cohort_list, vaccine_set, "all", mode, COMPARATOR,
                FAM_SET["sexual"])
        c_obs = c
        n_cmp = c + d
        for c_alt in (0, c_obs, 2):
            d_alt = n_cmp - c_alt
            if d_alt < 0:
                continue
            wald = ror_with_ci(a, b, c_alt, d_alt)
            orpt, lo_mid, hi_mid = fisher_midp_or_ci(a, b, c_alt, d_alt, midp=True)
            sens_rows.append({
                "exposure": mode, "vs": COMPARATOR, "family": "sexual",
                "window": "all", "scenario": ("observed" if c_alt == c_obs
                                               else "c=%d" % c_alt),
                "a": a, "b": b, "c": c_alt, "d": d_alt,
                "ror": ("" if wald is None else round(wald[0], 4)),
                "wald_lo": ("" if wald is None else round(wald[1], 4)),
                "wald_hi": ("" if wald is None else round(wald[2], 4)),
                "fisher_midp_lo": round(lo_mid, 4),
                "fisher_midp_hi": (round(hi_mid, 4)
                                   if hi_mid != float("inf") else "inf"),
            })

    # ==================== write outputs ====================
    ror_fields = ["comparator", "exposure", "vs", "family", "window", "stratum",
                  "a", "b", "c", "d", "ror", "ci_lo", "ci_hi", "p",
                  "p_bh_fdr", "significant_fdr05", "haldane", "in_fdr", "skipped"]

    write_csv(os.path.join(RESULTS_DIR, "c1_donepezil_vs_memantine.csv"),
              c1_rows, ror_fields)
    write_csv(os.path.join(RESULTS_DIR, "c1_chei_class_vs_memantine.csv"),
              chei_class_rows, ror_fields)
    write_csv(os.path.join(RESULTS_DIR, "c2_indication_restricted.csv"),
              c2_rows, ror_fields)
    write_csv(os.path.join(RESULTS_DIR, "c3_background.csv"),
              c3_rows, ror_fields)
    write_csv(os.path.join(RESULTS_DIR, "class_robustness.csv"),
              class_rows, ror_fields)
    write_csv(os.path.join(RESULTS_DIR, "strata_age_sex.csv"),
              strata_rows, ror_fields)
    neg_fields = ror_fields + ["control_type", "control_target"]
    write_csv(os.path.join(RESULTS_DIR, "negative_controls.csv"),
              neg_rows, neg_fields)
    write_csv(os.path.join(RESULTS_DIR, "leave_one_pt_out.csv"),
              loo_rows, ror_fields + ["left_out_pt"])
    write_csv(os.path.join(RESULTS_DIR, "all_ror_tests.csv"),
              all_rows, ror_fields)
    exact_fields = ["exposure", "vs", "level", "family", "window",
                    "a", "b", "c", "d", "or_point", "wald_lo", "wald_hi",
                    "fisher_midp_lo", "fisher_midp_hi",
                    "fisher_exact_lo", "fisher_exact_hi"]
    write_csv(os.path.join(RESULTS_DIR, "c1_exact_ci.csv"),
              exact_rows, exact_fields)
    sens_fields = ["exposure", "vs", "family", "window", "scenario",
                   "a", "b", "c", "d", "ror", "wald_lo", "wald_hi",
                   "fisher_midp_lo", "fisher_midp_hi"]
    write_csv(os.path.join(RESULTS_DIR, "c1_smallcell_sensitivity.csv"),
              sens_rows, sens_fields)
    write_csv(os.path.join(RESULTS_DIR, "per_pt_raw_counts.csv"),
              pt_rows, ["pt", "family", "donepezil", "memantine",
                        "rivastigmine", "galantamine", "chei_class"])

    # ---- gate readouts ----
    c1_gate = None
    for r in c1_rows:
        if (r["comparator"] == "C1" and r["family"] == "sexual"
                and r["window"] == "all" and r["stratum"] == "all"):
            c1_gate = r
            break
    chei_gate = None
    for r in chei_class_rows:
        if (r["family"] == "sexual" and r["window"] == "all"
                and r["stratum"] == "all"):
            chei_gate = r
            break

    # ---- memory measurement + OOM extrapolation ----
    if _TRACEMALLOC_ON:
        cur_mem, peak_mem = tracemalloc.get_traced_memory()
    else:
        cur_mem, peak_mem = 0, 0
    peak_mb = peak_mem / (1024.0 * 1024.0)
    FULL_N = 15901334
    extrap_gb = (peak_mb * (FULL_N / float(n_unique)) / 1024.0) if n_unique else 0.0
    print("[mem] tracemalloc peak (smoke, %d reports): %.1f MB" %
          (n_unique, peak_mb))
    print("[mem] extrapolated full-corpus peak (%d reports): %.2f GB" %
          (FULL_N, extrap_gb))

    summary = {
        "arm": "python_lean",
        "seed": SEED,
        "python": sys.version.split()[0],
        "n_zips": len(zips),
        "zips": zips,
        "n_unique_reports": n_unique,
        "n_cohort_reports": len(cohort_list),
        "n_endpoint_pts": len(ALL_ENDPOINT_PTS),
        "sexual_cluster": SEXUAL_CLUSTER,
        "secondary_reward_impulse": SECONDARY_REWARD_IMPULSE,
        "exposure_main": MAIN_EXPOSURE,
        "exposure_class": CHEI_CLASS,
        "comparator": COMPARATOR,
        "exposure_census": census,
        "windows": WINDOWS,
        "families": list(ENDPOINT_FAMILIES.keys()),
        "total_disproportionality_tests": total_tests,
        "fdr_denominator_note": ("family-level only: C1/C2/C3 donepezil "
                                 "(3 fam x 4 win x 3 = 36) + class robustness "
                                 "(riva/gala x C1+C3 x 3 fam = 12) + CHEI-class "
                                 "(3 fam x 4 win = 12) = 60; strata/per-PT/LOO "
                                 "excluded"),
        "dedup_rule": "latest fda_dt per CASEID; tiebreak numeric max PRIMARYID",
        "architecture_note": ("LEAN single-stream: per-report detail only for "
                              "relevant-drug cohort; C3 background + neg-control "
                              "events via aggregate counters; whole corpus never "
                              "held per-report. Numbers identical to focus_chei.py."),
        "strata_definition": {
            "age_bands": AGE_BANDS,
            "sex_levels": SEX_LEVELS,
            "design": "crossed age x sex (v1.3 Y7); long table; NOT in FDR",
        },
        "negative_controls": {
            "event_pts": NEG_CONTROL_EVENT_PTS,
            "event_corpus_counts": nc_event_seen,
            "drug_aliases": list(NEG_CONTROL_DRUG_ALIASES.keys()),
            "rows": [
                {"control_type": r.get("control_type"),
                 "control_target": r.get("control_target"),
                 "exposure": r["exposure"], "vs": r["vs"],
                 "a": r["a"], "b": r["b"], "c": r["c"], "d": r["d"],
                 "ror": r.get("ror"), "ci_lo": r.get("ci_lo"),
                 "ci_hi": r.get("ci_hi")}
                for r in neg_rows
            ],
            "note": ("expected ROR ~ 1; in main FDR? NO. asserted against the "
                     "real FAERS REAC corpus."),
        },
        "c1_decisive_gate_sexual_all": c1_gate,
        "c1_chei_class_gate_sexual_all": chei_gate,
        "memory": {
            "tracemalloc_peak_mb_smoke": round(peak_mb, 2),
            "n_reports_smoke": n_unique,
            "full_corpus_n": FULL_N,
            "extrapolated_full_peak_gb": round(extrap_gb, 3),
            "method": "tracemalloc peak, linear extrapolation by report count",
        },
        "outputs": sorted(os.listdir(RESULTS_DIR)),
    }
    with open(os.path.join(RESULTS_DIR, "run_summary.json"), "w",
              encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, ensure_ascii=False)

    if c1_gate:
        print("[C1 GATE] donepezil vs memantine | sexual cluster | all window: "
              "a=%s b=%s c=%s d=%s ROR=%s CI=[%s,%s] p=%s haldane=%s" % (
                  c1_gate["a"], c1_gate["b"], c1_gate["c"], c1_gate["d"],
                  c1_gate["ror"], c1_gate["ci_lo"], c1_gate["ci_hi"],
                  c1_gate.get("p"), c1_gate["haldane"]))
    else:
        print("[C1 GATE] *** NOT PRODUCED ***")
    if chei_gate:
        print("[CHEI GATE] chei_class vs memantine | sexual cluster | all window: "
              "a=%s b=%s c=%s d=%s ROR=%s CI=[%s,%s] p=%s haldane=%s" % (
                  chei_gate["a"], chei_gate["b"], chei_gate["c"], chei_gate["d"],
                  chei_gate["ror"], chei_gate["ci_lo"], chei_gate["ci_hi"],
                  chei_gate.get("p"), chei_gate["haldane"]))
    else:
        print("[CHEI GATE] *** NOT PRODUCED ***")
    for r in neg_rows:
        print("[NEG-%s] %s vs %s | %s: a=%s b=%s c=%s d=%s ROR=%s CI=[%s,%s]" % (
            r.get("control_type", "?").upper(), r["exposure"], r["vs"],
            r.get("control_target"), r["a"], r["b"], r["c"], r["d"],
            r["ror"], r["ci_lo"], r["ci_hi"]))
    print("[done] outputs in %s" % RESULTS_DIR)
    return summary


if __name__ == "__main__":
    main()
