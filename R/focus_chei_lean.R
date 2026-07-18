#!/usr/bin/env Rscript
# ============================================================================
# focus_chei_lean.R -- LEAN architecture rebuild of focus_chei.R.
#
#   SAME numerical logic as focus_chei.R (smoke parity 308/308, numbers locked):
#   C1 donepezil vs memantine / C2 indication-restricted / C3 vs whole background
#   / CHEI class + class robustness / 17 endpoint PT / negative-control
#   event(Pneumonia,Rash,Hip fracture) + drug(metformin,atorvastatin) /
#   ROR + Wald + Haldane + negative-d guard + exact mid-p CI / BH-FDR family-level
#   m / four windows / crossed age(<65/65-74/>=75) x sex strata / leave-one-PT-out.
#   EVERY statistic byte-for-byte identical to focus_chei.R.
#
#   ONLY the data architecture changed (to kill OOM / segfault on the full
#   47-quarter corpus). The old arm built a per-report aggregate over the WHOLE
#   de-duplicated corpus (~15.9M reports) and held it in `dt`; C3 needed the
#   whole-DB background so everything was retained -> OOM.
#
#   LEAN strategy (single streaming pass over the 47 zips):
#     (a) COHORT = reports mentioning any of the 6 target drugs
#         (donepezil / rivastigmine / galantamine / memantine / metformin /
#          atorvastatin). Per-report detail (drug flags, endpoint+neg-event PT
#          flags, age, sex, dementia INDI, covid/vaccine, year/q) is kept ONLY
#          for these reports. Cohort is small (~1e5 even on full corpus).
#     (b) C3 whole-DB background + negative-control-event whole-DB denominators
#         are kept as SCALAR aggregate counters only -- NEVER a per-report table
#         over the whole corpus:
#           Nwin[w]          = total dedup reports in window w
#           Ewin[w, fam]     = dedup reports in window w with >=1 family PT
#           NCwin[w, npt]    = dedup reports in window w with neg-event PT npt
#         Each FAERS report's REAC rows all sit in its own quarter, so the
#         per-report family-event flag is computable within-quarter; the scalar
#         counters fold across quarters. No corpus-wide per-report rows ever
#         exist.
#     (c) Every 2x2 is built from the cohort + the scalar counters:
#           C3:  a,b from cohort(donepezil) ; c = Ewin[w,fam] - a ;
#                d = Nwin[w] - (a+b) - c.
#         Memory target: full-corpus working set < 2-3 GB (cohort + counters
#         + transient quarter tables only).
#
#   Dedup identical: survivor per CASEID = latest fda_dt, numeric max PRIMARYID
#   tiebreak. PT build-assert against meddra_pt_scan.json; neg-control somatic
#   event PT asserted against the real REAC corpus (counter > 0), as in v1.3.
#   R + data.table (cohort small -> no segfault).
#
# Usage:
#   Rscript focus_chei_lean.R --zips 8   # smoke (first 8 quarters)
#   Rscript focus_chei_lean.R            # full 47 quarters
# ============================================================================

suppressMessages(suppressWarnings(library(data.table)))

SEED <- 20260614L
set.seed(SEED)
options(stringsAsFactors = FALSE)

# ---- paths -----------------------------------------------------------------
# Repo-relative by default; override with the environment variables below to
# point at your own data tree. Run from the repository root.
REPO_ROOT   <- Sys.getenv("FAERS_REPO_ROOT", unset = ".")

# FAERS quarterly ZIP files. Not distributed here - download from the FDA.
FAERS_RAW   <- Sys.getenv("FAERS_DATA_ROOT",
                          unset = file.path(REPO_ROOT, "data", "faers_raw"))

# Curated MedDRA Preferred Term reference; shipped with the repository.
PT_SCAN     <- Sys.getenv("FAERS_PT_SCAN",
                          unset = file.path(REPO_ROOT, "data", "reference",
                                            "meddra_pt_scan.json"))

RESULTS_DIR <- Sys.getenv("FAERS_RESULTS_DIR",
                          unset = file.path(REPO_ROOT, "results", "R"))
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

if (!dir.exists(FAERS_RAW)) {
  stop(sprintf(paste0("FAERS quarterly files not found at: %s\n",
                      "Download them free of charge from the FDA and set ",
                      "FAERS_DATA_ROOT to that directory:\n",
                      "  https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html"),
               FAERS_RAW))
}
if (!file.exists(PT_SCAN)) {
  stop(sprintf("MedDRA PT reference not found at: %s", PT_SCAN))
}

# ============================================================================
# Endpoint definitions (uppercase exact match on REAC.pt) -- identical to arm
# ============================================================================
PRIMARY_CLUSTER <- c("HYPERSEXUALITY", "LIBIDO INCREASED",
                     "COMPULSIVE SEXUAL BEHAVIOUR")
SECONDARY_PTS <- c(
  "GAMBLING DISORDER", "PATHOLOGICAL GAMBLING", "GAMBLING",
  "COMPULSIVE SHOPPING", "BINGE EATING", "HYPERPHAGIA",
  "IMPULSE-CONTROL DISORDER", "DISINHIBITION", "COMPULSIONS",
  "IMPULSIVE BEHAVIOUR", "KLEPTOMANIA", "PYROMANIA",
  "TRICHOTILLOMANIA", "DOPAMINE DYSREGULATION SYNDROME"
)
ALL_PTS <- c(PRIMARY_CLUSTER, SECONDARY_PTS)   # 17 PTs (3 sexual + 14 secondary)
stopifnot(length(ALL_PTS) == 17L)

NEG_CONTROL_EVENT_PTS <- c("PNEUMONIA", "RASH", "HIP FRACTURE")
TRACKED_PTS <- c(ALL_PTS, NEG_CONTROL_EVENT_PTS)

ENDPOINT_FAMILIES <- list(
  sexual         = PRIMARY_CLUSTER,
  reward_impulse = SECONDARY_PTS,
  combined_all   = c(PRIMARY_CLUSTER, SECONDARY_PTS)
)

# ---- exposure / comparator / neg-control drug aliases ----------------------
DRUG_ALIASES <- list(
  donepezil    = c("donepezil", "aricept"),
  rivastigmine = c("rivastigmine", "exelon"),
  galantamine  = c("galantamine", "razadyne", "reminyl"),
  memantine    = c("memantine", "namenda"),
  metformin    = c("metformin", "glucophage"),
  atorvastatin = c("atorvastatin", "lipitor")
)
CHEI_DRUGS <- c("donepezil", "rivastigmine", "galantamine")
# COHORT drug set = ALL six drugs above (the only reports we keep detail for).
COHORT_DRUGS <- names(DRUG_ALIASES)

NEG_CONTROL_DRUG_ALIASES <- list(
  metformin    = c("metformin", "glucophage"),
  atorvastatin = c("atorvastatin", "lipitor")
)

DEMENTIA_INDI_RE <- "DEMENTIA|ALZHEIMER|COGNITIVE\\s+DISORDER|MEMORY\\s+IMPAIR"
VACCINE_PT_RE    <- "COVID|SARS-COV|VACCIN"

WINDOWS <- c("all", "pre_warning", "covid_excluded", "late")

# PT -> safe column key (identical to arm)
make_pt_key <- function(pt) {
  k <- tolower(pt)
  k <- gsub("[^a-z0-9]+", "_", k)
  k <- gsub("^_|_$", "", k)
  k
}

# ============================================================================
# Build-time assert: every endpoint PT present in meddra_pt_scan.json
# (identical logic to arm)
# ============================================================================
build_assert_pts <- function() {
  if (!requireNamespace("jsonlite", quietly = TRUE))
    stop("jsonlite required for build-time PT assert")
  scan <- jsonlite::fromJSON(PT_SCAN, simplifyVector = FALSE)
  present <- character(0)
  ct <- scan[["current_terms"]]
  if (!is.null(ct)) for (fam in names(ct)) {
    for (pt in names(ct[[fam]])) {
      cnt <- ct[[fam]][[pt]]
      if (!is.null(cnt) && is.numeric(cnt) && cnt > 0) present <- c(present, toupper(pt))
    }
  }
  cand <- scan[["candidates"]]
  if (!is.null(cand)) for (pt in names(cand)) {
    cnt <- cand[[pt]]
    if (!is.null(cnt) && is.numeric(cnt) && cnt > 0) present <- c(present, toupper(pt))
  }
  fz <- scan[["fuzzy_by_stem"]]
  if (!is.null(fz)) for (stem in names(fz)) {
    for (pair in fz[[stem]]) {
      if (length(pair) == 2 && is.numeric(pair[[2]]) && pair[[2]] > 0)
        present <- c(present, toupper(as.character(pair[[1]])))
    }
  }
  present <- unique(present)
  missing <- ALL_PTS[!(ALL_PTS %in% present)]
  if (length(missing) > 0)
    stop(sprintf("BUILD-TIME ASSERT FAILED: endpoint PTs absent from meddra_pt_scan.json: %s",
                 paste(missing, collapse = ", ")))
  cat(sprintf("[assert] endpoint PTs present in scan: %d/%d OK (17 PT gate)\n",
              length(ALL_PTS), length(ALL_PTS)))
  invisible(length(present))
}

# ============================================================================
# Alias regex (word-boundary, uppercase) -- identical to arm
# ============================================================================
compile_alias_re <- function(aliases) {
  parts <- vapply(aliases, function(a) {
    a <- toupper(trimws(a))
    esc <- gsub("([.\\\\+*?\\[\\]^$(){}|])", "\\\\\\1", a, perl = TRUE)
    esc <- gsub("\\s+", "\\\\s+", esc)
    esc <- gsub("\\\\-", "[-\\\\s]?", esc)
    esc
  }, character(1))
  sprintf("(?<![A-Z])(?:%s)(?![A-Z])", paste(parts, collapse = "|"))
}
DRUG_RE <- lapply(DRUG_ALIASES, compile_alias_re)

in_window <- function(year, q, window) {
  if (window == "all")            return(rep(TRUE, length(year)))
  if (window == "pre_warning")    return(year <= 2019L)
  if (window == "covid_excluded") return(!(year == 2020L | year == 2021L))
  if (window == "late")           return(year >= 2022L)
  stop("unknown window: ", window)
}

# ============================================================================
# FAERS quarter discovery / table reader -- identical to arm
# ============================================================================
list_zips <- function() {
  fns <- list.files(FAERS_RAW, pattern = "\\.zip$", full.names = FALSE)
  yq <- regmatches(fns, regexpr("(\\d{4})[qQ]([1-4])", fns))
  yr <- as.integer(substr(yq, 1, 4))
  qq <- as.integer(substr(yq, 6, 6))
  ord <- order(yr, qq)
  fns[ord]
}

read_faers_table <- function(zf, prefix) {
  members <- unzip(zf, list = TRUE)$Name
  bn <- toupper(basename(members))
  hit <- members[startsWith(bn, prefix) & endsWith(bn, ".TXT")]
  if (length(hit) == 0) return(NULL)
  con <- unz(zf, hit[1])
  dt <- tryCatch(
    fread(text = readLines(con, warn = FALSE, encoding = "latin1"),
          sep = "$", header = TRUE, quote = "", fill = TRUE,
          colClasses = "character", showProgress = FALSE,
          encoding = "Latin-1", na.strings = NULL),
    error = function(e) NULL,
    finally = try(close(con), silent = TRUE)
  )
  if (is.null(dt)) return(NULL)
  setnames(dt, tolower(trimws(names(dt))))
  dt
}

# ============================================================================
# PASS 1: DEMO-only streaming dedup survivor selection -- identical to arm.
#   survivor per CASEID = latest fda_dt; tiebreak numeric max PRIMARYID.
#   Carries age/sex strata + year/q for the survivor. (DEMO-only is already
#   lean: one row per report, no child explosion.)
# ============================================================================
pass1_dedup <- function(zip_paths) {
  best <- data.table(
    caseid = character(0), pid = character(0),
    fda = integer(0), pidnum = numeric(0),
    year = integer(0), q = integer(0),
    age_yr = numeric(0), sex = character(0)
  )
  for (zf in zip_paths) {
    qlab <- regmatches(basename(zf), regexpr("(\\d{4})[qQ]([1-4])", basename(zf)))
    yr <- as.integer(substr(qlab, 1, 4)); qq <- as.integer(substr(qlab, 6, 6))
    demo <- read_faers_table(zf, "DEMO")
    if (is.null(demo) || !"primaryid" %in% names(demo)) { rm(demo); gc(FALSE); next }

    pid <- trimws(demo[["primaryid"]])
    keep <- nzchar(pid)
    cid <- if ("caseid" %in% names(demo)) trimws(demo[["caseid"]]) else pid
    cid[!nzchar(cid)] <- pid[!nzchar(cid)]
    fda <- suppressWarnings(as.integer(if ("fda_dt" %in% names(demo)) trimws(demo[["fda_dt"]]) else "0"))
    fda[is.na(fda)] <- 0L
    pidnum <- suppressWarnings(as.numeric(pid)); pidnum[is.na(pidnum)] <- 0

    age_raw <- if ("age" %in% names(demo)) suppressWarnings(as.numeric(trimws(demo[["age"]]))) else NA_real_
    age_cod <- if ("age_cod" %in% names(demo)) toupper(trimws(demo[["age_cod"]])) else rep("", nrow(demo))
    mult <- rep(1, length(age_raw))
    mult[age_cod == "DEC"] <- 10
    mult[age_cod == "MON"] <- 1/12
    mult[age_cod == "WK"]  <- 1/52
    mult[age_cod == "DY"]  <- 1/365
    mult[age_cod == "HR"]  <- 1/8760
    age_yr <- age_raw * mult

    sex <- if ("sex" %in% names(demo)) toupper(trimws(demo[["sex"]])) else rep("", nrow(demo))
    sex[!(sex %in% c("M", "F"))] <- "U"

    cur <- data.table(caseid = cid, pid = pid, fda = fda, pidnum = pidnum,
                      year = yr, q = qq, age_yr = age_yr, sex = sex)[keep]
    rm(demo, pid, cid, fda, pidnum, age_raw, age_cod, age_yr, mult, sex, keep)

    best <- rbindlist(list(best, cur), use.names = TRUE)
    setorder(best, caseid, -fda, -pidnum)
    best <- best[, .SD[1L], by = caseid]
    rm(cur); gc(FALSE)
    cat(sprintf("  [pass1] %s: running_survivors=%d\n", basename(zf), nrow(best)))
  }
  setkey(best, pid)
  best
}

# ============================================================================
# PASS 2 (LEAN): single fold over DRUG/REAC/INDI.
#   For every surviving pid in the quarter:
#     - increment the SCALAR whole-DB counters Nwin / Ewin / NCwin
#       (the C3 background + neg-event denominators) -- no per-report rows.
#     - if the report mentions any COHORT drug, write ONE cohort detail row.
#   A report's REAC rows are all within its own quarter, so per-report
#   family-event / covid flags are computable within-quarter; only the cohort
#   detail rows survive past the quarter.
# ============================================================================
pass2_lean <- function(zip_paths, keep) {
  # keep: data.table keyed by pid, with year/q/age_yr/sex per survivor.
  keep_pids   <- keep$pid
  keepidx     <- keep[, .(pid, year, q, age_yr, sex)]
  setkey(keepidx, pid)

  fam_names <- names(ENDPOINT_FAMILIES)
  # scalar whole-DB counters -------------------------------------------------
  Nwin  <- setNames(rep(0L, length(WINDOWS)), WINDOWS)          # total in window
  Ewin  <- matrix(0L, nrow = length(WINDOWS), ncol = length(fam_names),
                  dimnames = list(WINDOWS, fam_names))          # event in window
  NCwin <- matrix(0L, nrow = length(WINDOWS), ncol = length(NEG_CONTROL_EVENT_PTS),
                  dimnames = list(WINDOWS, NEG_CONTROL_EVENT_PTS))

  # cohort detail accumulator (list of per-quarter data.tables) --------------
  cohort_chunks <- list()
  cc_n <- 0L

  pt_keys      <- vapply(TRACKED_PTS, make_pt_key, character(1))
  fam_pt_keys  <- lapply(ENDPOINT_FAMILIES, function(p) vapply(p, make_pt_key, character(1)))

  for (zf in zip_paths) {
    qlab <- regmatches(basename(zf), regexpr("(\\d{4})[qQ]([1-4])", basename(zf)))
    yr <- as.integer(substr(qlab, 1, 4)); qq <- as.integer(substr(qlab, 6, 6))

    # ---- which survivor pids belong to THIS quarter -----------------------
    qsurv <- keepidx[year == yr & q == qq]
    if (nrow(qsurv) == 0L) { cat(sprintf("  [pass2] %s folded (0 survivors)\n", basename(zf))); next }
    qpids <- qsurv$pid
    setkey(qsurv, pid)

    # per-report within-quarter accumulators, indexed over qsurv rows --------
    nq <- nrow(qsurv)
    # PT 0/1 flags for tracked PTs
    ptflag <- matrix(0L, nrow = nq, ncol = length(TRACKED_PTS),
                     dimnames = list(NULL, pt_keys))
    covidflag <- logical(nq)
    dementflag <- logical(nq)
    drugflag <- matrix(FALSE, nrow = nq, ncol = length(COHORT_DRUGS),
                       dimnames = list(NULL, COHORT_DRUGS))
    pid2row <- seq_len(nq); names(pid2row) <- qpids

    # ---- DRUG: cohort drug membership for kept pids (within quarter) -------
    drug <- read_faers_table(zf, "DRUG")
    if (!is.null(drug) && "primaryid" %in% names(drug)) {
      dpid <- trimws(drug[["primaryid"]])
      sel <- dpid %in% qpids
      if (any(sel)) {
        dn <- if ("drugname" %in% names(drug)) toupper(drug[["drugname"]]) else ""
        ai <- if ("prod_ai"  %in% names(drug)) toupper(drug[["prod_ai"]])  else ""
        dtext <- paste(dn, ai)
        dpsel <- dpid[sel]; dtsel <- dtext[sel]
        for (drugnm in COHORT_DRUGS) {
          hit <- grepl(DRUG_RE[[drugnm]], dtsel, perl = TRUE)
          if (any(hit)) {
            rows <- pid2row[unique(dpsel[hit])]
            drugflag[rows, drugnm] <- TRUE
          }
        }
        rm(dn, ai, dtext, dpsel, dtsel)
      }
      rm(dpid, sel)
    }
    rm(drug); gc(FALSE)

    # ---- REAC: tracked PT flags + covid flag (within quarter) -------------
    reac <- read_faers_table(zf, "REAC")
    if (!is.null(reac) && "primaryid" %in% names(reac) && "pt" %in% names(reac)) {
      rpid <- trimws(reac[["primaryid"]])
      rpt  <- toupper(trimws(reac[["pt"]]))
      inset <- rpid %in% qpids
      sel  <- inset & (rpt %in% TRACKED_PTS)
      if (any(sel)) {
        rps <- rpid[sel]; pts <- rpt[sel]
        for (i in seq_along(TRACKED_PTS)) {
          pt <- TRACKED_PTS[i]
          hp <- unique(rps[pts == pt])
          if (length(hp)) ptflag[pid2row[hp], i] <- 1L
        }
        rm(rps, pts)
      }
      cvsel <- inset & grepl(VACCINE_PT_RE, rpt, perl = TRUE)
      if (any(cvsel)) covidflag[pid2row[unique(rpid[cvsel])]] <- TRUE
      rm(rpid, rpt, sel, inset, cvsel)
    }
    rm(reac); gc(FALSE)

    # ---- INDI: dementia flag + covid flag (within quarter) ----------------
    indi <- read_faers_table(zf, "INDI")
    if (!is.null(indi) && "primaryid" %in% names(indi) && "indi_pt" %in% names(indi)) {
      ipid <- trimws(indi[["primaryid"]])
      ipt  <- toupper(trimws(indi[["indi_pt"]]))
      inset <- ipid %in% qpids
      sel  <- inset & grepl(DEMENTIA_INDI_RE, ipt, perl = TRUE)
      if (any(sel)) dementflag[pid2row[unique(ipid[sel])]] <- TRUE
      cvsel <- inset & grepl(VACCINE_PT_RE, ipt, perl = TRUE)
      if (any(cvsel)) covidflag[pid2row[unique(ipid[cvsel])]] <- TRUE
      rm(ipid, ipt, sel, inset, cvsel)
    }
    rm(indi); gc(FALSE)

    # ---- fold SCALAR whole-DB counters for this quarter -------------------
    #   window membership per report; covid_excluded also drops covid_vaccine.
    yr_v <- qsurv$year; q_v <- qsurv$q
    # family event flags (whole-DB) per report
    fam_event_q <- lapply(fam_pt_keys, function(keys) {
      if (length(keys) == 1L) ptflag[, keys] > 0L
      else (rowSums(ptflag[, keys, drop = FALSE]) > 0L)
    })
    nc_event_q <- lapply(NEG_CONTROL_EVENT_PTS, function(npt)
      ptflag[, make_pt_key(npt)] > 0L)
    names(nc_event_q) <- NEG_CONTROL_EVENT_PTS

    for (w in WINDOWS) {
      m <- in_window(yr_v, q_v, w)
      if (w == "covid_excluded") m <- m & !covidflag
      Nwin[w] <- Nwin[w] + sum(m)
      for (fam in fam_names) Ewin[w, fam] <- Ewin[w, fam] + sum(m & fam_event_q[[fam]])
      for (npt in NEG_CONTROL_EVENT_PTS)
        NCwin[w, npt] <- NCwin[w, npt] + sum(m & nc_event_q[[npt]])
    }

    # ---- emit cohort detail rows (only reports with any cohort drug) ------
    in_cohort <- rowSums(drugflag) > 0L
    if (any(in_cohort)) {
      idx <- which(in_cohort)
      chunk <- data.table(
        pid    = qsurv$pid[idx],
        year   = qsurv$year[idx],
        q      = qsurv$q[idx],
        age_yr = qsurv$age_yr[idx],
        sex    = qsurv$sex[idx],
        covid_vaccine = covidflag[idx],
        dementia_indi = dementflag[idx]
      )
      for (drugnm in COHORT_DRUGS)
        chunk[[paste0("drug_", drugnm)]] <- drugflag[idx, drugnm]
      for (i in seq_along(TRACKED_PTS))
        chunk[[paste0("pt_", pt_keys[i])]] <- ptflag[idx, i]
      cc_n <- cc_n + 1L
      cohort_chunks[[cc_n]] <- chunk
    }

    rm(ptflag, covidflag, dementflag, drugflag, pid2row, qsurv, qpids,
       fam_event_q, nc_event_q)
    gc(FALSE)
    cat(sprintf("  [pass2] %s folded (cohort+=%s)\n", basename(zf),
                if (any(in_cohort)) sum(in_cohort) else 0L))
  }

  cohort <- if (cc_n > 0L) rbindlist(cohort_chunks, use.names = TRUE)
            else data.table()
  rm(cohort_chunks); gc(FALSE)
  list(cohort = cohort, Nwin = Nwin, Ewin = Ewin, NCwin = NCwin)
}

# ============================================================================
# Statistics -- byte-for-byte identical to focus_chei.R
# ============================================================================
ror_ci <- function(a, b, c, d) {
  hald <- FALSE
  if (d < 0) return(list(ror = NA, lo = NA, hi = NA, p = NA, hald = FALSE, skip = TRUE))
  if (min(a, b, c, d) == 0) {
    a <- a + 0.5; b <- b + 0.5; c <- c + 0.5; d <- d + 0.5
    hald <- TRUE
  }
  ror <- (a * d) / (b * c)
  se  <- sqrt(1/a + 1/b + 1/c + 1/d)
  z   <- 1.959963984540054
  lo  <- exp(log(ror) - z * se)
  hi  <- exp(log(ror) + z * se)
  chi <- abs(log(ror)) / se
  p   <- 2 * pnorm(-chi)
  list(ror = ror, lo = lo, hi = hi, p = p, hald = hald, skip = FALSE)
}

bh_fdr <- function(p) {
  m <- length(p)
  if (m == 0) return(numeric(0))
  o <- order(p)
  adj <- numeric(m)
  prev <- 1
  for (rank in m:1) {
    i <- o[rank]
    val <- p[i] * m / rank
    prev <- min(prev, val)
    adj[i] <- min(prev, 1)
  }
  adj
}

fisher_exact_ci <- function(a, b, c, d, alpha = 0.05) {
  m <- matrix(c(a, b, c, d), nrow = 2, byrow = TRUE)
  ft <- tryCatch(fisher.test(m, conf.level = 1 - alpha), error = function(e) NULL)
  if (is.null(ft)) return(list(lo = NA_real_, hi = NA_real_, est = NA_real_))
  ci <- ft$conf.int
  list(lo = unname(ci[1]), hi = unname(ci[2]), est = unname(ft$estimate))
}

nchg_probs <- function(n1, n2, m1, log_psi) {
  lo <- max(0L, m1 - n2); hi <- min(n1, m1)
  ks <- lo:hi
  logc <- lchoose(n1, ks) + lchoose(n2, m1 - ks) + ks * log_psi
  mx <- max(logc)
  w <- exp(logc - mx)
  p <- w / sum(w)
  names(p) <- as.character(ks)
  p
}

fisher_midp_ci <- function(a, b, c, d, alpha = 0.05) {
  n1 <- a + b; n2 <- c + d; m1 <- a + c; N <- a + b + c + d
  if (n1 == 0 || n2 == 0 || m1 == 0 || (b + d) == 0 || N == 0)
    return(list(lo = 0, hi = Inf))
  lo_k <- max(0L, m1 - n2); hi_k <- min(n1, m1)
  target <- alpha / 2
  tail_ge <- function(lp) {
    p <- nchg_probs(n1, n2, m1, lp); ks <- as.integer(names(p))
    sum(p[ks >= a]) - 0.5 * p[[as.character(a)]]
  }
  tail_le <- function(lp) {
    p <- nchg_probs(n1, n2, m1, lp); ks <- as.integer(names(p))
    sum(p[ks <= a]) - 0.5 * p[[as.character(a)]]
  }
  if (a <= lo_k) {
    lo <- 0
  } else if (tail_ge(-50) > target) {
    lo <- 0
  } else {
    lp1 <- -50; lp2 <- 50
    for (i in 1:200) { mid <- (lp1 + lp2) / 2; if (tail_ge(mid) < target) lp1 <- mid else lp2 <- mid }
    lo <- exp((lp1 + lp2) / 2)
  }
  if (a >= hi_k) {
    hi <- Inf
  } else if (tail_le(50) > target) {
    hi <- Inf
  } else {
    lp1 <- -50; lp2 <- 50
    for (i in 1:200) { mid <- (lp1 + lp2) / 2; if (tail_le(mid) > target) lp1 <- mid else lp2 <- mid }
    hi <- exp((lp1 + lp2) / 2)
  }
  list(lo = lo, hi = hi)
}

# ============================================================================
# emit one MAIN result row (schema identical to arm)
# ============================================================================
emit <- function(acc, comparator, exposure, vs, family, window, stratum, cnt,
                 extra = NULL, in_fdr = TRUE) {
  st <- ror_ci(cnt["a"], cnt["b"], cnt["c"], cnt["d"])
  acc$n <- acc$n + 1L
  row <- data.table(
    comparator = comparator, exposure = exposure, vs = vs,
    family = family, window = window, stratum = stratum,
    a = as.integer(cnt["a"]), b = as.integer(cnt["b"]),
    c = as.integer(cnt["c"]), d = as.integer(cnt["d"]),
    ror = if (isTRUE(st$skip)) NA_real_ else round(st$ror, 4),
    ci_lo = if (isTRUE(st$skip)) NA_real_ else round(st$lo, 4),
    ci_hi = if (isTRUE(st$skip)) NA_real_ else round(st$hi, 4),
    p = if (isTRUE(st$skip)) NA_real_ else st$p,
    haldane = if (isTRUE(st$skip)) NA_integer_ else as.integer(st$hald),
    in_fdr = as.integer(isTRUE(in_fdr)),
    skipped = if (isTRUE(st$skip)) "negative_d_guard" else ""
  )
  if (!is.null(extra)) for (k in names(extra)) row[[k]] <- extra[[k]]
  acc$rows[[acc$n]] <- row
  invisible(NULL)
}

# ============================================================================
# Core analysis: cohort (per-report) + scalar whole-DB counters.
#   2x2 logic IDENTICAL to arm; only C3 background derives c,d from counters.
# ============================================================================
run_analysis <- function(dt, Nwin, Ewin, NCwin) {
  acc <- new.env(parent = emptyenv()); acc$rows <- list(); acc$n <- 0L
  loo <- new.env(parent = emptyenv()); loo$rows <- list(); loo$n <- 0L

  pt_col <- function(pt) paste0("pt_", make_pt_key(pt))
  fam_cols <- lapply(ENDPOINT_FAMILIES, function(pts) vapply(pts, pt_col, character(1)))

  age_grp <- function(a) ifelse(is.na(a), "unk",
                          ifelse(a < 65, "lt65",
                          ifelse(a < 75, "65_74", "ge75")))
  dt[, agegrp := age_grp(age_yr)]
  dt[, drug_chei_class := drug_donepezil | drug_rivastigmine | drug_galantamine]

  fam_event <- function(sub, cols) {
    if (length(cols) == 1) return(sub[[cols]] > 0)
    rowSums(as.matrix(sub[, ..cols])) > 0
  }
  window_mask <- function(sub, w) {
    m <- in_window(sub$year, sub$q, w)
    if (w == "covid_excluded") m <- m & !sub$covid_vaccine
    m
  }

  # ---- head-to-head (C1/C2 style): exposure arm vs memantine arm ----------
  #   co-mention -> EXPOSURE arm. Cohort restricted to exp|memantine reports,
  #   all of which are in dt (cohort holds all 6 target drugs).
  emit_h2h <- function(tag, exposure_drug, vs_label, sub) {
    expd <- sub[[paste0("drug_", exposure_drug)]]
    cmpd <- sub[["drug_memantine"]]
    cohort <- expd | cmpd
    sub <- sub[cohort]; expd <- expd[cohort]; cmpd <- cmpd[cohort]
    arm_exp <- expd
    arm_cmp <- cmpd & !expd
    for (w in WINDOWS) {
      wm <- window_mask(sub, w)
      for (fam in names(ENDPOINT_FAMILIES)) {
        ev <- fam_event(sub, fam_cols[[fam]])
        ae <- arm_exp & wm; ac <- arm_cmp & wm
        cnt <- c(a = sum(ae & ev), b = sum(ae & !ev),
                 c = sum(ac & ev), d = sum(ac & !ev))
        emit(acc, tag, exposure_drug, vs_label, fam, w, "all", cnt)
      }
    }
  }

  # ---- background (C3 style): exposure vs whole-DB, LEAN via counters -----
  #   a,b from cohort exposure arm; c = Ewin[w,fam] - a ; d = Nwin[w]-(a+b)-c.
  #   This reproduces "exposure vs (not exposure) over the whole corpus" without
  #   ever holding the corpus: Ewin/Nwin are the whole-DB event/total counts.
  emit_bg <- function(tag, exposure_drug, sub) {
    expd <- sub[[paste0("drug_", exposure_drug)]]
    for (w in WINDOWS) {
      wm <- window_mask(sub, w)
      for (fam in names(ENDPOINT_FAMILIES)) {
        ev <- fam_event(sub, fam_cols[[fam]])
        e  <- expd & wm
        a  <- sum(e & ev)
        b  <- sum(e & !ev)
        # unname() is load-bearing: Ewin[w,fam] / Nwin[w] carry the dimname "w",
        # which would propagate into c(a=,b=,c=,d=) as "d.all" and make cnt["d"]
        # return NA. Strip names so the 2x2 indexes correctly.
        c  <- unname(Ewin[w, fam]) - a   # whole-DB events minus exposed events
        d  <- unname(Nwin[w]) - (a + b) - c  # whole-DB total minus exposed minus c
        cnt <- c(a = a, b = b, c = c, d = d)
        emit(acc, tag, exposure_drug, "background", fam, w, "all", cnt)
      }
    }
  }

  # ========================= C1: donepezil vs memantine =====================
  emit_h2h("C1", "donepezil", "memantine", dt)

  # ===== C2: indication-restricted donepezil vs memantine ===================
  c2dt <- dt[dementia_indi == TRUE]
  emit_h2h("C2", "donepezil", "memantine", c2dt)

  # ===================== C3: donepezil vs whole-DB background ================
  emit_bg("C3", "donepezil", dt)

  # ===== CHEI CLASS: (donepezil U riva U gala) vs memantine, head-to-head ===
  emit_h2h("C1_CHEI", "chei_class", "memantine", dt)

  # =============== class robustness: rivastigmine / galantamine =============
  for (chei in c("rivastigmine", "galantamine")) {
    expd <- dt[[paste0("drug_", chei)]]
    cmpd <- dt[["drug_memantine"]]
    cohort <- expd | cmpd
    sub <- dt[cohort]; e1 <- expd[cohort]; m1 <- cmpd[cohort]
    arm_exp <- e1; arm_cmp <- m1 & !e1
    for (fam in names(ENDPOINT_FAMILIES)) {
      ev <- fam_event(sub, fam_cols[[fam]])
      cnt <- c(a = sum(arm_exp & ev), b = sum(arm_exp & !ev),
               c = sum(arm_cmp & ev), d = sum(arm_cmp & !ev))
      emit(acc, "C1", chei, "memantine", fam, "all", "all", cnt)
      # background via counters (whole-DB)
      evb <- fam_event(dt, fam_cols[[fam]]); eb <- dt[[paste0("drug_", chei)]]
      ab <- sum(eb & evb); bb <- sum(eb & !evb)
      cb <- unname(Ewin["all", fam]) - ab        # unname: see emit_bg note
      db <- unname(Nwin["all"]) - (ab + bb) - cb
      cntb <- c(a = ab, b = bb, c = cb, d = db)
      emit(acc, "C3", chei, "background", fam, "all", "all", cntb)
    }
  }

  # ============ strata: C1 donepezil vs memantine, crossed age x sex ========
  expd <- dt[["drug_donepezil"]]; cmpd <- dt[["drug_memantine"]]
  cohort <- expd | cmpd
  csub <- dt[cohort]; ce <- expd[cohort]; cm <- cmpd[cohort]
  arm_exp <- ce; arm_cmp <- cm & !ce
  age_bands <- c("lt65", "65_74", "ge75")
  sex_levels <- c("M", "F")
  for (ab in age_bands) {
    for (sx in sex_levels) {
      stratum <- sprintf("age_%s_sex_%s", ab, sx)
      sm <- (csub$agegrp == ab) & (csub$sex == sx)
      for (fam in c("sexual", "combined_all")) {
        ev <- fam_event(csub, fam_cols[[fam]])
        ae <- arm_exp & sm; ac <- arm_cmp & sm
        cnt <- c(a = sum(ae & ev), b = sum(ae & !ev),
                 c = sum(ac & ev), d = sum(ac & !ev))
        emit(acc, "C1", "donepezil", "memantine", fam, "all", stratum, cnt,
             in_fdr = FALSE)
      }
    }
  }

  # ====== leave-one-PT-out on sexual cluster (C1, all window) ==============
  for (drop_pt in PRIMARY_CLUSTER) {
    keep_pts <- setdiff(PRIMARY_CLUSTER, drop_pt)
    keep_cols <- vapply(keep_pts, pt_col, character(1))
    ev <- fam_event(csub, keep_cols)
    ae <- arm_exp; ac <- arm_cmp
    cnt <- c(a = sum(ae & ev), b = sum(ae & !ev),
             c = sum(ac & ev), d = sum(ac & !ev))
    emit(loo, "C1", "donepezil", "memantine", "sexual", "all", "all", cnt,
         extra = list(left_out_pt = drop_pt))
  }

  # ===== SENSITIVITY: exclude co-reported (CHEI + memantine) cases =========
  #   Review point: co-mention currently -> EXPOSURE arm (cohort = expd | cmpd).
  #   Here drop co-mentioned cases entirely (keep = exposure-only XOR memantine-
  #   only) and recompute the head-to-head, to test whether the signal survives.
  #   Additive only: main analysis above is untouched (parity preserved).
  emit_noco <- function(exposure_drug) {
    expd <- dt[[paste0("drug_", exposure_drug)]]
    cmpd <- dt[["drug_memantine"]]
    keep <- xor(expd, cmpd)
    sub <- dt[keep]; e <- expd[keep]; m <- cmpd[keep]
    for (fam in c("sexual", "reward_impulse", "combined_all")) {
      ev  <- fam_event(sub, fam_cols[[fam]])
      cnt <- c(a = sum(e & ev), b = sum(e & !ev),
               c = sum(m & ev), d = sum(m & !ev))
      emit(acc, "SENS_noco", exposure_drug, "memantine_excl_comention",
           fam, "all", "all", cnt, in_fdr = FALSE)
    }
  }
  for (exd in c("donepezil", "chei_class", "rivastigmine", "galantamine")) emit_noco(exd)

  # ====== small-cell exact CI (C1 main comparison) =========================
  exact_rows <- list()
  h2h_2x2 <- function(exp_col, ev) {
    expd <- dt[[exp_col]]; cmpd <- dt[["drug_memantine"]]
    cohort <- expd | cmpd
    e <- expd[cohort]; m <- cmpd[cohort]; evc <- ev[cohort]
    arm_exp <- e; arm_cmp <- m & !e
    c(a = sum(arm_exp & evc), b = sum(arm_exp & !evc),
      c = sum(arm_cmp & evc), d = sum(arm_cmp & !evc))
  }
  exact_one <- function(exposure_label, exp_col, level, family, ev) {
    cnt <- h2h_2x2(exp_col, ev)
    a <- cnt["a"]; b <- cnt["b"]; cc <- cnt["c"]; d <- cnt["d"]
    fe <- fisher_exact_ci(a, b, cc, d)
    mp <- fisher_midp_ci(a, b, cc, d)
    wd <- ror_ci(a, b, cc, d)
    data.table(
      exposure = exposure_label, vs = "memantine", level = level,
      family = family, window = "all",
      a = as.integer(a), b = as.integer(b), c = as.integer(cc), d = as.integer(d),
      or_point = round(unname(fe$est), 4),
      wald_lo = if (isTRUE(wd$skip)) NA_real_ else round(wd$lo, 4),
      wald_hi = if (isTRUE(wd$skip)) NA_real_ else round(wd$hi, 4),
      fisher_midp_lo = round(mp$lo, 4),
      fisher_midp_hi = if (is.finite(mp$hi)) round(mp$hi, 4) else Inf,
      fisher_exact_lo = round(unname(fe$lo), 4),
      fisher_exact_hi = if (is.finite(fe$hi)) round(unname(fe$hi), 4) else Inf
    )
  }
  for (mode in c("donepezil", "chei_class")) {
    excol <- paste0("drug_", mode)
    ev_cluster <- fam_event(dt, fam_cols[["sexual"]])
    exact_rows[[length(exact_rows) + 1L]] <-
      exact_one(mode, excol, "cluster", "sexual", ev_cluster)
    for (pt in PRIMARY_CLUSTER) {
      ev_pt <- dt[[pt_col(pt)]] > 0
      exact_rows[[length(exact_rows) + 1L]] <-
        exact_one(mode, excol, paste0("PT:", pt), "sexual", ev_pt)
    }
  }
  exact_res <- rbindlist(exact_rows, use.names = TRUE, fill = TRUE)

  # ====== small-cell sensitivity: c=0 / observed / c=2 (sexual cluster) ====
  sens_rows <- list()
  for (mode in c("donepezil", "chei_class")) {
    excol <- paste0("drug_", mode)
    ev_cluster <- fam_event(dt, fam_cols[["sexual"]])
    cnt <- h2h_2x2(excol, ev_cluster)
    a <- cnt["a"]; b <- cnt["b"]; c_obs <- cnt["c"]; d_obs <- cnt["d"]
    n_cmp <- c_obs + d_obs
    for (c_alt in c(0L, as.integer(c_obs), 2L)) {
      d_alt <- n_cmp - c_alt
      if (d_alt < 0) next
      wd <- ror_ci(a, b, c_alt, d_alt)
      mp <- fisher_midp_ci(a, b, c_alt, d_alt)
      sens_rows[[length(sens_rows) + 1L]] <- data.table(
        exposure = mode, vs = "memantine", family = "sexual", window = "all",
        scenario = if (c_alt == c_obs) "observed" else sprintf("c=%d", c_alt),
        a = as.integer(a), b = as.integer(b),
        c = as.integer(c_alt), d = as.integer(d_alt),
        ror = if (isTRUE(wd$skip)) NA_real_ else round(wd$ror, 4),
        wald_lo = if (isTRUE(wd$skip)) NA_real_ else round(wd$lo, 4),
        wald_hi = if (isTRUE(wd$skip)) NA_real_ else round(wd$hi, 4),
        fisher_midp_lo = round(mp$lo, 4),
        fisher_midp_hi = if (is.finite(mp$hi)) round(mp$hi, 4) else Inf
      )
    }
  }
  sens_res <- rbindlist(sens_rows, use.names = TRUE, fill = TRUE)

  # ====== NEGATIVE CONTROLS (NOT in FDR, own table) ========================
  neg_rows <- list()
  neg_h2h <- function(exp_col, ev) {
    expd <- dt[[exp_col]]; cmpd <- dt[["drug_memantine"]]
    cohort <- expd | cmpd
    e <- expd[cohort]; m <- cmpd[cohort]; evc <- ev[cohort]
    arm_exp <- e; arm_cmp <- m & !e
    c(a = sum(arm_exp & evc), b = sum(arm_exp & !evc),
      c = sum(arm_cmp & evc), d = sum(arm_cmp & !evc))
  }
  neg_emit <- function(comparator, exposure, ctype, ctarget, fam, cnt) {
    st <- ror_ci(cnt["a"], cnt["b"], cnt["c"], cnt["d"])
    data.table(
      comparator = comparator, exposure = exposure, vs = "memantine",
      family = fam, window = "all", stratum = "all",
      a = as.integer(cnt["a"]), b = as.integer(cnt["b"]),
      c = as.integer(cnt["c"]), d = as.integer(cnt["d"]),
      ror = if (isTRUE(st$skip)) NA_real_ else round(st$ror, 4),
      ci_lo = if (isTRUE(st$skip)) NA_real_ else round(st$lo, 4),
      ci_hi = if (isTRUE(st$skip)) NA_real_ else round(st$hi, 4),
      p = if (isTRUE(st$skip)) NA_real_ else st$p,
      haldane = if (isTRUE(st$skip)) NA_integer_ else as.integer(st$hald),
      in_fdr = 0L,
      skipped = if (isTRUE(st$skip)) "negative_d_guard" else "",
      control_type = ctype, control_target = ctarget
    )
  }
  for (npt in NEG_CONTROL_EVENT_PTS) {
    ev_npt <- dt[[pt_col(npt)]] > 0
    cnt <- neg_h2h("drug_donepezil", ev_npt)
    neg_rows[[length(neg_rows) + 1L]] <-
      neg_emit("NC_EVENT", "donepezil", "event", npt, "neg_event", cnt)
  }
  ev_sexual <- fam_event(dt, fam_cols[["sexual"]])
  for (ndrug in names(NEG_CONTROL_DRUG_ALIASES)) {
    cnt <- neg_h2h(paste0("drug_", ndrug), ev_sexual)
    neg_rows[[length(neg_rows) + 1L]] <-
      neg_emit("NC_DRUG", ndrug, "drug", ndrug, "sexual", cnt)
  }
  neg_res <- rbindlist(neg_rows, use.names = TRUE, fill = TRUE)

  res <- rbindlist(acc$rows, use.names = TRUE, fill = TRUE)
  loo_res <- if (loo$n > 0) rbindlist(loo$rows, use.names = TRUE, fill = TRUE)
             else data.table()
  list(main = res, loo = loo_res, exact = exact_res, sens = sens_res, neg = neg_res)
}

# ============================================================================
# MAIN
# ============================================================================
main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  nzip <- 0L
  if (length(args) >= 2 && args[1] == "--zips") nzip <- as.integer(args[2])

  build_assert_pts()

  zips <- list_zips()
  if (nzip > 0L) zips <- head(zips, nzip)
  zip_paths <- file.path(FAERS_RAW, zips)
  cat(sprintf("[load] %d zip(s): %s%s\n", length(zips),
              paste(head(zips, 4), collapse = ", "),
              if (length(zips) > 4) " ..." else ""))

  t0 <- Sys.time()
  keep <- pass1_dedup(zip_paths)
  n_unique <- nrow(keep)
  cat(sprintf("[dedup] %d unique reports (case-level dedup)\n", n_unique))

  res2 <- pass2_lean(zip_paths, keep)
  dt    <- res2$cohort
  Nwin  <- res2$Nwin
  Ewin  <- res2$Ewin
  NCwin <- res2$NCwin
  rm(keep, res2); gc(FALSE)

  # cohort sanity / census ---------------------------------------------------
  n_don <- sum(dt$drug_donepezil); n_mem <- sum(dt$drug_memantine)
  n_riv <- sum(dt$drug_rivastigmine); n_gal <- sum(dt$drug_galantamine)
  cat(sprintf("[cohort] reports kept=%d (of %d dedup) | donepezil=%d memantine=%d rivastigmine=%d galantamine=%d\n",
              nrow(dt), n_unique, n_don, n_mem, n_riv, n_gal))
  dt[, drug_chei_class := drug_donepezil | drug_rivastigmine | drug_galantamine]
  n_chei <- sum(dt$drug_chei_class)
  cat(sprintf("[census] chei_class(any CHEI)=%d\n", n_chei))
  cat(sprintf("[counters] Nwin(all)=%d Ewin(all,sexual)=%d Ewin(all,reward_impulse)=%d Ewin(all,combined_all)=%d\n",
              Nwin["all"], Ewin["all", "sexual"], Ewin["all", "reward_impulse"],
              Ewin["all", "combined_all"]))

  # v1.3 neg-control event PTs assert against whole-DB REAC corpus (counter>0)
  nc_event_counts <- NCwin["all", ]
  nc_missing <- NEG_CONTROL_EVENT_PTS[nc_event_counts == 0]
  if (length(nc_missing) > 0)
    stop(sprintf("BUILD-TIME ASSERT FAILED: neg-control event PT(s) absent from FAERS REAC corpus: %s",
                 paste(nc_missing, collapse = ", ")))
  cat(sprintf("[assert] neg-control event PTs present in FAERS REAC corpus: %s OK\n",
              paste(sprintf("%s=%d", NEG_CONTROL_EVENT_PTS, nc_event_counts), collapse = ", ")))

  # ---- per-PT raw counts (cohort drugs, all window) ------------------------
  pt_count_rows <- list()
  for (pt in ALL_PTS) {
    col <- paste0("pt_", make_pt_key(pt))
    has <- dt[[col]] > 0
    fam <- if (pt %in% PRIMARY_CLUSTER) "sexual" else "reward_impulse"
    pt_count_rows[[length(pt_count_rows) + 1L]] <- data.table(
      pt = pt, family = fam,
      donepezil    = sum(has & dt$drug_donepezil),
      memantine    = sum(has & dt$drug_memantine),
      rivastigmine = sum(has & dt$drug_rivastigmine),
      galantamine  = sum(has & dt$drug_galantamine),
      chei_class   = sum(has & dt$drug_chei_class)
    )
  }
  pt_counts <- rbindlist(pt_count_rows, use.names = TRUE)

  # ---- memory measurement: cohort dt + counters (lean working set) ---------
  gc(reset = TRUE)
  dt_bytes <- as.numeric(object.size(dt))

  ana <- run_analysis(dt, Nwin, Ewin, NCwin)
  res <- ana$main; loo_res <- ana$loo; exact_res <- ana$exact
  sens_res <- ana$sens; neg_res <- ana$neg
  gcinfo <- gc(FALSE)
  cn <- colnames(gcinfo)
  maxcol <- which(cn == "max used")
  mbcol <- if (length(maxcol)) maxcol[1] + 1L else ncol(gcinfo)
  gc_peak_mb <- sum(gcinfo[, mbcol])
  dt_mb <- dt_bytes / (1024^2)

  # ---- BH-FDR across MAIN family-level tests only --------------------------
  res[, p_bh_fdr := NA_real_]
  valid <- which(res$in_fdr == 1L & res$skipped == "" & !is.na(res$p))
  if (length(valid) > 0) res$p_bh_fdr[valid] <- bh_fdr(res$p[valid])
  res[, significant_fdr05 := as.integer(
    !is.na(p_bh_fdr) & p_bh_fdr < 0.05 & !is.na(ror) & ror > 1 & !is.na(ci_lo) & ci_lo > 1)]
  total_tests <- length(valid)
  cat(sprintf("[fdr] total MAIN disproportionality tests (BH denominator): %d\n", total_tests))

  # ---- write split CSVs (schema identical to arm) --------------------------
  fwrite(res, file.path(RESULTS_DIR, "all_ror_tests.csv"), bom = TRUE)
  fwrite(res[comparator == "C1" & exposure == "donepezil" & vs == "memantine" &
             stratum == "all"],
         file.path(RESULTS_DIR, "c1_donepezil_vs_memantine.csv"), bom = TRUE)
  fwrite(res[comparator == "C1_CHEI" & exposure == "chei_class"],
         file.path(RESULTS_DIR, "c1_chei_class_vs_memantine.csv"), bom = TRUE)
  fwrite(res[comparator == "C2"],
         file.path(RESULTS_DIR, "c2_indication_restricted.csv"), bom = TRUE)
  fwrite(res[comparator == "C3" & exposure == "donepezil"],
         file.path(RESULTS_DIR, "c3_background.csv"), bom = TRUE)
  fwrite(res[exposure %in% c("rivastigmine", "galantamine")],
         file.path(RESULTS_DIR, "class_robustness.csv"), bom = TRUE)
  fwrite(res[stratum != "all"],
         file.path(RESULTS_DIR, "strata_age_sex.csv"), bom = TRUE)
  fwrite(neg_res, file.path(RESULTS_DIR, "negative_controls.csv"), bom = TRUE)
  fwrite(loo_res, file.path(RESULTS_DIR, "leave_one_pt_out.csv"), bom = TRUE)
  fwrite(exact_res, file.path(RESULTS_DIR, "c1_exact_ci.csv"), bom = TRUE)
  fwrite(sens_res, file.path(RESULTS_DIR, "c1_smallcell_sensitivity.csv"), bom = TRUE)
  fwrite(pt_counts, file.path(RESULTS_DIR, "per_pt_raw_counts.csv"), bom = TRUE)

  # ---- C1 decisive gate readout --------------------------------------------
  c1gate <- res[comparator == "C1" & exposure == "donepezil" &
                vs == "memantine" & window == "all" &
                family == "sexual" & stratum == "all"]
  cat("\n[C1 GATE] donepezil vs memantine, all window, sexual cluster:\n")
  if (nrow(c1gate) > 0) {
    g <- c1gate[1]
    cat(sprintf("  a=%g b=%g c=%g d=%g  ROR=%s [%s, %s]  p=%.3g  Haldane=%s  skipped=%s\n",
                g$a, g$b, g$c, g$d, as.character(g$ror), as.character(g$ci_lo),
                as.character(g$ci_hi), g$p, as.character(g$haldane), g$skipped))
  } else cat("  (no C1 gate row produced)\n")

  cheigate <- res[comparator == "C1_CHEI" & exposure == "chei_class" &
                  window == "all" & family == "sexual" & stratum == "all"]
  cat("[CHEI GATE] chei_class vs memantine, all window, sexual cluster:\n")
  if (nrow(cheigate) > 0) {
    g <- cheigate[1]
    cat(sprintf("  a=%g b=%g c=%g d=%g  ROR=%s [%s, %s]  p=%.3g  Haldane=%s\n",
                g$a, g$b, g$c, g$d, as.character(g$ror), as.character(g$ci_lo),
                as.character(g$ci_hi), g$p, as.character(g$haldane)))
  } else cat("  (no CHEI gate row produced)\n")

  # ---- C3 gate readout (lean counter-derived) ------------------------------
  c3gate <- res[comparator == "C3" & exposure == "donepezil" & window == "all" &
                family == "sexual"]
  if (nrow(c3gate) > 0) {
    g <- c3gate[1]
    cat(sprintf("[C3 GATE] donepezil vs background, all, sexual: a=%g b=%g c=%g d=%g ROR=%s [%s,%s]\n",
                g$a, g$b, g$c, g$d, as.character(g$ror), as.character(g$ci_lo),
                as.character(g$ci_hi)))
  }

  cat("[NEG CONTROLS] (expect ROR ~ 1; NOT in FDR)\n")
  for (i in seq_len(nrow(neg_res))) {
    g <- neg_res[i]
    cat(sprintf("  [%s] %s vs %s | %s: a=%g b=%g c=%g d=%g ROR=%s CI=[%s, %s]\n",
                toupper(g$control_type), g$exposure, g$vs, g$control_target,
                g$a, g$b, g$c, g$d, as.character(g$ror), as.character(g$ci_lo),
                as.character(g$ci_hi)))
  }

  # ---- memory report + OOM extrapolation -----------------------------------
  FULL_N <- 15901334
  extrap_gb <- if (!is.na(gc_peak_mb) && n_unique > 0)
                 gc_peak_mb * (FULL_N / n_unique) / 1024 else NA_real_
  cat(sprintf("[mem] gc peak (smoke, %d reports): %.1f MB  (cohort dt object.size=%.1f MB)\n",
              n_unique, gc_peak_mb, dt_mb))
  cat(sprintf("[mem] extrapolated full-corpus peak (%d reports): %.2f GB\n",
              FULL_N, extrap_gb))
  cat(sprintf("[mem] NOTE: lean peak is dominated by transient quarter tables + the small cohort (%d rows), NOT a corpus-wide table; the linear extrapolation is conservative.\n",
              nrow(dt)))

  # ---- run summary / provenance --------------------------------------------
  summ <- list(
    seed = SEED,
    architecture = "lean: cohort detail (6 target drugs) + scalar whole-DB counters (Nwin/Ewin/NCwin); single streaming pass; no corpus-wide per-report table",
    R_version = paste(R.version$major, R.version$minor, sep = "."),
    data_table = as.character(packageVersion("data.table")),
    n_zips = length(zips), zips = zips,
    n_unique_reports = n_unique,
    n_cohort_reports = nrow(dt),
    n_endpoint_pts = length(ALL_PTS),
    sexual_cluster = PRIMARY_CLUSTER,
    secondary_reward_impulse = SECONDARY_PTS,
    exposure_main = "donepezil",
    exposure_class = CHEI_DRUGS,
    comparator = "memantine",
    windows = WINDOWS,
    families = names(ENDPOINT_FAMILIES),
    total_disproportionality_tests = total_tests,
    whole_db_counters = list(
      Nwin = as.list(Nwin),
      Ewin_all = as.list(Ewin["all", ]),
      NCwin_all = as.list(NCwin["all", ])
    ),
    dedup_rule = "latest fda_dt per CASEID; tiebreak numeric max PRIMARYID",
    strata_definition = list(
      age_bands = c("lt65", "65_74", "ge75"),
      sex_levels = c("M", "F"),
      design = "crossed age x sex (v1.3 Y7); long table; NOT in FDR"
    ),
    negative_controls = list(
      event_pts = NEG_CONTROL_EVENT_PTS,
      event_corpus_counts = as.list(nc_event_counts),
      drug_aliases = names(NEG_CONTROL_DRUG_ALIASES),
      rows = lapply(seq_len(nrow(neg_res)), function(i) {
        r <- neg_res[i]
        list(control_type = r$control_type, control_target = r$control_target,
             exposure = r$exposure, vs = r$vs, a = r$a, b = r$b, c = r$c, d = r$d,
             ror = r$ror, ci_lo = r$ci_lo, ci_hi = r$ci_hi)
      }),
      note = "expected ROR ~ 1; in main FDR? NO. asserted against the real FAERS REAC corpus via NCwin counter (>0)."
    ),
    exposure_census = list(donepezil = n_don, memantine = n_mem,
                           rivastigmine = n_riv, galantamine = n_gal,
                           chei_class = n_chei),
    c1_decisive_gate_sexual_all = if (nrow(c1gate) > 0) as.list(c1gate[1]) else NULL,
    c1_chei_class_gate_sexual_all = if (nrow(cheigate) > 0) as.list(cheigate[1]) else NULL,
    memory = list(
      gc_peak_mb_smoke = round(gc_peak_mb, 2),
      cohort_dt_object_size_mb_smoke = round(dt_mb, 2),
      n_reports_smoke = n_unique,
      n_cohort_smoke = nrow(dt),
      full_corpus_n = FULL_N,
      extrapolated_full_peak_gb = round(extrap_gb, 3),
      method = "gc max-used (Mb) peak, linear extrapolation by report count (conservative; lean working set does not scale corpus-wide)"
    ),
    outputs = sort(list.files(RESULTS_DIR))
  )
  writeLines(jsonlite::toJSON(summ, auto_unbox = TRUE, pretty = TRUE, null = "null"),
             file.path(RESULTS_DIR, "run_summary.json"))

  cat(sprintf("[done] elapsed=%.1fs  outputs in %s\n",
              as.numeric(difftime(Sys.time(), t0, units = "secs")), RESULTS_DIR))
}

main()
