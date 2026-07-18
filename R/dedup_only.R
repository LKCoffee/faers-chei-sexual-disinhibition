# DEDUP-ONLY diagnostic (R arm).
# Copies list_zips / read_faers_table / the PASS1 dedup loop VERBATIM from
# focus_chei_lean.R (which has no main-guard, so cannot be source()'d) and dumps
# per-caseid survivor (pid, fda, year, q). DEMO-only -> light. Faithful to arm.
suppressMessages(library(data.table))

# FAERS quarterly ZIPs (download free from FDA). Same variable as the main
# pipeline: FAERS_DATA_ROOT.
FAERS_RAW <- Sys.getenv("FAERS_DATA_ROOT", unset = file.path("data", "faers_raw"))
OUT       <- Sys.getenv("FAERS_DEDUP_OUT", unset = file.path("results", "dedup_r.csv"))

list_zips <- function() {
  fns <- list.files(FAERS_RAW, pattern = "\\.zip$", full.names = FALSE)
  yq <- regmatches(fns, regexpr("(\\d{4})[qQ]([1-4])", fns))
  yr <- as.integer(substr(yq, 1, 4)); qq <- as.integer(substr(yq, 6, 6))
  fns[order(yr, qq)]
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

zips <- list_zips()
zip_paths <- file.path(FAERS_RAW, zips)
cat("zips:", length(zips), "\n")

best <- data.table(caseid = character(0), pid = character(0),
                   fda = integer(0), pidnum = numeric(0),
                   year = integer(0), q = integer(0))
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

  cur <- data.table(caseid = cid, pid = pid, fda = fda, pidnum = pidnum,
                    year = yr, q = qq)[keep]
  rm(demo, pid, cid, fda, pidnum, keep)

  best <- rbindlist(list(best, cur), use.names = TRUE)
  setorder(best, caseid, -fda, -pidnum)
  best <- best[, .SD[1L], by = caseid]
  rm(cur); gc(FALSE)
  cat(sprintf("  %-26s survivors=%d\n", basename(zf), nrow(best)))
}

fwrite(best[, .(caseid, pid, fda, year, q)], OUT)
cat("WROTE", OUT, nrow(best), "caseids\n")
