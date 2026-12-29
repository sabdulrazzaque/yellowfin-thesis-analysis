# =====================================================================================================
# R00_setup.R  -  settings, packages and helper functions for the R checks of the Python analysis
#
# Every other R script starts with   source("R00_setup.R")   so you never run this file on its own.
#
# What the R checks do
#   The Python pipeline (Scripts_Observers 00-13, Scripts_Lab L01-L06) stays the main analysis.
#   R recomputes the key results INDEPENDENTLY, with R's own functions and packages, from the same cleaned
#   data, and compares every number with the table Python wrote. The result is one workbook:
#       Output_R/validation/R_vs_Python_check.xlsx
#   All R results are saved in Output_R: tables, figures, maps, models, validation, checks
#   Status MATCH       = R and Python agree (within the rounding of the Python table)
#          DIFFERENT   = they disagree: look at this row
#          INFO        = not expected to be identical (random bootstrap, a different ELEFAN search ...)
#          NOT FOUND   = the Python table or value was not found (Python step not run, or renamed)
#          ERROR       = the R step failed; the message is in the "note" column
#
# R reminders for beginners
#   x <- 5           puts the value 5 into x ("<-" is R's "=")
#   f(x)             calls the function f with x
#   d$FL_cm          the column FL_cm of the table d
#   # text           a comment: R ignores it
# =====================================================================================================

# ---------------------------------------------------------------- 1. PATHS (change here if needed)
PROJECT_ROOT <- "G:/Research_Projects/Mphil"           # forward slashes, also on Windows
R_PROJECT    <- file.path(PROJECT_ROOT, "R_Analysis")  # the renv project (isolated R package library)
SHARED       <- file.path(PROJECT_ROOT, "Shared_Data") # written by export_for_R.py
OBS_TAB      <- file.path(PROJECT_ROOT, "Output_Observers", "tables")   # Python observer tables (CSV)
LAB_TAB      <- file.path(PROJECT_ROOT, "Output_Lab", "Tables")         # Python lab workbooks (xlsx)
LAB_CLEAN    <- file.path(PROJECT_ROOT, "Output_Lab", "Data", "L01_lab_clean.csv")
R_OUT        <- file.path(PROJECT_ROOT, "Output_R")    # everything R writes goes here, in six folders:
R_TAB        <- file.path(R_OUT, "tables")      # R results as CSV (one file per result table)
R_FIG        <- file.path(R_OUT, "figures")     # R figures (PNG, 300 dpi)
R_MAP        <- file.path(R_OUT, "maps")        # R maps (PNG, 300 dpi)
R_MOD        <- file.path(R_OUT, "models")      # fitted models: .rds (reload with readRDS) + readable .txt summary
R_VAL        <- file.path(R_OUT, "validation")  # R_vs_Python_check.xlsx, session information
R_CHK        <- file.path(R_OUT, "checks")      # one CSV of R-vs-Python comparisons per script
for (d_ in c(R_OUT, R_TAB, R_FIG, R_MAP, R_MOD, R_VAL, R_CHK)) dir.create(d_, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------- 2. ISOLATED PACKAGE LIBRARY (renv)
# Uses the R_Analysis renv library. If the R kernel (Jupyter) starts outside that project, the library is switched
# here: with renv::load() if renv is available, otherwise by putting the project's renv library first in .libPaths().
# Missing packages are NOT installed here: run R_setup_packages.R once (it installs, records and snapshots them).
use_project_library <- function(project = R_PROJECT) {
  if (requireNamespace("renv", quietly = TRUE)) {
    cur_ <- tryCatch(renv::project(), error = function(e) NULL)
    same_ <- !is.null(cur_) &&
      normalizePath(cur_, winslash = "/", mustWork = FALSE) == normalizePath(project, winslash = "/", mustWork = FALSE)
    if (!same_) tryCatch(renv::load(project = project, quiet = TRUE),
                         error = function(e) message("renv::load failed: ", conditionMessage(e)))
  }
  # fallback (renv not installed in the kernel's library): the project library folder itself
  lib_root <- file.path(project, "renv", "library")
  if (dir.exists(lib_root)) {
    cand <- list.dirs(lib_root, recursive = TRUE, full.names = TRUE)
    cand <- cand[file.exists(file.path(cand, "jsonlite", "DESCRIPTION")) | file.exists(file.path(cand, "renv", "DESCRIPTION"))]
    rv_ <- paste0("R-", R.version$major, ".", sub("\\..*$", "", R.version$minor))
    cand <- c(cand[grepl(rv_, cand, fixed = TRUE)], cand[!grepl(rv_, cand, fixed = TRUE)])
    if (length(cand) && !(normalizePath(cand[1], winslash = "/") %in% normalizePath(.libPaths(), winslash = "/")))
      .libPaths(c(cand[1], .libPaths()))
  }
  invisible(.libPaths())
}
use_project_library()

NEEDED <- c("arrow", "jsonlite", "openxlsx", "readxl", "FSA", "TropFishR", "ggplot2", "MASS")
missing_ <- NEEDED[!vapply(NEEDED, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_)) {
  stop("These R packages are not available: ", paste(missing_, collapse = ", "), ".\n",
       "R is looking in:\n  ", paste(.libPaths(), collapse = "\n  "), "\n",
       "FIX: run R_setup_packages.R once (in this folder: source(\"R_setup_packages.R\")). It loads the R_Analysis ",
       "project, restores the recorded packages, installs any that are missing, records the change and snapshots it.")
}
suppressPackageStartupMessages({
  library(ggplot2)
})
# one look for every R figure: ggplot theme_bw, as the Python figures (fig_style.py)
theme_yft <- theme_bw(base_size = 10) + theme(plot.title = element_text(size = 10, face = "bold"),
                                              legend.position = "bottom", panel.grid.minor = element_blank())
COL_W <- c("catch-weighted (main)" = "#5b9bd5", "unweighted" = "#f28e5b")   # same colours as WEIGHT_COL in Python
options(stringsAsFactors = FALSE, scipen = 6, warn = 1)

# ---------------------------------------------------------------- 3. SETTINGS FROM PYTHON (export_for_R.py)
CFG_FILE <- file.path(SHARED, "R_check_config.json")
if (!file.exists(CFG_FILE)) {
  stop(CFG_FILE, " not found.\nRun export_for_R.py first (PowerShell, YFT_envi active):\n",
       "  python export_for_R.py")
}
CFG <- jsonlite::read_json(CFG_FILE, simplifyVector = TRUE)
ALPHA <- CFG$ALPHA
if (is.null(CFG$CLASS_ORIGIN) || is.null(CFG$LWR_MAIN))
  stop("R_check_config.json is from an older Python version. Rerun the Python pipeline (5 Dec 2026 scripts) and then ",
       "export_for_R.py before running the R checks.")
# LENGTH TYPE (5 Dec 2026): every analysis uses STRAIGHT fork length (FL, cm). Script 01 converts each recorded
# (curved) length once: FL = 0.781 + 0.9326 x CFL. Recorded values are kept (CFL_recorded_cm, Length_1_cm..) for
# recording-quality checks only. Published values (L50, Linf, LWR, M) are FL and are used as published.
BIN       <- CFG$BIN_WIDTH            # 4.663 cm FL = one recorded 5 cm class
BIN_LABEL <- CFG$BIN_LABEL            # "4.66cm" - as in the Python table names
L50   <- CFG$L50                      # 101.7 cm FL
L50_SENS <- CFG$L50_SENS              # 75 cm FL
L50_LABEL <- if (is.null(CFG$L50_LABEL)) sprintf("L50 = %.1f cm FL (Zudaire et al. 2022)", L50) else CFG$L50_LABEL
cat(sprintf("Settings from Python (%s): class width %.3f cm FL, L50 %.1f cm FL (sensitivity %.1f), main growth Linf %.1f cm FL, K %.2f\n",
            CFG$created, BIN, L50, L50_SENS, CFG$GROWTH_MAIN$Linf, CFG$GROWTH_MAIN$K))

# ---------------------------------------------------------------- 4. SMALL HELPERS (same formulas as cbop_config.py)
recorded_cfl_to_fl <- function(x) CFG$SFL_FROM_CFL[1] + CFG$SFL_FROM_CFL[2] * x      # used once, in script 01
fl_to_recorded_cfl <- function(x) (x - CFG$SFL_FROM_CFL[1]) / CFG$SFL_FROM_CFL[2]     # messages only
class_width <- function(rec_cm = CFG$REC_CLASS_CM) rec_cm * CFG$SFL_FROM_CFL[2]       # FL width of a recorded class

as_flag <- function(x) {             # TRUE/FALSE from logical, 0/1 or "True"/"False" text; missing -> FALSE
  if (is.logical(x)) return(!is.na(x) & x)
  if (is.numeric(x)) return(!is.na(x) & x != 0)
  v <- toupper(trimws(as.character(x)))
  !is.na(v) & v %in% c("TRUE", "T", "1", "YES")
}

wmean <- function(x, w) {
  ok <- is.finite(x) & is.finite(w)
  if (!any(ok) || sum(w[ok]) <= 0) return(NA_real_)
  sum(x[ok] * w[ok]) / sum(w[ok])
}
wsd <- function(x, w) sqrt(wmean((x - wmean(x, w))^2, w))      # as in script 04 (population-type weighted SD)
wshare <- function(mask, w) if (sum(w) > 0) 100 * sum(w[mask]) / sum(w) else NA_real_
# weighted quantile: linear interpolation on the mid-point cumulative weight (as wquantile in cbop_config.py)
wquantile <- function(x, w, q) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  x <- x[ok]; w <- w[ok]
  if (!length(x)) return(rep(NA_real_, length(q)))
  o <- order(x); x <- x[o]; w <- w[o]
  cw <- (cumsum(w) - 0.5 * w) / sum(w)
  stats::approx(cw, x, xout = q, rule = 2, ties = "ordered")$y
}
# class edges exactly as class_edges() in cbop_config.py: classes aligned with the recorded 5 cm classes
#   start = floor((lo - CLASS_ORIGIN) / bw) * bw + CLASS_ORIGIN;  np.arange(start, hi + bw, bw)
class_edges <- function(lo, hi, bw = BIN) {
  start <- floor((lo - CFG$CLASS_ORIGIN) / bw) * bw + CFG$CLASS_ORIGIN
  n <- ceiling((hi + bw - start) / bw)                 # np.arange length
  start + bw * (0:(n - 1))
}
make_edges <- function(L, bw = BIN) { L <- L[is.finite(L)]; class_edges(min(L), max(L), bw) }
# numbers (or weights) per class, classes [a, b), last class closed, as np.histogram
hist_counts <- function(L, edges, w = NULL) {
  if (is.null(w)) w <- rep(1, length(L))
  k <- findInterval(L, edges, rightmost.closed = TRUE)
  ok <- k >= 1 & k < length(edges)
  out <- numeric(length(edges) - 1)
  s <- tapply(w[ok], k[ok], sum)
  out[as.integer(names(s))] <- s
  out
}

# CR1 cluster-robust covariance for a (weighted) lm fit, as wls_cluster() in cbop_config.py
vcov_cr1 <- function(fit, cluster) {
  X  <- model.matrix(fit)
  ok <- !is.na(coef(fit))
  X  <- X[, ok, drop = FALSE]
  w  <- weights(fit); if (is.null(w)) w <- rep(1, nrow(X))
  e  <- residuals(fit)
  Xw <- X * sqrt(w); ew <- e * sqrt(w)
  bread <- MASS::ginv(crossprod(Xw))
  u  <- rowsum(Xw * ew, as.character(cluster))
  G  <- nrow(u); n <- nrow(X); k <- length(coef(fit))       # k counts all columns, as Python
  V  <- bread %*% crossprod(u) %*% bread * (G / (G - 1)) * ((n - 1) / max(n - k, 1))
  dimnames(V) <- list(colnames(X), colnames(X))
  attr(V, "G") <- G
  V
}

# ---------------------------------------------------------------- 5. READING PYTHON RESULTS
read_py <- function(name, folder = OBS_TAB) {
  f <- file.path(folder, paste0(name, ".csv"))
  if (!file.exists(f)) { message("  Python table not found: ", basename(f)); return(NULL) }
  out <- tryCatch(utils::read.csv(f, check.names = FALSE, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE),
                  error = function(e) NULL)                      # an empty table (Python had nothing to write)
  if (is.null(out) || !nrow(out)) { message("  Python table is empty: ", basename(f)); return(NULL) }
  out
}
read_py_xlsx <- function(file, sheet, folder = LAB_TAB) {
  f <- file.path(folder, file)
  if (!file.exists(f)) { message("  Python workbook not found: ", basename(f)); return(NULL) }
  out <- tryCatch(as.data.frame(readxl::read_excel(f, sheet = sheet)), error = function(e) NULL)
  if (is.null(out)) message("  sheet '", sheet, "' not found in ", basename(f))
  out
}
# one value from a Python table: row where column `key` (default: first column) equals `row`
pyv <- function(tab, col, row = NULL, key = 1) {
  if (is.null(tab) || !(col %in% names(tab))) return(NA_real_)
  i <- if (is.null(row)) 1 else match(as.character(row), as.character(tab[[key]]))
  if (is.na(i)) return(NA_real_)
  suppressWarnings(as.numeric(tab[i, col]))
}
# first row whose column `col` starts with `prefix`
row_starting <- function(tab, col, prefix) {
  if (is.null(tab) || !(col %in% names(tab))) return(NA_integer_)
  i <- which(startsWith(as.character(tab[[col]]), prefix))
  if (length(i)) i[1] else NA_integer_
}

# ---------------------------------------------------------------- 6. RECORDING THE COMPARISONS
.CHK <- new.env()
.CHK$rows <- list(); .CHK$script <- "R00"
start_script <- function(id, title) {
  .CHK$script <- id; .CHK$rows <- list()
  cat("\n", strrep("=", 90), "\n", id, "  ", title, "\n", strrep("=", 90), "\n", sep = "")
}
# chk(): compare one Python value with the R value.
#   digits = decimals Python rounded to when it saved the table (tolerance = half a unit of that decimal)
#   kind   = "exact" (should agree) or "info" (shown side by side, not expected to be identical)
chk <- function(section, item, python, r, digits = NA, tol = NA, rel = 1e-6, kind = "exact", note = "") {
  python <- suppressWarnings(as.numeric(python))[1]
  r <- suppressWarnings(as.numeric(r))[1]
  if (is.na(tol)) tol <- if (!is.na(digits)) 0.5 * 10^(-digits) + 1e-9 else 1e-9
  if (!is.na(python)) tol <- tol + rel * abs(python)
  diff <- r - python
  status <- if (kind == "info") { if (is.na(r)) "ERROR" else "INFO" } else
    if (is.na(python) && is.na(r) && note == "") "MATCH" else            # both empty (e.g. no measured fish in a group)
    if (is.na(python)) "NOT FOUND" else if (is.na(r)) "ERROR" else if (abs(diff) <= tol) "MATCH" else "DIFFERENT"
  if (status == "MATCH" && is.na(python) && is.na(r)) note <- "both empty"
  .CHK$rows[[length(.CHK$rows) + 1]] <- data.frame(
    script = .CHK$script, section = section, item = item, python = python, R = r, difference = diff,
    tolerance = if (kind == "info") NA_real_ else tol, status = status, note = note)
  invisible(status)
}
chk_error <- function(section, msg) {
  .CHK$rows[[length(.CHK$rows) + 1]] <- data.frame(
    script = .CHK$script, section = section, item = "(step failed)", python = NA_real_, R = NA_real_,
    difference = NA_real_, tolerance = NA_real_, status = "ERROR", note = msg)
  message("  ERROR in ", section, ": ", msg)
}
# run one block; if it fails, record the error and carry on with the next block
step <- function(section, code) {
  cat("--", section, "\n")
  tryCatch(code, error = function(e) chk_error(section, conditionMessage(e)))
  invisible(NULL)
}
save_checks <- function() {
  if (!length(.CHK$rows)) return(invisible(NULL))
  tab <- do.call(rbind, .CHK$rows)
  f <- file.path(R_CHK, paste0(.CHK$script, "_checks.csv"))
  utils::write.csv(tab, f, row.names = FALSE, fileEncoding = "UTF-8")
  s <- table(factor(tab$status, levels = c("MATCH", "DIFFERENT", "INFO", "NOT FOUND", "ERROR")))
  cat(sprintf("\n%s: %d checks  |  MATCH %d  DIFFERENT %d  INFO %d  NOT FOUND %d  ERROR %d   -> %s\n",
              .CHK$script, nrow(tab), s[["MATCH"]], s[["DIFFERENT"]], s[["INFO"]], s[["NOT FOUND"]], s[["ERROR"]],
              basename(f)))
  if (s[["DIFFERENT"]] + s[["ERROR"]] > 0)
    print(tab[tab$status %in% c("DIFFERENT", "ERROR"), c("section", "item", "python", "R", "note")], row.names = FALSE)
  invisible(tab)
}
save_r_table <- function(df, name) {
  utils::write.csv(df, file.path(R_TAB, paste0(name, ".csv")), row.names = FALSE, fileEncoding = "UTF-8")
  cat("  saved Output_R/tables/", name, ".csv\n", sep = "")
}
save_fig <- function(p, name, width = 7, height = 4.5, folder = R_FIG) {
  ggplot2::ggsave(file.path(folder, paste0(name, ".png")), p, width = width, height = height, dpi = 300)
  cat("  saved Output_R/", basename(folder), "/", name, ".png\n", sep = "")
}
save_map <- function(p, name, width = 7.5, height = 6.5) save_fig(p, name, width, height, folder = R_MAP)
# model object as .rds (reload later with readRDS) and a readable .txt summary; `extra` = more lines or a table
save_model <- function(obj, name, extra = NULL) {
  saveRDS(obj, file.path(R_MOD, paste0(name, ".rds")))
  txt <- tryCatch(utils::capture.output(print(summary(obj))), error = function(e) character(0))
  if (!length(txt) || inherits(obj, "list")) txt <- utils::capture.output(utils::str(obj, max.level = 1, give.attr = FALSE))
  if (!is.null(extra)) txt <- c(txt, "", if (is.data.frame(extra)) utils::capture.output(print(extra, row.names = FALSE)) else extra)
  writeLines(c(paste("Model:", name), paste("Saved:", format(Sys.time(), "%Y-%m-%d %H:%M")), "", txt),
             file.path(R_MOD, paste0(name, ".txt")))
  cat("  saved Output_R/models/", name, ".rds + .txt\n", sep = "")
}

# ---------------------------------------------------------------- 7. LOADING THE CLEANED OBSERVER DATA
load_observer <- function() {
  fr <- file.path(SHARED, "cbop_yft_records_clean.parquet")
  fl <- file.path(SHARED, "cbop_yft_lengths_long.parquet")
  if (!file.exists(fl) || !file.exists(fr)) stop("Parquet files not found in Shared_Data: run export_for_R.py first.")
  rec <- as.data.frame(arrow::read_parquet(fr))
  lng <- as.data.frame(arrow::read_parquet(fl))
  num_cols <- c("FL_cm", "SFL_cm", "TN_Count", "TW_kg", "mean_w_kg", "lat", "lon", "year", "month",
                "w_catch", "w_catch_capped", "w_catch_alt", "raise_w", "raise_w_record", "raise_w_day",
                "n_measured", "length_slot", "Length_1_cm", "Length_2_cm", "Length_3_cm",
                "FL_1_cm", "FL_2_cm", "FL_3_cm", "CFL_recorded_cm", "pred_w_kg",
                "TW_calc_kg", "n_len_calc", "ratio_TW_reported_calc")
  for (d_ in c("rec", "lng")) {
    x <- get(d_)
    for (c_ in intersect(num_cols, names(x))) x[[c_]] <- suppressWarnings(as.numeric(x[[c_]]))
    if ("Fishing_Date" %in% names(x)) x$Fishing_Date <- as.Date(substr(as.character(x$Fishing_Date), 1, 10))
    for (c_ in c(grep("^flag_", names(x), value = TRUE), intersect("TW_calc_extrapolated", names(x)))) x[[c_]] <- as_flag(x[[c_]])
    for (c_ in names(x)[vapply(x, is.character, logical(1))])      # missing text written as "<NA>" / "nan" by older exports
      x[[c_]][x[[c_]] %in% c("<NA>", "nan", "NaN", "None", "NaT")] <- NA
    assign(d_, x)
  }
  lng$w_main <- if (identical(CFG$WEIGHTING_MAIN, "catch")) lng$w_catch else 1
  cat(sprintf("Observer data: %s catch records, %s measured fish, %d vessels, fishing seasons %s\n",
              format(nrow(rec), big.mark = ","), format(nrow(lng), big.mark = ","),
              length(unique(lng$Reg_no)), paste(range(lng$fishing_season), collapse = " to ")))
  list(rec = rec, lng = lng)
}
# Length-based catch weight per record, as calc_catch_weight() in cbop_config.py (5 Dec 2026):
#   TW_calc_kg = (TN_Count - fish not raised) x mean predicted weight of the record's ordinary measured fish
#                + predicted weight of the fish not raised (flag_unrepresentative);
#   records with a count but no usable length: mean weight per fish of the stratum, then season x quarter,
#   then season, then all (sum of calculated weights / sum of counts over the own-length records).
calc_catch_weight <- function(rec, lng, lwr = CFG$CALC_LWR, length_col = "FL_cm", lab_max_fl = CFG$LWR_MAIN$range_cm[2]) {
  unrep <- if ("flag_unrepresentative" %in% names(lng)) as_flag(lng$flag_unrepresentative) else rep(FALSE, nrow(lng))
  w <- lwr$a_kg * as.numeric(lng[[length_col]])^lwr$b
  id <- as.character(lng$row_id)
  rid <- as.character(rec$row_id)
  agg <- function(v, g, f) { if (!length(v)) return(rep(NA_real_, length(rid))); as.numeric(tapply(v, g, f)[rid]) }
  z0 <- function(v) ifelse(is.na(v), 0, v)
  n_rep <- z0(agg(w[!unrep], id[!unrep], length))
  mean_w <- agg(w[!unrep], id[!unrep], mean)
  n_unrep <- z0(agg(w[unrep], id[unrep], length))
  sum_unrep <- z0(agg(w[unrep], id[unrep], sum))
  max_FL <- agg(lng$FL_cm, id, max)
  tn <- suppressWarnings(as.numeric(rec$TN_Count))
  has_n <- !is.na(tn) & tn > 0
  own <- has_n & n_rep > 0
  rest <- pmax(tn - n_unrep, 0)
  out <- ifelse(own, rest * mean_w + sum_unrep, NA_real_)
  src <- ifelse(own, "own lengths", ifelse(has_n, "", "no count (TN_Count missing or 0)"))
  stratum <- if ("stratum" %in% names(rec)) as.character(rec$stratum) else rep("all", nrow(rec))
  season_q <- paste0(rec$fishing_season, " | Q", (as.integer(format(as.Date(rec$Fishing_Date), "%m")) - 1) %/% 3 + 1)
  keys <- list(stratum = stratum, season_q = season_q, season = as.character(rec$fishing_season), all = NULL)
  labs_ <- c(stratum = "stratum mean (season x quarter x 5-degree cell)", season_q = "season x quarter mean",
             season = "season mean", all = "overall mean")
  for (k in names(labs_)) {
    todo <- has_n & !own & is.na(out)
    if (!any(todo)) break
    if (k == "all") {
      mw <- rep(sum(out[own]) / sum(tn[own]), sum(todo))
    } else {
      g <- keys[[k]]
      per <- tapply(out[own], g[own], sum) / tapply(tn[own], g[own], sum)
      mw <- as.numeric(per[g[todo]])          # NA when the group has no own-length record
    }
    ok <- !is.na(mw)
    ix <- which(todo)[ok]
    out[ix] <- rest[ix] * mw[ok] + sum_unrep[ix]
    src[ix] <- labs_[[k]]
  }
  n_len <- n_rep + n_unrep
  data.frame(TW_calc_kg = out, TW_calc_source = src, n_len_calc = n_len,
             TW_calc_extrapolated = own & !is.na(max_FL) & max_FL > lab_max_fl,
             flag_more_lengths_than_fish = has_n & n_len > tn)
}

# all-species records (every observed fishing operation): effort for scripts 02 and 12
load_all_species <- function() {
  f <- file.path(SHARED, "cbop_all_species_records_clean.parquet")
  if (!file.exists(f)) stop(f, " not found: run the current export_for_R.py (it now also exports all-species records).")
  a <- as.data.frame(arrow::read_parquet(f))
  for (c_ in intersect(c("TN_Count", "TW_kg", "lat", "lon", "year", "month", "Length_Net_km_New", "No_Panel",
                         "Fishing_Day"), names(a))) a[[c_]] <- suppressWarnings(as.numeric(a[[c_]]))
  for (c_ in intersect(c("Fishing_Date", "trip_start_est"), names(a))) a[[c_]] <- as.Date(substr(as.character(a[[c_]]), 1, 10))
  for (c_ in c(grep("^flag_", names(a), value = TRUE), intersect("is_fishing_activity", names(a)))) a[[c_]] <- as_flag(a[[c_]])
  for (c_ in names(a)[vapply(a, is.character, logical(1))]) a[[c_]][a[[c_]] %in% c("<NA>", "nan", "NaN", "None", "NaT")] <- NA
  cat(sprintf("All-species records: %s (fishing activity: %s)\n", format(nrow(a), big.mark = ","),
              format(sum(a$is_fishing_activity), big.mark = ",")))
  a
}
# n distinct non-missing values (as pandas nunique)
n_distinct <- function(v) as.numeric(length(unique(v[!is.na(v)])))
# value of a named group from a tapply-like named vector, 0 if absent
getv <- function(x, k) { v <- x[as.character(k)]; ifelse(is.na(v), 0, v) }
