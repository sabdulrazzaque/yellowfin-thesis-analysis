# =====================================================================================================
# R13_summary_consistency.R  -  checks Python script 13 (Chapter4_summary.xlsx, table S02 key results)
#
#   Script 13 computes nothing new: it collects results of 01-12 and computes a few headline numbers itself
#   (% juveniles under each weighting, catch-weighted mean and median). Those headline numbers are recomputed
#   here and compared with the text written in S02_key_results. Script 13's other rows repeat tables that the
#   other R scripts already check (T02, T07, H02, T11, C01, C13 ...). Lab L06 likewise only collects the KEY
#   sheets of L01-L05, which RL_lab_checks.R checks.
# =====================================================================================================
source("R00_setup.R")
start_script("R13", "Chapter 4 summary (Python script 13)")
obs <- load_observer(); lng <- obs$lng
S02 <- read_py("S02_key_results")
num_in <- function(v, k = 1) {                  # k-th number written in a text value such as "93.1%" or "92.5 / 85.0 cm"
  v <- gsub("(?<=[0-9]),(?=[0-9]{3})", "", v, perl = TRUE)     # 1,234.5 -> 1234.5
  m <- regmatches(v, gregexpr("-?[0-9]+(\\.[0-9]+)?", v))[[1]]
  if (length(m) >= k) as.numeric(m[k]) else NA
}
s02 <- function(pred, k = 1) {
  if (is.null(S02)) return(NA)
  i <- which(pred(S02$result)); if (length(i)) num_in(as.character(S02$value[i[1]]), k) else NA
}

step("S02 headline numbers", {
  w <- lng$w_main
  chk("S02 key results", "measured fish (n)", s02(function(r) r == "measured fish (n)"), nrow(lng))
  chk("S02 key results", "% below L50, main weighting",
      s02(function(r) startsWith(r, sprintf("fish below L50 = %.1f", L50)) & endsWith(r, "(MAIN)")), wshare(lng$FL_cm < L50, w), digits = 1)
  chk("S02 key results", "% below L50, unweighted",
      s02(function(r) r == paste0("fish below L50, ", CFG$OTHER_LABEL)), wshare(lng$FL_cm < L50, rep(1, nrow(lng))), digits = 1)
  chk("S02 key results", "% below L50, capped raising factors",
      s02(function(r) startsWith(r, "fish below L50, capped raising factors")), wshare(lng$FL_cm < L50, lng$w_catch_capped), digits = 1)
  chk("S02 key results", "% below L50, other raising unit",
      s02(function(r) startsWith(r, "fish below L50, catch-weighted, raised to")), wshare(lng$FL_cm < L50, lng$w_catch_alt), digits = 1)
  chk("S02 key results", sprintf("%% below L50 sensitivity (%.1f cm FL)", L50_SENS),
      s02(function(r) startsWith(r, sprintf("fish below L50 = %.1f", L50_SENS))), wshare(lng$FL_cm < L50_SENS, w), digits = 1)
  chk("S02 key results", "catch-weighted mean FL",
      s02(function(r) startsWith(r, "mean / median FL")), wmean(lng$FL_cm, w), digits = 1)
  chk("S02 key results", "catch-weighted median FL",
      s02(function(r) startsWith(r, "mean / median FL"), 2), wquantile(lng$FL_cm, w, 0.5), digits = 1)
  r_ <- obs$rec; r_$TWc <- calc_catch_weight(r_, lng)$TW_calc_kg
  b_ <- !is.na(r_$TW_kg) & r_$TW_kg > 0 & !is.na(r_$TWc) & r_$TWc > 0
  isw10 <- function(r) startsWith(r, "catch weight: reported TW_kg vs length-based")
  chk("S02 key results", "catch weight: reported (kg)", s02(isw10, 1), sum(r_$TW_kg[b_]), digits = 0)
  chk("S02 key results", "catch weight: length-based (kg)", s02(isw10, 2), sum(r_$TWc[b_]), digits = 0)
  chk("S02 key results", "catch weight: length-based / reported", s02(isw10, 3), sum(r_$TWc[b_]) / sum(r_$TW_kg[b_]), digits = 2)
  chk("S02 key results", "rows in the key-results table", NA, if (is.null(S02)) NA else nrow(S02), kind = "info",
      note = "the other rows repeat tables checked by R01-R12")
})

save_checks()
