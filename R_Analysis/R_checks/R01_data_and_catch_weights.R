# =====================================================================================================
# R01_data_and_catch_weights.R  -  checks Python script 01 (cleaned data and catch weights)
#
#   1. The Parquet hand-over kept every row (counts against Python tables T02, T15).
#   2. The sampling strata (fishing season x quarter x 5-degree cell) are rebuilt in R from date and position.
#   3. The catch weights (catch-at-length raising) are recomputed in R from the record catches:
#        record raising = TN_Count / fish measured in the record (1 for "unrepresentative" fish)
#        stratum scaling = stratum catch (all records, also those without lengths) / sum of raised fish
#      and compared fish by fish with w_catch, w_catch_capped and w_catch_alt written by Python.
#   4. (5 Dec 2026) The conversion of the recorded curved lengths to straight fork length (FL) and the
#      length-based catch weight TW_calc_kg (QC_13) are recomputed in R.
# =====================================================================================================
source("R00_setup.R")
start_script("R01", "Cleaned data and catch weights (Python script 01)")
obs <- load_observer(); rec <- obs$rec; lng <- obs$lng

step("row counts", {
  t02 <- read_py("T02_descriptives_overall")
  chk("row counts", "measured fish (T02 n)", pyv(t02, "n"), nrow(lng))
  t15 <- read_py("T15_sampling_intensity_fish_per_tonne")
  if (!is.null(t15)) {
    i <- which(t15[[1]] == "all")
    chk("row counts", "measured fish (T15 total)", if (length(i)) t15$fish_measured[i[1]] else NA, nrow(lng))
    chk("row counts", "yellowfin catch, fish (T15 total)", if (length(i)) t15$catch_fish[i[1]] else NA,
        sum(rec$TN_Count, na.rm = TRUE), digits = 2)
    chk("row counts", "yellowfin catch, t (T15 total)", if (length(i)) t15$catch_t[i[1]] else NA,
        sum(rec$TW_kg, na.rm = TRUE) / 1000, digits = 2)
  }
  cnt <- data.frame(item = c("catch records", "measured fish", "vessels", "fishing seasons", "vessel-days with yellowfin"),
                    value = c(nrow(rec), nrow(lng), length(unique(lng$Reg_no)), length(unique(lng$fishing_season)),
                              length(unique(rec$fishing_day_id))))
  print(cnt, row.names = FALSE)
  save_r_table(cnt, "R01_data_counts")
})

step("strata rebuilt in R", {
  stratum_of <- function(d) {
    q <- (as.integer(format(d$Fishing_Date, "%m")) - 1) %/% 3 + 1
    cd <- CFG$STRATUM_CELL_DEG
    cell <- ifelse(is.na(d$lat) | is.na(d$lon), "no position",
                   paste0(sprintf("%.0f", floor(d$lat / cd) * cd), "N_", sprintf("%.0f", floor(d$lon / cd) * cd), "E"))
    paste0(d$fishing_season, " | Q", q, " | ", cell)
  }
  rec$stratum_R <- stratum_of(rec); lng$stratum_R <- stratum_of(lng)
  chk("strata", "records with the same stratum label in R and Python (%)", 100,
      100 * mean(rec$stratum_R == rec$stratum), digits = 6)
  chk("strata", "fish with the same stratum label in R and Python (%)", 100,
      100 * mean(lng$stratum_R == lng$stratum), digits = 6)
})

step("catch weights recomputed in R", {
  unrep <- if ("flag_unrepresentative" %in% names(lng)) lng$flag_unrepresentative else rep(FALSE, nrow(lng))
  # 1. record raising
  n_meas <- ave(rep(1, nrow(lng)), lng$row_id, FUN = length)
  tn <- lng$TN_Count
  r_rec <- ifelse(!is.na(tn) & tn >= n_meas, tn / n_meas, 1)
  r_rec[unrep] <- 1
  # 2. vessel-day raising (sensitivity): the day's yellowfin catch raised from all lengths of that day
  day_TN <- tapply(rec$TN_Count, rec$fishing_day_id, sum, na.rm = TRUE)
  day_L  <- table(lng$fishing_day_id)
  dTN <- as.numeric(day_TN[lng$fishing_day_id]); dL <- as.numeric(day_L[lng$fishing_day_id])
  r_day <- ifelse(!is.na(dTN) & dTN >= dL, dTN / dL, 1)
  r_day[unrep] <- 1
  r_main <- if (identical(CFG$RAISE_UNIT, "record")) r_rec else r_day
  r_alt  <- if (identical(CFG$RAISE_UNIT, "record")) r_day else r_rec
  cap <- unname(stats::quantile(r_main, CFG$RAISE_CAP_PCTL / 100, type = 7))    # = numpy percentile (linear)
  r_cap <- pmin(r_main, cap)
  # 3. stratum scaling: raised numbers scaled to the stratum's total catch (all records)
  st_tn <- tapply(rec$TN_Count, rec$stratum, sum, na.rm = TRUE)
  scale_to_stratum <- function(r) r * as.numeric(st_tn[lng$stratum]) / as.numeric(tapply(r, lng$stratum, sum)[lng$stratum])
  W <- list(w_catch = scale_to_stratum(r_main), w_catch_capped = scale_to_stratum(r_cap),
            w_catch_alt = scale_to_stratum(r_alt))
  if ("raise_w_record" %in% names(lng))
    chk("catch weights", "record raising factor: largest |R - Python|", 0, max(abs(r_rec - lng$raise_w_record)), tol = 1e-8)
  for (nm in names(W)) {
    chk("catch weights", paste0(nm, ": largest |R - Python| for one fish"), 0, max(abs(W[[nm]] - lng[[nm]]), na.rm = TRUE),
        tol = 1e-6, rel = 0)
    chk("catch weights", paste0(nm, ": total raised fish"), sum(lng[[nm]]), sum(W[[nm]]), tol = 1e-4)
  }
  chk("catch weights", sprintf("cap of raising factors (P%g)", CFG$RAISE_CAP_PCTL),
      if ("raise_w_capped" %in% names(lng)) max(lng$raise_w_capped) else NA, cap, tol = 1e-8)
  # How much of the catch sits in strata without any measured fish (these cannot be raised)
  unsampled <- setdiff(names(st_tn), unique(lng$stratum))
  cat(sprintf("  strata: %d, without lengths: %d (%.1f%% of the yellowfin catch in numbers)\n",
              length(st_tn), length(unsampled), 100 * sum(st_tn[unsampled]) / sum(st_tn)))
})

step("QC_04 completeness by fishing season", {
  q4 <- read_py("QC_04_completeness_by_season")
  for (se in sort(unique(rec$fishing_season))) {
    m <- rec$fishing_season == se
    r <- c(records = sum(m), trips = n_distinct(rec$trip_id[m]), vessels = n_distinct(rec$Reg_no[m]),
           fishing_days = n_distinct(rec$fishing_day_id[m]), fish_counted = sum(rec$TN_Count[m], na.rm = TRUE),
           pct_records_with_length = 100 * mean(!is.na(rec$Length_1_cm[m])), pct_valid_position = 100 * mean(!is.na(rec$lat[m])),
           fish_measured = sum(lng$fishing_season == se))
    r[["pct_fish_measured"]] <- 100 * r[["fish_measured"]] / r[["fish_counted"]]
    for (nm in names(r)) chk("QC_04 completeness", paste(se, nm), pyv(q4, nm, row = se), r[[nm]], digits = 1)
  }
})

step("QC_05 digit preference", {
  q5 <- read_py("QC_05_digit_preference")
  dg <- round(lng$CFL_recorded_cm) %% 10                          # recorded values; round half to even, as numpy
  obs_ <- tabulate(dg + 1, nbins = 10)
  for (k in 0:9) chk("QC_05 digit preference", paste("lengths ending in", k), pyv(q5, "count", row = k), obs_[k + 1])
  n05 <- obs_[1] + obs_[6]
  chk("QC_05 digit preference", "share ending in 0 or 5 (%)", pyv(q5, "percent", row = "share_0_or_5_%"), 100 * n05 / sum(obs_), digits = 4)
  cs <- stats::chisq.test(obs_)
  chk("QC_05 digit preference", "chi-square, uniform digits", pyv(q5, "count", row = "chi2_uniform_10_digits (stat, p)"),
      cs$statistic, digits = 4, rel = 1e-6)
  bt <- stats::binom.test(n05, sum(obs_), 0.2, alternative = "greater")
  chk("QC_05 digit preference", "binomial p (0/5 > 20%)", pyv(q5, "percent", row = "binomial_0/5_>20% (p)"), bt$p.value, digits = 4)
})

step("QC_06 length order", {
  q6 <- read_py("QC_06_length_order")
  for (pr in list(c("L1 vs L2", "Length_1_cm", "Length_2_cm"), c("L2 vs L3", "Length_2_cm", "Length_3_cm"))) {
    a <- rec[[pr[2]]]; b <- rec[[pr[3]]]
    chk("QC_06 length order", paste(pr[1], "pairs compared"), pyv(q6, "pairs_compared", row = pr[1]), sum(!is.na(a) & !is.na(b)))
    chk("QC_06 length order", paste(pr[1], "first >= second"), pyv(q6, "first_>=_second", row = pr[1]), sum(a >= b, na.rm = TRUE))
  }
})

step("QC_09 vessel-day sampling", {
  q9 <- read_py("QC_09_vessel_day_sampling")
  day_rec <- table(rec$fishing_day_id)
  day_len <- table(factor(lng$fishing_day_id, levels = names(day_rec)))
  chk("QC_09 vessel-days", "vessel-days with yellowfin", pyv(q9, "value", row = "vessel-days with yellowfin"), length(day_rec))
  chk("QC_09 vessel-days", "with 1 yellowfin record", pyv(q9, "value", row = "vessel-days with 1 yft record"), sum(day_rec == 1))
  chk("QC_09 vessel-days", "with > 1 yellowfin record", pyv(q9, "value", row = "vessel-days with > 1 yft record"), sum(day_rec > 1))
  chk("QC_09 vessel-days", "with > 3 lengths", pyv(q9, "value", row = "vessel-days with > 3 lengths"), sum(day_len > 3))
  chk("QC_09 vessel-days", "with 0 lengths", pyv(q9, "value", row = "vessel-days with 0 lengths"), sum(day_len == 0))
  chk("QC_09 vessel-days", "mean yellowfin records per vessel-day", pyv(q9, "value", row = "mean yft records per vessel-day"),
      mean(day_rec), digits = 3)
})

step("QC_10 sampling strata", {
  q10 <- read_py("QC_10_strata_catch_and_sampling")
  st_fish <- tapply(rec$TN_Count, rec$stratum, sum, na.rm = TRUE)
  st_meas <- getv(table(lng$stratum), names(st_fish))
  chk("QC_10 strata", "number of strata", if (is.null(q10)) NA else nrow(q10), length(st_fish))
  chk("QC_10 strata", "strata with lengths", if (is.null(q10)) NA else sum(as_flag(q10$sampled)), sum(st_meas > 0))
  if (!is.null(q10)) {
    i <- match(names(st_fish), q10[[1]])
    chk("QC_10 strata", "largest |difference| in stratum catch (fish)", 0, max(abs(q10$catch_fish[i] - st_fish), na.rm = TRUE), tol = 0.006)
    chk("QC_10 strata", "largest |difference| in fish measured per stratum", 0, max(abs(q10$fish_measured[i] - st_meas), na.rm = TRUE))
  }
})

step("length conversion to FL (script 01)", {
  a <- CFG$SFL_FROM_CFL
  chk("FL conversion", "largest |FL_cm - (0.781 + 0.9326 x recorded)| over all measured fish", 0,
      max(abs(lng$FL_cm - recorded_cfl_to_fl(lng$CFL_recorded_cm)), na.rm = TRUE), tol = 1e-6)
  for (j in 1:3) {
    r_ <- rec[[paste0("Length_", j, "_cm")]]; f_ <- rec[[paste0("FL_", j, "_cm")]]
    chk("FL conversion", sprintf("records: largest |FL_%d_cm - conversion of Length_%d_cm|", j, j), 0,
        max(c(0, abs(f_ - recorded_cfl_to_fl(r_))), na.rm = TRUE), tol = 1e-6)
  }
  chk("FL conversion", sprintf("measured fish with a recorded length outside %g-%g cm (should be 0)",
                               CFG$FL_MIN_RECORDED, CFG$FL_MAX_RECORDED), 0,
      sum(lng$CFL_recorded_cm < CFG$FL_MIN_RECORDED | lng$CFL_recorded_cm > CFG$FL_MAX_RECORDED, na.rm = TRUE))
  if (identical(CFG$LENGTH_FILTER, "IOTC"))
    chk("FL conversion", sprintf("measured fish above the IOTC maximum %g cm FL (should be 0)", CFG$IOTC_YFT_SFL_MAX), 0,
        sum(lng$FL_cm > CFG$IOTC_YFT_SFL_MAX, na.rm = TRUE))
  q1c <- read_py("QC_01c_lengths_out_of_range")
  if (!is.null(q1c) && "CFL_recorded_cm" %in% names(q1c))
    chk("FL conversion", "QC_01c removed lengths: largest |FL_cm - conversion of the recorded length|", 0,
        max(abs(q1c$FL_cm - recorded_cfl_to_fl(q1c$CFL_recorded_cm)), na.rm = TRUE), digits = 6)
  q1d <- read_py("QC_01d_lengths_above_known_maximum")
  chk("FL conversion", sprintf("lengths kept but above %g cm FL (QC_01d rows)", CFG$FL_FLAG_MAX),
      if (is.null(q1d)) 0 else nrow(q1d), sum(lng$FL_cm > CFG$FL_FLAG_MAX, na.rm = TRUE))
  chk("FL conversion", "FL_MIN = conversion of FL_MIN_RECORDED", recorded_cfl_to_fl(CFG$FL_MIN_RECORDED), CFG$FL_MIN, tol = 1e-6)
  chk("FL conversion", "FL_MAX = conversion of FL_MAX_RECORDED", recorded_cfl_to_fl(CFG$FL_MAX_RECORDED), CFG$FL_MAX, tol = 1e-6)
  chk("FL conversion", "class width = 5 x slope (cm FL)", 5 * a[2], BIN, tol = 1e-9)
})

step("QC_13 length-based catch weight (TW_calc_kg)", {
  cw <- calc_catch_weight(rec, lng)
  if (!"TW_calc_kg" %in% names(rec)) stop("records have no TW_calc_kg - rerun Python script 01 and export_for_R.py")
  d_ <- abs(cw$TW_calc_kg - rec$TW_calc_kg)
  chk("QC_13 catch weight", "records where R and Python TW_calc_kg are both missing or both present (%)", 100,
      100 * mean(is.na(cw$TW_calc_kg) == is.na(rec$TW_calc_kg)), digits = 6)
  chk("QC_13 catch weight", "largest |R - Python| TW_calc_kg per record (kg)", 0, max(c(0, d_), na.rm = TRUE), tol = 1e-6)
  chk("QC_13 catch weight", "records with the same TW_calc_source (%)", 100,
      100 * mean(ifelse(is.na(rec$TW_calc_source), "", rec$TW_calc_source) == cw$TW_calc_source), digits = 6)
  chk("QC_13 catch weight", "records extrapolated (fish above the lab range)", sum(as_flag(rec$TW_calc_extrapolated)),
      sum(cw$TW_calc_extrapolated))
  q13 <- read_py("QC_13_length_based_catch_weight")
  src <- ifelse(cw$TW_calc_source == "", "not calculated", cw$TW_calc_source)
  for (k in c(sort(unique(src)), "all records")) {
    m <- if (k == "all records") rep(TRUE, nrow(rec)) else src == k
    chk("QC_13 catch weight", paste(k, "| records"), pyv(q13, "records", row = k), sum(m))
    chk("QC_13 catch weight", paste(k, "| fish counted"), pyv(q13, "fish_counted", row = k), sum(rec$TN_Count[m], na.rm = TRUE), digits = 3)
    chk("QC_13 catch weight", paste(k, "| reported TW_kg"), pyv(q13, "reported_TW_kg", row = k), sum(rec$TW_kg[m], na.rm = TRUE), digits = 3)
    chk("QC_13 catch weight", paste(k, "| calculated TW_calc_kg"), pyv(q13, "calculated_TW_kg", row = k),
        sum(cw$TW_calc_kg[m], na.rm = TRUE), digits = 3)
    chk("QC_13 catch weight", paste(k, "| calculated / reported"), pyv(q13, "calculated_over_reported", row = k),
        sum(cw$TW_calc_kg[m], na.rm = TRUE) / sum(rec$TW_kg[m], na.rm = TRUE), digits = 3)
  }
  save_r_table(cbind(rec[, c("row_id", "TN_Count", "TW_kg")], cw), "R01_TW_calc_kg_by_record")
})

save_checks()
