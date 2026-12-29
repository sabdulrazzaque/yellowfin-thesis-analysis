# =====================================================================================================
# R08_length_weight.R  -  checks Python script 08 (observer length-weight relationship)
#
#   Single-fish records (TN_Count = 1, one length): ln W = ln a + b ln L, after the same three outlier steps:
#     1. lengths above FL_FLAG_MAX not used;  2. robust screen around a Theil-Sen line (3 robust SD);
#     3. one pass of |studentised residual| > 3 on the least-squares fit.  Then t-test of b = 3.
#   Fully measured records (1-3 fish): TW = a * sum(FL^b), fitted on the log scale (nls).
#   Robust Theil-Sen slope on all single-fish records.
#   Compared with W01 (records used) and W02 (relationships).
#   Lengths are fork length (FL_1_cm..FL_3_cm, converted from the recorded curved length in script 01, 5 Dec 2026).
#   Weight cross-check (W05/W05f) with the laboratory LWR on FL (LWR_MAIN) and Kaymaram et al. (2014), both FL.
#   W10/W10b/W10c/W10d: reported TW_kg against the length-based catch weight TW_calc_kg (recomputed in R).
# =====================================================================================================
source("R00_setup.R")
start_script("R08", "Observer length-weight relationship (Python script 08)")
obs <- load_observer(); rec <- obs$rec
W01 <- read_py("W01_records_used"); W02 <- read_py("W02_length_weight_relationship")
w02 <- function(prefix, col) { i <- row_starting(W02, "model", prefix); if (is.na(i)) NA else W02[[col]][i] }

# Theil-Sen slope (median of all pairwise slopes, as scipy.stats.theilslopes) and intercept median(y) - b median(x)
theil_sen <- function(x, y) {
  o <- order(x); x <- x[o]; y <- y[o]; n <- length(x)
  sl <- vector("list", n - 1)
  for (i in seq_len(n - 1)) {
    dx <- x[(i + 1):n] - x[i]; dy <- y[(i + 1):n] - y[i]
    sl[[i]] <- (dy / dx)[dx > 0]
  }
  b <- stats::median(unlist(sl, use.names = FALSE))
  c(b = b, a = stats::median(y) - b * stats::median(x))
}

L_COLS <- c("FL_1_cm", "FL_2_cm", "FL_3_cm")          # fork length (FL), from script 01
Lm <- as.matrix(rec[, L_COLS])
n_len <- rowSums(!is.na(Lm))
FLMAX_A <- if (is.null(CFG$FL_MAX_ANALYSIS)) CFG$FL_MAX else CFG$FL_MAX_ANALYSIS   # IOTC 239 cm FL, as Python
valid_len <- apply(Lm, 1, function(v) all(v[!is.na(v)] >= CFG$FL_MIN & v[!is.na(v)] <= FLMAX_A))
ok <- !is.na(rec$TW_kg) & rec$TW_kg > 0 & !is.na(rec$TN_Count) & rec$TN_Count > 0 & valid_len & n_len > 0
single <- data.frame(FL = suppressWarnings(apply(Lm, 1, max, na.rm = TRUE)), W = rec$TW_kg, monsoon_season = rec$monsoon_season,
                     fishing_season = rec$fishing_season, province = rec$province)[ok & rec$TN_Count == 1 & n_len == 1, ]
full <- ok & rec$TN_Count == n_len

step("W01 records used", {
  chk("W01", "yellowfin records", pyv(W01, "n", row = "yellowfin_records"), nrow(rec))
  chk("W01", "records with weight and length", pyv(W01, "n", row = "records_with_weight_and_length"), sum(ok))
  chk("W01", "single-fish records", pyv(W01, "n", row = "single_fish_records"), nrow(single))
  chk("W01", "fully measured records (1-3 fish)", pyv(W01, "n", row = "fully_measured_records_1to3_fish"), sum(full))
})

step("W02 single-fish records, log-log least squares", {
  x <- log(single$FL); y <- log(single$W)
  keep <- single$FL <= CFG$FL_FLAG_MAX
  if (sum(keep) >= 10) {
    ts <- theil_sen(x[keep], y[keep])
    rr <- y - (ts[["a"]] + ts[["b"]] * x)
    mad_ <- 1.4826 * stats::median(abs(rr[keep] - stats::median(rr[keep])))
    if (mad_ > 0) keep <- keep & abs(rr - stats::median(rr[keep])) <= 3 * mad_
  }
  fit0 <- stats::lm(y[keep] ~ x[keep])
  idx <- which(keep)
  keep[idx[abs(stats::rstandard(fit0)) > 3]] <- FALSE      # internally studentised residuals, as script 08
  fit <- stats::lm(y[keep] ~ x[keep]); s <- summary(fit)
  b <- coef(fit)[2]; se_b <- s$coefficients[2, 2]; df <- fit$df.residual
  t_iso <- (b - 3) / se_b; p_iso <- 2 * stats::pt(abs(t_iso), df, lower.tail = FALSE)
  pre <- "single-fish records (log-log OLS)"
  chk("W02 single-fish LWR", "n used", w02(pre, "n"), sum(keep))
  chk("W02 single-fish LWR", "outliers removed", w02(pre, "outliers_removed"), sum(!keep))
  chk("W02 single-fish LWR", "b", w02(pre, "b"), b, digits = 6, rel = 1e-5)
  chk("W02 single-fish LWR", "a (g)", w02(pre, "a_g"), exp(coef(fit)[1]) * 1000, digits = 6, rel = 1e-4)
  chk("W02 single-fish LWR", "b 95% CI low", w02(pre, "b_95CI_low"), confint(fit)[2, 1], digits = 6, rel = 1e-5)
  chk("W02 single-fish LWR", "b 95% CI high", w02(pre, "b_95CI_high"), confint(fit)[2, 2], digits = 6, rel = 1e-5)
  chk("W02 single-fish LWR", "r2", w02(pre, "r2"), s$r.squared, digits = 6, rel = 1e-5)
  chk("W02 single-fish LWR", "t (b = 3)", w02(pre, "t_b_eq_3"), t_iso, digits = 6, rel = 1e-5)
  A_KG <- exp(coef(fit)[[1]]); B_ <- b[[1]]
  single_k <- single[keep, ]
  save_model(fit, "R08_LWR_single_fish_loglog",
             extra = sprintf("ln W = ln a + b ln L on %d single-fish records (%d outliers removed); a = %.6g kg, b = %.4f; t(b=3) = %.3f, p = %.3g",
                             sum(keep), sum(!keep), A_KG, B_, t_iso, p_iso))
  pd_ <- data.frame(FL = single$FL, W = single$W, used = ifelse(keep, "used", "outlier removed"))
  cv <- data.frame(FL = seq(min(single$FL[keep]), max(single$FL[keep]), length.out = 200))
  cv$W <- A_KG * cv$FL^B_; cv$curve <- sprintf("observer: W = %.3g L^%.2f", A_KG, B_)
  cl <- cv; cl$W <- CFG$LWR_MAIN$a_kg * cl$FL^CFG$LWR_MAIN$b; cl$curve <- sprintf("laboratory (FL): W = %.3g L^%.2f", CFG$LWR_MAIN$a_kg, CFG$LWR_MAIN$b)
  p <- ggplot(pd_, aes(FL, W)) + geom_point(aes(colour = used), size = 1.2, alpha = 0.6) +
    geom_line(data = rbind(cv, cl), aes(linetype = curve), linewidth = 0.8) +
    scale_colour_manual(values = c(used = "#5b9bd5", `outlier removed` = "#e06666")) +
    labs(x = "Fork length (cm)", y = "Recorded weight (kg)", colour = NULL, linetype = NULL,
         title = "Observer length-weight, single-fish records (R)") + theme_yft + theme(legend.box = "vertical")
  save_fig(p, "R08_F01_length_weight_single_fish")
})

step("W02 fully measured records, TW = a * sum(FL^b)", {
  Lf <- Lm[full, , drop = FALSE]; Wf <- rec$TW_kg[full]
  if (length(Wf) >= 10) {
    # 1. exact search for b: for each b the best ln a has a formula (mean residual), so only b is searched
    sse_b <- function(b) { la <- mean(log(Wf) - log(rowSums(Lf^b, na.rm = TRUE))); sum((log(Wf) - la - log(rowSums(Lf^b, na.rm = TRUE)))^2) }
    #    a fine grid first, then refined around the lowest point (safe even if the error curve had several dips)
    grid_b <- seq(1, 4.5, by = 0.005)
    b0 <- grid_b[which.min(vapply(grid_b, sse_b, 0))]
    b_hat <- stats::optimize(sse_b, c(b0 - 0.01, b0 + 0.01), tol = 1e-10)$minimum
    la_hat <- mean(log(Wf) - log(rowSums(Lf^b_hat, na.rm = TRUE)))
    # 2. standard errors from the Jacobian at the optimum, as Python (s2 * (J'J)^-1).
    #    (nls is not used: it silently drops records with fewer than 3 lengths, because they contain NA.)
    S <- rowSums(Lf^b_hat, na.rm = TRUE); D <- rowSums(Lf^b_hat * log(Lf), na.rm = TRUE)
    res <- log(Wf) - la_hat - log(S)
    J <- cbind(la = -1, b = -D / S)
    s2 <- sum(res^2) / (length(Wf) - 2)
    se <- sqrt(diag(s2 * solve(crossprod(J))))
    s <- rbind(la = c(la_hat, se[1]), b = c(b_hat, se[2]))
    cat(sprintf("  fully measured records: %d, b = %.4f (SE %.4f), error sum of squares %.4f\n", length(Wf), b_hat, se[2], sum(res^2)))
    save_model(list(model = "TW = a * sum(FL^b), fitted on the log scale", records = length(Wf), ln_a = la_hat, a_kg = exp(la_hat),
                    b = b_hat, SE_ln_a = se[[1]], SE_b = se[[2]], residual_SS = sum(res^2)),
               "R08_LWR_fully_measured_records")
    pre <- "fully measured records"
    chk("W02 fully measured", "n records", w02(pre, "n"), length(Wf))
    chk("W02 fully measured", "b", w02(pre, "b"), s["b", 1], digits = 6, rel = 1e-4)
    chk("W02 fully measured", "b SE", w02(pre, "b_SE"), s["b", 2], digits = 6, rel = 1e-3)
    chk("W02 fully measured", "a (g)", w02(pre, "a_g"), exp(s["la", 1]) * 1000, digits = 6, rel = 1e-3)
  }
})

step("W02 robust Theil-Sen, all single-fish records", {
  ts <- theil_sen(log(single$FL), log(single$W))
  pre <- "single-fish records, robust Theil-Sen"
  chk("W02 Theil-Sen", "b", w02(pre, "b"), ts[["b"]], digits = 6, rel = 1e-6)
  chk("W02 Theil-Sen", "a (g)", w02(pre, "a_g"), exp(ts[["a"]]) * 1000, digits = 6, rel = 1e-5)
})

step("W03 ANCOVA (single-fish records): do slopes or intercepts differ?", {
  W03 <- read_py("W03_lwr_ancova")
  for (f in c("monsoon_season", "fishing_season", "province")) {
    d <- single_k[!is.na(single_k[[f]]), ]
    lv <- names(which(table(d[[f]]) >= 5)); d <- d[d[[f]] %in% lv, ]
    if (length(lv) < 2) next
    d$x <- log(d$FL); d$y <- log(d$W); d$g <- factor(d[[f]])
    m0 <- stats::lm(y ~ x, d); m1 <- stats::lm(y ~ x + g, d); m2 <- stats::lm(y ~ x * g, d)
    a12 <- stats::anova(m1, m2); a01 <- stats::anova(m0, m1)
    i <- if (is.null(W03)) integer(0) else which(W03$factor == f)
    g <- function(col) if (length(i)) W03[[col]][i[1]] else NA
    chk("W03 ANCOVA", paste(f, "| F slopes"), g("F_slopes"), a12$F[2], digits = 5, rel = 1e-6)
    chk("W03 ANCOVA", paste(f, "| p slopes differ"), g("p_slopes_differ"), a12$`Pr(>F)`[2], digits = 5, rel = 1e-5)
    chk("W03 ANCOVA", paste(f, "| F intercepts"), g("F_intercepts"), a01$F[2], digits = 5, rel = 1e-6)
    chk("W03 ANCOVA", paste(f, "| p intercepts differ"), g("p_intercepts_differ"), a01$`Pr(>F)`[2], digits = 5, rel = 1e-5)
  }
})

step("W05 / W05f / W09 weight cross-check (recorded vs predicted weight)", {
  W05 <- read_py("W05_weight_crosscheck_by_season"); W05f <- read_py("W05f_weight_crosscheck_as_lab_L05")
  W09 <- read_py("W09_measured_length_and_weight_by_record_size")
  La <- Lm; La[!is.na(La) & !(La >= CFG$FL_MIN & La <= FLMAX_A)] <- NA            # a length outside the range is dropped on its own
  nval <- rowSums(!is.na(La))
  xok <- !is.na(rec$TW_kg) & rec$TW_kg > 0 & !is.na(rec$TN_Count) & rec$TN_Count >= 1 & nval >= 1
  L_ <- La[xok, , drop = FALSE]; x <- rec[xok, ]
  obs_w <- x$TW_kg / x$TN_Count
  pred <- rowMeans(CFG$LWR_MAIN$a_kg * L_^CFG$LWR_MAIN$b, na.rm = TRUE)
  predK <- rowMeans(CFG$KAYMARAM_LWR_SFL$a_kg * L_^CFG$KAYMARAM_LWR_SFL$b, na.rm = TRUE)
  ratio <- obs_w / pred; ratioK <- obs_w / predK
  rg <- CFG$LWR_MAIN$range_cm
  in_rng <- apply(is.na(L_) | (L_ >= rg[1] & L_ <= rg[2]), 1, all)
  fm <- in_rng & nval[xok] == x$TN_Count
  one <- x$TN_Count == 1
  sets_ <- list("all records" = rep(TRUE, nrow(x)), "all records, single-fish" = one,
                "fully measured, all in lab range" = fm, "fully measured, all in lab range, single-fish" = fm & one)
  for (nm in names(sets_)) {
    m <- sets_[[nm]]; i <- if (is.null(W05f)) NA else match(nm, W05f$subset)
    chk("W05f (= lab L05)", paste(nm, "| records"), if (is.na(i)) NA else W05f$records[i], sum(m))
    chk("W05f (= lab L05)", paste(nm, "| median recorded / predicted, lab LWR on FL"),
        if (is.na(i)) NA else W05f$median_ratio_lab_LWR[i], stats::median(ratio[m]), digits = 3)
    chk("W05f (= lab L05)", paste(nm, "| median ratio, Kaymaram 2014"),
        if (is.na(i)) NA else W05f$median_ratio_Kaymaram2014[i], stats::median(ratioK[m]), digits = 3)
  }
  chk("W05 all records", "median recorded / predicted", pyv(W05, "50%", row = "all"), stats::median(ratio), digits = 3)
  chk("W05 all records", "% flagged (< 0.5 or > 2)", pyv(W05, "pct_flagged", row = "all"), 100 * mean(ratio < 0.5 | ratio > 2), digits = 3)
  mfl <- rowMeans(L_, na.rm = TRUE)
  rho1 <- suppressWarnings(stats::cor(x$TN_Count, mfl, method = "spearman"))
  rho2 <- suppressWarnings(stats::cor(x$TN_Count, ratio, method = "spearman"))
  chk("W09 measured size vs catch size", "Spearman rho, TN_Count vs mean measured FL",
      pyv(W09, "mean_measured_FL_cm", row = "Spearman vs TN_Count (all records)"), rho1, digits = 4)
  chk("W09 measured size vs catch size", "Spearman rho, TN_Count vs recorded/predicted",
      pyv(W09, "median_ratio_recorded_predicted", row = "Spearman vs TN_Count (all records)"), rho2, digits = 4)
})

step("W08 weight recording precision", {
  W08 <- read_py("W08_weight_recording_precision")
  tw <- rec$TW_kg[!is.na(rec$TW_kg) & rec$TW_kg > 0]
  chk("W08 precision", "records with weight", pyv(W08, "value", row = "records_with_weight"), length(tw))
  chk("W08 precision", "% whole kg", pyv(W08, "value", row = "pct_whole_kg"), 100 * mean(tw %% 1 == 0), digits = 1)
  chk("W08 precision", "% multiple of 5 kg", pyv(W08, "value", row = "pct_multiple_of_5_kg"), 100 * mean(tw %% 5 == 0), digits = 1)
})

# ---------------------------------------------------------------- W10: reported TW_kg vs length-based catch weight
obs_l <- obs$lng
cwR <- calc_catch_weight(rec, obs_l)                     # recomputed in R (R01 compares it record by record)
rec$TWc_R <- cwR$TW_calc_kg; rec$srcR <- cwR$TW_calc_source; rec$extR <- cwR$TW_calc_extrapolated
rec$day_id <- if ("fishing_day_id" %in% names(rec)) as.character(rec$fishing_day_id) else paste(rec$Reg_no, rec$Fishing_Date)
w10_summary <- function(g) {
  c(records = nrow(g), fishing_days = n_distinct(g$day_id), fish_counted = sum(g$TN_Count, na.rm = TRUE),
    reported_t = sum(g$TW_kg) / 1000, calculated_t = sum(g$TWc_R) / 1000,
    calculated_over_reported = sum(g$TWc_R) / sum(g$TW_kg),
    median_record_ratio_reported_over_calc = stats::median(g$TW_kg / g$TWc_R),
    pct_records_own_lengths = 100 * mean(g$srcR == "own lengths"), pct_records_extrapolated = 100 * mean(g$extR))
}
# day-bootstrap CI of calculated / reported (not seeded like numpy: shown as INFO)
ratio_ci_R <- function(g, B = 1000) {
  dd <- rowsum(cbind(g$TW_kg, g$TWc_R), g$day_id)
  if (nrow(dd) < 10) return(c(NA, NA))
  set.seed(20261205)
  v <- replicate(B, { i <- sample.int(nrow(dd), replace = TRUE); sum(dd[i, 2]) / sum(dd[i, 1]) })
  stats::quantile(v, c(0.025, 0.975), type = 7, names = FALSE)
}
cw <- rec[!is.na(rec$TW_kg) & rec$TW_kg > 0 & !is.na(rec$TWc_R) & rec$TWc_R > 0, ]

step("W10 reported vs length-based catch weight, by fishing season", {
  W10 <- read_py("W10_reported_vs_length_based_catch_weight_by_season")
  out <- list()
  for (se in c(sort(unique(cw$fishing_season)), "all seasons")) {
    g <- if (se == "all seasons") cw else cw[cw$fishing_season == se, ]
    r <- w10_summary(g)
    for (nm in names(r)) chk("W10 by season", paste(se, "|", nm), pyv(W10, nm, row = se), r[[nm]], digits = 3)
    ci <- ratio_ci_R(g)
    chk("W10 by season", paste(se, "| CI95 low (day bootstrap)"), pyv(W10, "CI95_low", row = se), ci[1], kind = "info",
        note = "bootstrap: R and numpy draw different random samples")
    chk("W10 by season", paste(se, "| CI95 high (day bootstrap)"), pyv(W10, "CI95_high", row = se), ci[2], kind = "info",
        note = "bootstrap: R and numpy draw different random samples")
    out[[se]] <- data.frame(fishing_season = se, t(round(c(r, CI95_low = ci[1], CI95_high = ci[2]), 3)), check.names = FALSE)
  }
  k_all <- "all records with TW_calc_kg (incl. no reported weight)"
  chk("W10 by season", "all records with TW_calc_kg | calculated_t", pyv(W10, "calculated_t", row = k_all),
      sum(rec$TWc_R, na.rm = TRUE) / 1000, digits = 3)
  save_r_table(do.call(rbind, out), "R08_W10_reported_vs_length_based_by_season")
})

step("W10b by catch size", {
  W10b <- read_py("W10b_reported_vs_length_based_by_catch_size")
  cs <- cut(cw$TN_Count, c(0, 1, 5, 10, 30, 100, Inf), labels = c("1", "2-5", "6-10", "11-30", "31-100", ">100"))
  tot_diff <- sum(cw$TWc_R) - sum(cw$TW_kg)
  for (k in levels(cs)) {
    g <- cw[!is.na(cs) & cs == k, ]
    if (!nrow(g)) next
    r <- w10_summary(g)
    for (nm in c("records", "calculated_over_reported", "median_record_ratio_reported_over_calc", "reported_t", "calculated_t"))
      chk("W10b by catch size", paste(k, "fish |", nm), pyv(W10b, nm, row = k), r[[nm]], digits = 3)
    chk("W10b by catch size", paste(k, "fish | share of total difference (%)"), pyv(W10b, "share_of_total_difference_pct", row = k),
        100 * (sum(g$TWc_R) - sum(g$TW_kg)) / tot_diff, digits = 3)
  }
})

step("W10c sensitivity of calculated / reported", {
  W10c <- read_py("W10c_length_based_catch_weight_sensitivity")
  has_w <- !is.na(rec$TW_kg) & rec$TW_kg > 0
  inrng <- !rec$extR & rec$srcR == "own lengths"
  p99 <- stats::quantile(rec$TN_Count[has_w], 0.99, type = 7, names = FALSE, na.rm = TRUE)
  sc <- list(list("Main: lab LWR on FL", rec$TWc_R, has_w),
             list("Records with their own lengths only", rec$TWc_R, has_w & rec$srcR == "own lengths"),
             list("Only records with all lengths inside the lab range", rec$TWc_R, has_w & inrng),
             list("Largest 1% of catches removed", rec$TWc_R, has_w & !is.na(rec$TN_Count) & rec$TN_Count <= p99))
  alts <- list(list("IOTC standard LWR", CFG$IOTC_LWR_SFL, "FL_cm"), list("Kaymaram et al. 2014", CFG$KAYMARAM_LWR_SFL, "FL_cm"))
  if ("CFL_recorded_cm" %in% names(obs_l)) alts <- c(list(list("Lab LWR on curved FL", CFG$LAB_LWR_CFL, "CFL_recorded_cm")), alts)
  for (a in alts) sc[[length(sc) + 1]] <- list(a[[1]], calc_catch_weight(rec, obs_l, lwr = a[[2]], length_col = a[[3]])$TW_calc_kg, has_w)
  for (z in sc) {
    m <- z[[3]] & !is.na(z[[2]]) & z[[2]] > 0
    i <- if (is.null(W10c)) NA else row_starting(W10c, "scenario", z[[1]])
    py <- function(col) if (is.na(i)) NA else W10c[[col]][i]
    chk("W10c sensitivity", paste(z[[1]], "| records"), py("records"), sum(m))
    chk("W10c sensitivity", paste(z[[1]], "| calculated_t"), py("calculated_t"), sum(z[[2]][m]) / 1000, digits = 3)
    chk("W10c sensitivity", paste(z[[1]], "| calculated / reported"), py("calculated_over_reported"),
        sum(z[[2]][m]) / sum(rec$TW_kg[m]), digits = 3)
  }
})

step("W10d every fishing day (counts only; table is private)", {
  W10d <- read_py("W10d_reported_vs_calculated_by_fishing_day")
  rep_ <- tapply(rec$TW_kg, rec$day_id, sum, na.rm = TRUE)
  cal_ <- tapply(rec$TWc_R, rec$day_id, sum, na.rm = TRUE)
  ratio <- ifelse(cal_ > 0 & rep_ > 0, rep_ / cal_, NA)
  chk("W10d by fishing day", "fishing days", if (is.null(W10d)) NA else nrow(W10d), length(rep_))
  chk("W10d by fishing day", "days with reported < half calculated",
      if (is.null(W10d)) NA else sum(W10d$check == "reported < half calculated", na.rm = TRUE), sum(ratio < 0.5, na.rm = TRUE))
  chk("W10d by fishing day", "days with reported > double calculated",
      if (is.null(W10d)) NA else sum(W10d$check == "reported > double calculated", na.rm = TRUE), sum(ratio > 2, na.rm = TRUE))
  chk("W10d by fishing day", "median reported / calculated per day",
      if (is.null(W10d)) NA else stats::median(W10d$ratio_reported_over_calc, na.rm = TRUE), stats::median(ratio, na.rm = TRUE), digits = 3)
})

save_checks()
