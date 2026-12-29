# =====================================================================================================
# RF08_10_weight_mortality_indicators.R  -  R versions of the figures of Python scripts 08, 09 and 10
#   08: W_F01, W_F02, W_F03, W_F04, W_F05         09: H_F01, H_F02, H_F03, H_F04 (from the R catch curves of R09)
#   10: F10, F10b, F10c, F10d, F10e
# =====================================================================================================
source("RF_setup.R")
start_figs("RF08-10", "Figures of scripts 08-10 (length-weight, mortality, indicators)")
LINF <- CFG$GROWTH_MAIN$Linf; K <- CFG$GROWTH_MAIN$K          # FL, as published
M <- if (identical(CFG$M_MAIN, "IOTC2024")) CFG$M_COMPOSITE_IOTC2024 else 4.118 * K^0.73 * LINF^-0.33
Lopt <- LINF * 3 / (3 + M / K)
aL <- CFG$LWR_MAIN$a_kg; bL <- CFG$LWR_MAIN$b                # laboratory LWR on FL (main)

# ---------------------------------------------------------------- 08 length-weight (observer)
Lm <- as.matrix(rec[, c("FL_1_cm", "FL_2_cm", "FL_3_cm")])      # fork length (FL), from script 01
n_len <- rowSums(!is.na(Lm))
okr <- !is.na(rec$TW_kg) & rec$TW_kg > 0 & !is.na(rec$TN_Count) & rec$TN_Count > 0 & n_len > 0
one <- okr & rec$TN_Count == 1 & n_len == 1
S1 <- data.frame(FL = suppressWarnings(apply(Lm[one, , drop = FALSE], 1, max, na.rm = TRUE)), W = rec$TW_kg[one], month = rec$month[one])
S1 <- S1[S1$FL >= CFG$FL_MIN & S1$FL <= CFG$FL_FLAG_MAX, ]
f1 <- stats::lm(log(W) ~ log(FL), S1); S1$used <- abs(stats::rstandard(f1)) <= 3
f1 <- stats::lm(log(W) ~ log(FL), S1[S1$used, ]); a1 <- exp(coef(f1)[[1]]); b1 <- coef(f1)[[2]]

fig("W_F01_length_weight", w = 7, h = 4.5, {
  cv <- data.frame(FL = seq(min(S1$FL), max(S1$FL), length.out = 200))
  cv <- rbind(data.frame(FL = cv$FL, W = a1 * cv$FL^b1, curve = sprintf("observer single-fish: W = %.3g L^%.2f", a1, b1)),
              data.frame(FL = cv$FL, W = aL * cv$FL^bL, curve = sprintf("laboratory (FL): W = %.3g L^%.2f", aL, bL)))
  ggplot(S1, aes(FL, W)) + geom_point(aes(colour = ifelse(used, "used", "outlier")), size = 1, alpha = 0.5) +
    geom_line(data = cv, aes(linetype = curve), linewidth = 0.8) +
    scale_colour_manual(values = c(used = C_BAR, outlier = "#e06666"), name = NULL) +
    labs(x = "Fork length (cm)", y = "Recorded weight (kg)", linetype = NULL,
         title = "Length-weight check, observer single-fish records (rounded weights) (R)") + theme_yft + theme(legend.box = "vertical")
})
X <- { La <- Lm; La[!is.na(La) & !(La >= CFG$FL_MIN & La <= (if (is.null(CFG$FL_MAX_ANALYSIS)) CFG$FL_MAX else CFG$FL_MAX_ANALYSIS))] <- NA
  k <- okr & rowSums(!is.na(La)) >= 1
  data.frame(TN = rec$TN_Count[k], obs = rec$TW_kg[k] / rec$TN_Count[k], pred = rowMeans(aL * La[k, , drop = FALSE]^bL, na.rm = TRUE),
             meanFL = rowMeans(La[k, , drop = FALSE], na.rm = TRUE)) }
X$ratio <- X$obs / X$pred
fig("W_F02_weight_crosscheck", w = 5.5, h = 4.5, {
  ggplot(X, aes(pred, obs)) + geom_point(size = 0.6, alpha = 0.25, colour = C_BAR) +
    geom_abline(slope = 1, intercept = 0) + geom_abline(slope = 1, intercept = log10(c(0.5, 2)), linetype = 2, colour = "#e06666") +
    scale_x_log10() + scale_y_log10() +
    labs(x = "Predicted weight per fish (kg, laboratory LWR)", y = "Recorded weight per fish (kg)",
         title = sprintf("Recorded vs predicted weight per fish (median ratio %.2f) (R)", stats::median(X$ratio))) + theme_yft
})
fig("W_F03_condition_by_month", w = 6.5, h = 3.5, {
  d <- S1[S1$used, ]; d$Kn <- d$W / (a1 * d$FL^b1); d$m <- factor(month.abb[d$month], levels = MONTH_LAB)
  ggplot(d[!is.na(d$m), ], aes(m, Kn)) + geom_boxplot(fill = "#dbe9f6", outlier.size = 0.4) + geom_hline(yintercept = 1, linetype = 2) +
    labs(x = NULL, y = "Relative condition Kn", title = "Monthly relative condition, single-fish records (indicative: rounded weights) (R)") + theme_yft
})
fig("W_F04_length_and_weight_by_record_size", w = 6.5, h = 3.8, {
  X$cls <- cut(X$TN, c(0, 1, 3, 10, 30, 100, Inf), labels = c("1", "2-3", "4-10", "11-30", "31-100", ">100"))
  a <- aggregate(cbind(meanFL, ratio) ~ cls, X, median); a$n <- as.numeric(table(X$cls)[as.character(a$cls)])
  rho <- suppressWarnings(stats::cor(X$TN, X$meanFL, method = "spearman"))
  sc <- max(a$meanFL) / max(a$ratio)
  ggplot(a, aes(cls)) + geom_col(aes(y = meanFL), fill = "#dbe9f6", colour = C_BAR) +
    geom_point(aes(y = ratio * sc), colour = C_ACC, size = 2.5) + geom_line(aes(y = ratio * sc, group = 1), colour = C_ACC) +
    scale_y_continuous(name = "Median measured FL (cm, bars)", sec.axis = sec_axis(~ . / sc, name = "Median recorded / predicted weight (points)")) +
    labs(x = "Fish in the catch record (TN_Count)", title = sprintf("Fish size and weight recording by catch size (rho TN_Count vs length = %.2f) (R)", rho)) + theme_yft
})
fig("W_F05_reported_vs_length_based_catch", w = 7, h = 4, {
  # reported TW_kg (crew's visual estimate) vs length-based TN_Count x lab-predicted mean weight, by fishing season
  tc <- calc_catch_weight(rec, lng)$TW_calc_kg
  k <- !is.na(rec$TW_kg) & rec$TW_kg > 0 & !is.na(tc) & tc > 0
  a <- rbind(data.frame(season = rec$fishing_season[k], t = rec$TW_kg[k] / 1000, what = "reported by crew (visual estimate)"),
             data.frame(season = rec$fishing_season[k], t = tc[k] / 1000, what = "length-based (count x lab-predicted weight)"))
  a <- aggregate(t ~ season + what, a, sum)
  a$what <- factor(a$what, levels = c("reported by crew (visual estimate)", "length-based (count x lab-predicted weight)"))
  ggplot(a, aes(season, t, fill = what)) + geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    scale_fill_manual(values = c(C_BAR, "#f28e5b"), name = NULL) +
    labs(x = "Fishing season", y = "Yellowfin catch (t)",
         title = sprintf("Reported vs length-based catch weight (length-based / reported = %.2f overall) (R)", sum(tc[k]) / sum(rec$TW_kg[k]))) +
    theme_yft + theme(legend.position = "top")
})

# ---------------------------------------------------------------- 09 mortality (from the R catch curves of R09)
PT <- tryCatch(utils::read.csv(file.path(R_TAB, "R09_catch_curve_points_MAIN.csv")), error = function(e) NULL)
RUNS <- tryCatch(utils::read.csv(file.path(R_TAB, "R09_catch_curve_runs.csv")), error = function(e) NULL)
need09 <- function() if (is.null(PT) || is.null(RUNS)) stop("run R09_catch_curve_mortality.R first (it makes the R catch curves)")
fig("H_F01_catch_curve", w = 6.5, h = 4.2, src = "R catch curve (R09)", {
  need09(); f <- stats::lm(ln_N_dt ~ rel_age, PT[PT$used_in_regression, ]); r <- RUNS[RUNS$run == "MAIN", ]
  p <- PT[is.finite(PT$ln_N_dt), ]
  ggplot(p, aes(rel_age, ln_N_dt)) + geom_abline(intercept = coef(f)[1], slope = coef(f)[2], colour = C_BAR) +
    geom_point(aes(colour = ifelse(used_in_regression, "used for Z", "not used")), size = 2) +
    scale_colour_manual(values = c("used for Z" = C_BAR, "not used" = "#8a8984"), name = NULL) +
    labs(x = "Relative age (years)", y = "ln(N / dt)",
         title = sprintf("Length-converted catch curve: Z = %.2f /yr (95%% CI %.2f-%.2f); E = %.2f (R)", r$Z, r$Z_low, r$Z_high, r$E_main)) + theme_yft
})
fig("H_F02_probability_of_capture", w = 6, h = 3.6, src = "R catch curve (R09)", {
  need09(); f <- stats::lm(ln_N_dt ~ rel_age, PT[PT$used_in_regression, ])
  p <- PT; p$P <- p$N / (exp(coef(f)[1] + coef(f)[2] * p$rel_age) * p$dt)
  first <- min(which(p$used_in_regression)); p <- p[seq_len(first - 1), ]; p <- p[is.finite(p$P), ]
  l50 <- RUNS$L50_capture[RUNS$run == "MAIN"]
  g <- ggplot(p, aes(L_mid, pmin(P, 1.2))) + geom_point(colour = C_BAR, size = 2) + geom_hline(yintercept = c(0.5, 1), linetype = 3)
  if (is.finite(l50)) g <- g + geom_vline(xintercept = l50, colour = C_ACC) + annotate("text", x = l50, y = 1.1, label = sprintf(" Lc50 = %.1f cm", l50), hjust = 0, size = 3)
  g + labs(x = "Fork length (cm)", y = "Probability of capture", title = "Length at first capture (ascending limb of the catch curve) (R)") + theme_yft
})
fig("H_F03_Z_by_fishing_season", w = 6.5, h = 3.6, src = "R catch curves (R09)", {
  need09(); s <- RUNS[startsWith(RUNS$run, "season "), ]; s$season <- sub("^season ", "", s$run)
  ggplot(s, aes(season, Z)) + geom_pointrange(aes(ymin = Z_low, ymax = Z_high), colour = C_BAR) +
    geom_hline(aes(yintercept = RUNS$Z[RUNS$run == "MAIN"], linetype = "all seasons (MAIN)"), colour = C_ACC) +
    scale_linetype_manual(values = 2, name = NULL) + labs(y = "Z (per year, 95% CI)", title = "Total mortality Z by fishing season (R)") +
    lab_season() + theme_yft
})
fig("H_F04_Z_and_E_across_runs", w = 8.5, h = 0.24 * (if (is.null(RUNS)) 10 else nrow(RUNS)) + 1.6, src = "R catch curves (R09)", {
  need09(); d <- RUNS; d$main <- d$run == "MAIN"
  a <- ggplot(d, aes(Z, stats::reorder(run, Z), colour = main)) + geom_errorbar(aes(xmin = Z_low, xmax = Z_high), width = 0.2) + geom_point() +
    scale_colour_manual(values = c(`TRUE` = C_ACC, `FALSE` = C_BAR), guide = "none") + labs(x = "Z (per year)", y = NULL) + theme_yft
  b <- ggplot(d, aes(E_main, stats::reorder(run, Z), colour = main)) + geom_point() + geom_vline(xintercept = 0.5, linetype = 3) +
    scale_colour_manual(values = c(`TRUE` = C_ACC, `FALSE` = C_BAR), guide = "none") + labs(x = "E (main M)", y = NULL) + theme_yft +
    theme(axis.text.y = element_blank())
  a + b + patchwork::plot_annotation(title = "Total mortality Z and exploitation rate E across runs (orange = main run) (R)")
})

# ---------------------------------------------------------------- 10 indicators
ind <- function(x, w) c(Pmat = wshare(x >= L50, w), Popt = wshare(x >= 0.9 * Lopt & x <= 1.1 * Lopt, w), Pmega = wshare(x > 1.1 * Lopt, w))
boot_vessel <- function(d, fun, B = 500) {
  set.seed(2026); vs <- unique(d$Reg_no); sp <- split(seq_len(nrow(d)), d$Reg_no)
  t(replicate(B, { i <- unlist(sp[sample(vs, length(vs), replace = TRUE)], use.names = FALSE); fun(d[i, ]) }))
}
fig("F10_froese_indicators", w = 7.5, h = 4.2, {
  e <- make_edges(lng$FL_cm, BIN); h <- lf_pct(lng$FL_cm, lng$w_main, e); mid <- e[-length(e)] + BIN / 2
  v <- ind(lng$FL_cm, lng$w_main)
  ggplot(data.frame(mid, h), aes(mid, h)) + annotate("rect", xmin = 0.9 * Lopt, xmax = 1.1 * Lopt, ymin = -Inf, ymax = Inf, fill = "#e5f2df") +
    geom_col(aes(fill = ifelse(mid < L50, "juvenile", "mature")), width = 0.92 * BIN) + juv_fill +
    geom_vline(xintercept = c(L50, Lopt, 1.1 * Lopt), linetype = c(1, 2, 3)) +
    annotate("text", x = c(L50, Lopt, 1.1 * Lopt), y = max(h), label = c(" L50", " Lopt", " 1.1 Lopt"), hjust = 0, vjust = 1, size = 3) +
    labs(x = "Fork length (cm)", y = "Catch (%)",
         title = sprintf("Catch length composition and Froese indicators: Pmat %.1f%%, Popt %.1f%%, Pmega %.1f%% (R)", v[1], v[2], v[3])) + theme_yft
})
fig("F10b_Pmat_by_fishing_season", w = 6.5, h = 3.4, {
  S <- seasons_of(lng$fishing_season)
  d <- data.frame(season = S, Pmat = vapply(S, function(s) { m <- lng$fishing_season == s; wshare(lng$FL_cm[m] >= L50, lng$w_main[m]) }, 0))
  ggplot(d, aes(season, Pmat)) + geom_col(fill = C_MAT, width = 0.6) + ylim(0, 100) +
    labs(y = "Pmat (% of catch >= L50)", title = sprintf("Share of mature fish (>= %.0f cm FL) by fishing season (R)", L50)) + lab_season() + theme_yft
})
fig("F10c_froese_indicators_CI", w = 7, h = 3.2, {
  d <- lng[!is.na(lng$Reg_no), ]
  bt <- boot_vessel(d, function(x) ind(x$FL_cm, x$w_main))
  v <- ind(lng$FL_cm, lng$w_main)
  dd <- data.frame(ind = factor(names(v), levels = names(v)), v = v, lo = apply(bt, 2, stats::quantile, 0.025), hi = apply(bt, 2, stats::quantile, 0.975))
  ggplot(dd, aes(ind, v)) + geom_col(fill = c(C_MAT, "#5aae61", "#a07cc5"), width = 0.6) + geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2) +
    labs(x = NULL, y = "% of the catch", title = "Froese length indicators with bootstrap 95% CI (vessels resampled) (R)") + theme_yft
})
fig("F10d_juvenile_share_by_fishing_season", w = 7, h = 3.8, {
  S <- seasons_of(lng$fishing_season)
  d <- do.call(rbind, lapply(S, function(s) { x <- lng[lng$fishing_season == s & !is.na(lng$Reg_no), ]
    bt <- boot_vessel(x, function(y) wshare(y$FL_cm < L50, y$w_main))
    data.frame(season = s, v = wshare(x$FL_cm < L50, x$w_main), lo = stats::quantile(bt, 0.025), hi = stats::quantile(bt, 0.975)) }))
  ggplot(d, aes(season, v)) + geom_col(fill = C_JUV, width = 0.6) + geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2) + ylim(0, 100) +
    labs(y = "Juveniles (% of catch < L50, 95% CI)", title = "Juvenile share of the yellowfin catch by fishing season (R)") + lab_season() + theme_yft
})
fig("F10e_length_based_indicators_traffic_light", w = 7.5, h = 3.8, {
  x <- lng$FL_cm; w <- lng$w_main; e <- make_edges(x, BIN); h <- hist_counts(x, e, w); Lc <- e[which(h >= 0.5 * max(h))[1]]
  o <- order(x, decreasing = TRUE); cw <- cumsum(w[o]) / sum(w); Lmax5 <- wmean(x[o][cw <= 0.05], w[o][cw <= 0.05])
  Lmean <- wmean(x[x >= Lc], w[x >= Lc]); LFM <- 0.75 * Lc + 0.25 * LINF
  d <- data.frame(indicator = c("Lc / Lmat", "L25% / Lmat", "Lmax5% / Linf", "Pmega (%)", "Lmean / Lopt", "Lmean / L_F=M"),
                  value = c(Lc / L50, wquantile(x, w, 0.25) / L50, Lmax5 / LINF, wshare(x > 1.1 * Lopt, w), Lmean / Lopt, Lmean / LFM),
                  reference = c("> 1", "> 1", "> 0.8", "> 30", "~ 1 (> 0.9)", ">= 1"),
                  target = c(1, 1, 0.8, 30, 0.9, 1))
  d$status <- ifelse(d$value >= d$target, "reference met", "not met")
  d$indicator <- factor(d$indicator, levels = rev(d$indicator))
  ggplot(d, aes(1, indicator, fill = status)) + geom_tile(colour = "white", width = 0.95) +
    geom_text(aes(label = sprintf("%.2f   (reference %s)", value, reference)), size = 3.2) +
    scale_fill_manual(values = c("reference met" = "#a6d96a", "not met" = "#f4a582"), name = NULL) +
    labs(x = NULL, y = NULL, title = "Length-based indicators against reference points (ICES WKLIFE; Froese 2004) (R)") +
    theme_yft + theme(axis.text.x = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank())
})

save_figs()
