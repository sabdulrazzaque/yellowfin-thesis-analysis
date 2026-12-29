# =====================================================================================================
# R09_catch_curve_mortality.R  -  checks Python script 09 (length-converted catch curve, Z, M, F, E)
#
#   Two independent R calculations of Z:
#     (a) the length-converted catch curve written out in R (Pauly 1983, 1984), same rules as script 09:
#         t = -(1/K) ln(1 - Lmid/Linf),  dt = (1/K) ln((Linf - L1) / (Linf - L2)),  ln(N/dt) = a + b t,  Z = -b,
#         points from the class after the highest ln(N/dt) to the last class with fish and L2 < 0.95 Linf;
#     (b) TropFishR::catchCurve() over the same classes (the R fisheries package).
#   M (IOTC 2024 M-at-age, Then 2015, Charnov 2013, Hampton 2000), F = Z - M, E = F / Z.
#   Compared with H02 (MAIN, by fishing season, class width, unweighted, capped).
# =====================================================================================================
source("R00_setup.R")
start_script("R09", "Catch curve, mortality and exploitation (Python script 09)")
obs <- load_observer(); lng <- obs$lng
H02 <- read_py("H02_mortality_exploitation_all_runs")
LINF <- CFG$GROWTH_MAIN$Linf; K <- CFG$GROWTH_MAIN$K          # fork length (FL), as published
cat(sprintf("  growth: Linf %.1f cm FL, K %.3f  [%s]\n", LINF, K, CFG$GROWTH_MAIN$source))

# lengths, Linf and the Hampton classes are all fork length (FL): no conversion anywhere (5 Dec 2026)
m_then <- function(Linf, K) 4.118 * K^0.73 * Linf^-0.33
m_iotc_at_length <- function(L) {                             # Farley et al. 2023 growth, IOTC 2024 M-at-age
  Li <- 169.8; Ki <- 0.35; t0 <- -0.30
  L <- pmin(L, 0.999 * Li)
  age <- t0 - log(1 - L / Li) / Ki
  stats::approx(CFG$M_AT_AGE_IOTC2024$age, CFG$M_AT_AGE_IOTC2024$M, xout = age, rule = 2)$y
}

catch_curve <- function(L, Linf, K, bw = BIN, w = NULL, shift = 0) {
  if (is.null(w)) w <- rep(1, length(L))
  e <- make_edges(L, bw); N <- hist_counts(L, e, w)
  L1 <- e[-length(e)]; L2 <- e[-1]; mid <- (L1 + L2) / 2
  valid <- L2 < Linf
  t <- suppressWarnings(ifelse(valid, -log(1 - mid / Linf) / K, NA))
  dt <- suppressWarnings(ifelse(valid, log((Linf - L1) / (Linf - L2)) / K, NA))
  y <- ifelse(N > 0 & valid, log(N / dt), NA)
  if (all(is.na(y))) return(NULL)
  i0 <- which.max(y) + 1 + shift
  last <- which(N > 0 & L2 < 0.95 * Linf)
  i1 <- if (length(last)) max(last) else 0
  sel <- rep(FALSE, length(N)); if (i1 >= i0) sel[i0:i1] <- TRUE
  sel <- sel & is.finite(y)
  if (sum(sel) < 3) return(NULL)
  fit <- stats::lm(y[sel] ~ t[sel]); cf <- summary(fit)$coefficients
  tcrit <- stats::qt(0.975, sum(sel) - 2)
  out <- list(Z = -cf[2, 1], Z_SE = cf[2, 2], Z_95CI_low = -cf[2, 1] - tcrit * cf[2, 2],
              Z_95CI_high = -cf[2, 1] + tcrit * cf[2, 2], r2 = summary(fit)$r.squared, points = sum(sel),
              L_from = min(L1[sel]), L_to = max(L2[sel]), n_fish_used = sum(N[sel]),
              i0 = min(which(sel)), i1 = max(which(sel)), mid = mid, N = N, L50_capture = NA_real_,
              fit = fit, points_table = data.frame(L_lower = L1, L_upper = L2, L_mid = mid, N = N, rel_age = t, dt = dt,
                                                   ln_N_dt = y, used_in_regression = sel))
  # probability of capture on the ascending limb, logistic fit (as curve_fit in Python)
  expN <- exp(cf[1, 1] + cf[2, 1] * t) * dt
  asc <- seq_along(N) < min(which(sel))
  P <- ifelse(asc & is.finite(expN) & expN > 0, N / expN, NA)
  pa <- is.finite(P) & P > 0 & P < 1
  if (sum(pa) >= 3) {
    lf <- tryCatch(stats::nls(P ~ 1 / (1 + exp(s1 - s2 * l)), data = data.frame(P = P[pa], l = mid[pa]),
                              start = list(s1 = 5, s2 = 5 / stats::median(mid[pa])),
                              control = stats::nls.control(maxiter = 1000, warnOnly = TRUE)), error = function(e) NULL)
    if (!is.null(lf)) out$L50_capture <- coef(lf)[["s1"]] / coef(lf)[["s2"]]
  }
  out
}

mortality <- function(cc, Linf, K, L, w = NULL) {
  if (is.null(w)) w <- rep(1, length(L))
  inl <- L >= cc$L_from & L < cc$L_to
  Mt <- m_then(Linf, K)
  Mi <- if (any(inl)) wmean(m_iotc_at_length(L[inl]), w[inl]) else NA
  mc <- inl & L < Linf
  Mc <- if (any(mc)) wmean(K * (L[mc] / Linf)^-1.5, w[mc]) else NA
  f <- L[inl]; wf <- w[inl]; hm <- CFG$HAMPTON_M_YFT
  num <- 0; den <- 0
  for (j in seq_len(nrow(hm))) if (!is.na(hm$M[j])) {
    n_ <- sum(wf[f >= hm$lo[j] & f < hm$hi[j] + 1]); num <- num + hm$M[j] * n_; den <- den + n_
  }
  Mh <- if (den > 0) num / den else NA
  Mm <- if (identical(CFG$M_MAIN, "IOTC2024")) Mi else Mt
  list(M_main = Mm, F_main = cc$Z - Mm, E_main = (cc$Z - Mm) / cc$Z, M_IOTC2024 = Mi, M_Then2015 = Mt,
       E_Then = (cc$Z - Mt) / cc$Z, M_Charnov2013 = Mc, M_Hampton2000 = Mh, M_breakeven_Z_half = cc$Z / 2)
}

h02_row <- function(analysis, group = NULL) {
  if (is.null(H02)) return(NULL)
  i <- which(H02$analysis == analysis & (if (is.null(group)) TRUE else H02$group == group))
  if (length(i)) H02[i[1], ] else NULL
}
results <- list()
run <- function(label, py_row, L, w = NULL, bw = BIN, shift = 0, Linf = LINF, Kk = K, tropfishr = FALSE, full = FALSE) {
  cc <- catch_curve(L, Linf, Kk, bw, w, shift)
  if (is.null(cc)) { chk(label, "catch curve", NA, NA, note = "too few points on the descending limb"); return(invisible()) }
  mo <- mortality(cc, Linf, Kk, L, w)
  g <- function(col) if (is.null(py_row) || !(col %in% names(py_row))) NA else py_row[[col]]
  chk(label, "Z", g("Z"), cc$Z, digits = 4)
  chk(label, "E (main M)", g("E_main"), mo$E_main, digits = 4)
  if (full) {
    for (nm in c("Z_SE", "Z_95CI_low", "Z_95CI_high", "r2", "points", "L_from", "L_to", "n_fish_used"))
      chk(label, nm, g(nm), cc[[nm]], digits = 4, rel = 1e-6)
    for (nm in c("M_main", "F_main", "M_IOTC2024", "M_Then2015", "E_Then", "M_Charnov2013", "M_Hampton2000", "M_breakeven_Z_half"))
      chk(label, nm, g(nm), mo[[nm]], digits = 4)
    chk(label, "L50 of capture (ascending limb)", g("L50_capture"), cc$L50_capture, digits = 4, rel = 1e-3,
        note = "logistic fit by nls (R) vs curve_fit (Python): small differences possible")
  }
  if (tropfishr) {                 # independent: TropFishR's own length-converted catch curve, same classes
    tf <- tryCatch({
      prm <- list(midLengths = cc$mid, catch = cc$N, Linf = Linf, K = Kk, t0 = 0)
      suppressWarnings(TropFishR::catchCurve(prm, reg_int = c(cc$i0, cc$i1), plot = FALSE, auto = FALSE))
    }, error = function(e) {
      chk(label, "Z by TropFishR::catchCurve", g("Z"), NA, note = paste("TropFishR::catchCurve failed:", conditionMessage(e)))
      NULL
    })
    if (!is.null(tf)) {
      chk(label, "Z by TropFishR::catchCurve", g("Z"), tf$Z, digits = 4, rel = 1e-5)
      if (!is.null(tf$confidenceInt))
        chk(label, "Z 95% CI low by TropFishR", g("Z_95CI_low"), min(tf$confidenceInt), digits = 4, rel = 1e-5)
    }
  }
  if (full) {                      # the MAIN run: model, points table and figure
    save_model(cc$fit, "R09_catch_curve_MAIN",
               extra = sprintf("Z = %.3f (95%% CI %.3f-%.3f), %d classes %.0f-%.0f cm FL; M (main) = %.3f, F = %.3f, E = %.3f; Linf %.1f cm FL, K %.3f",
                               cc$Z, cc$Z_95CI_low, cc$Z_95CI_high, cc$points, cc$L_from, cc$L_to, mo$M_main, mo$F_main,
                               mo$E_main, Linf, Kk))
    pt <- cc$points_table
    save_r_table(pt, "R09_catch_curve_points_MAIN")
    pt <- pt[is.finite(pt$ln_N_dt), ]
    pt$use <- ifelse(pt$used_in_regression, "used for Z (descending limb)", "not used")
    p <- ggplot(pt, aes(rel_age, ln_N_dt)) +
      geom_abline(intercept = coef(cc$fit)[[1]], slope = coef(cc$fit)[[2]], colour = "#5b9bd5") +
      geom_point(aes(colour = use), size = 2) +
      scale_colour_manual(values = c("used for Z (descending limb)" = "#5b9bd5", "not used" = "#8a8984")) +
      annotate("text", x = max(pt$rel_age), y = max(pt$ln_N_dt), hjust = 1, vjust = 1, size = 3,
               label = sprintf("Z = %.2f per year (95%% CI %.2f-%.2f)\nE = %.2f with M = %.2f", cc$Z, cc$Z_95CI_low,
                               cc$Z_95CI_high, mo$E_main, mo$M_main)) +
      labs(x = "Relative age (years)", y = "ln(N / dt)", colour = NULL,
           title = "Length-converted catch curve, catch-weighted (R)") + theme_yft
    save_fig(p, "R09_F01_catch_curve_MAIN")
  }
  results[[length(results) + 1]] <<- data.frame(run = label, Z = cc$Z, Z_low = cc$Z_95CI_low, Z_high = cc$Z_95CI_high,
                                                points = cc$points, L_from = cc$L_from, L_to = cc$L_to,
                                                M_main = mo$M_main, F_main = mo$F_main, E_main = mo$E_main,
                                                E_Then = mo$E_Then, L50_capture = cc$L50_capture)
}

L <- lng$FL_cm; Wmain <- if (identical(CFG$WEIGHTING_MAIN, "catch")) lng$w_catch else NULL
step("MAIN catch curve (all fish, main weighting)", run("MAIN", h02_row("MAIN"), L, Wmain, tropfishr = TRUE, full = TRUE))
step("sensitivity: unweighted", run("unweighted", h02_row("sensitivity: unweighted"), L, NULL, tropfishr = TRUE))
step("sensitivity: capped raising factors", run("capped raising factors", h02_row("sensitivity: capped raising factors"), L, lng$w_catch_capped))
for (bw in c(2, 3))                 # recorded 2 and 3 cm classes, converted to FL (main = recorded 5 cm = BIN)
  step(paste("sensitivity: class width", bw), run(sprintf("class width %d cm recorded (%.2f cm FL)", bw, class_width(bw)),
                                                  h02_row("sensitivity: class width", sprintf("%d cm recorded (%.2f cm FL)", bw, class_width(bw))),
                                                  L, Wmain, bw = class_width(bw)))
for (sh in c(-1, 1))
  step(paste("sensitivity: start", sh), run(sprintf("regression start %+d class", sh),
                                            h02_row("sensitivity: regression start", sprintf("%+d class", sh)), L, Wmain, shift = sh))
for (s in sort(unique(lng$fishing_season))) {
  m <- lng$fishing_season == s
  step(paste("fishing season", s), run(paste("season", s), h02_row("by fishing season", s), L[m], if (is.null(Wmain)) NULL else Wmain[m]))
}
if (length(results)) save_r_table(do.call(rbind, results), "R09_catch_curve_runs")

save_checks()
