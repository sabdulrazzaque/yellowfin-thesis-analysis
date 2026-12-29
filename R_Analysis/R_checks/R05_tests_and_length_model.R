# =====================================================================================================
# R05_tests_and_length_model.R  -  checks Python script 05 (tests in time and space, length model)
#
#   T07  Shapiro-Wilk, Kruskal-Wallis (+ epsilon^2), Mann-Whitney U, Kolmogorov-Smirnov, Spearman trend
#        -> R's own shapiro.test, kruskal.test, wilcox.test, ks.test, cor.test
#   T08  Dunn post-hoc tests with Bonferroni adjustment -> FSA::dunnTest
#   T09  pairwise KS tests between monsoon seasons
#   T09c within-vessel size trend (vessel fixed effects, SE clustered by vessel)  -> lm() + CR1
#   T09e length model factor tests, T09f adjusted means, T09g season trend          -> lm() + CR1
# =====================================================================================================
source("R00_setup.R")
start_script("R05", "Statistical tests and length model (Python script 05)")
obs <- load_observer(); rec <- obs$rec; lng <- obs$lng
T07 <- read_py("T07_statistical_tests")
t07row <- function(comparison, test_prefix) {
  if (is.null(T07)) return(NULL)
  i <- which(T07$comparison == comparison & startsWith(T07$test, test_prefix))
  if (length(i)) T07[i[1], ] else NULL
}
chk_t07 <- function(section, comparison, test_prefix, stat, p, effect = NA, n = NA, p_kind = "exact") {
  r <- t07row(comparison, test_prefix)
  g <- function(col) if (is.null(r) || !(col %in% names(r))) NA else r[[col]]
  if (!is.na(n)) chk(section, paste(comparison, "- n"), g("n"), n)
  chk(section, paste(comparison, "-", test_prefix, "statistic"), g("statistic"), stat, digits = 5, rel = 1e-5)
  chk(section, paste(comparison, "- p"), g("p"), p, digits = 5, kind = p_kind)
  if (!is.na(effect)) chk(section, paste(comparison, "- effect size"), g("effect_size"), effect, digits = 5, rel = 1e-5)
}

# Kruskal-Wallis as in script 05: only groups with >= 3 values; epsilon^2 = (H - k + 1) / (n - k)
kw_test <- function(val, grp) {
  ok <- !is.na(val) & !is.na(grp)
  val <- val[ok]; grp <- as.character(grp[ok])
  keep <- grp %in% names(which(table(grp) >= 3))
  val <- val[keep]; grp <- grp[keep]
  k <- length(unique(grp)); n <- length(val)
  if (k < 2) return(NULL)
  h <- stats::kruskal.test(val, factor(grp))
  list(H = unname(h$statistic), p = h$p.value, eps2 = (unname(h$statistic) - k + 1) / (n - k), n = n)
}

step("Shapiro-Wilk by fishing season", {
  for (s in sort(unique(lng$fishing_season))) {
    v <- lng$FL_cm[lng$fishing_season == s]
    if (length(v) >= 3 && length(v) <= 5000) {     # Python draws a random 5,000 above that: not comparable
      sw <- stats::shapiro.test(v)
      chk_t07("T07 normality", paste("Season", s), "Shapiro-Wilk", sw$statistic, sw$p.value, n = length(v))
    }
  }
})

step("Kruskal-Wallis (fish)", {
  for (g in list(c("fishing_season", "FL among fishing seasons (fish)"), c("monsoon_season", "FL among monsoon seasons (fish)"),
                 c("month", "FL among months (fish)"), c("year", "FL among calendar years (fish)"))) {
    r <- kw_test(lng$FL_cm, lng[[g[1]]])
    if (!is.null(r)) chk_t07("T07 Kruskal-Wallis", g[2], "Kruskal-Wallis", r$H, r$p, r$eps2, r$n)
  }
  if (any(!is.na(lng$maritime_zone))) {
    zl <- lng[lng$maritime_zone %in% head(CFG$ZONE_ORDER, -1), ]
    r <- kw_test(zl$FL_cm, zl$maritime_zone)
    if (!is.null(r)) chk_t07("T07 Kruskal-Wallis", "FL among maritime zones (fish)", "Kruskal-Wallis", r$H, r$p, r$eps2, r$n)
  }
})

step("Sindh vs Balochistan (fish)", {
  s_ <- lng$FL_cm[lng$province %in% "Sindh"]; b_ <- lng$FL_cm[lng$province %in% "Balochistan"]
  if (length(s_) >= 3 && length(b_) >= 3) {
    mw <- stats::wilcox.test(s_, b_, exact = FALSE, correct = TRUE)     # = scipy mannwhitneyu (asymptotic, continuity)
    z <- stats::qnorm(mw$p.value / 2, lower.tail = FALSE)
    chk_t07("T07 Sindh vs Balochistan", "Sindh vs Balochistan (fish)", "Mann-Whitney U", mw$statistic, mw$p.value,
            z / sqrt(length(s_) + length(b_)), length(s_) + length(b_))
    ks <- suppressWarnings(stats::ks.test(s_, b_))
    chk_t07("T07 Sindh vs Balochistan", "Sindh vs Balochistan (fish)", "Kolmogorov-Smirnov", ks$statistic, ks$p.value,
            p_kind = "info")    # D must match; p can differ slightly (exact vs asymptotic with tied lengths)
  }
})

seas_order <- sort(unique(lng$fishing_season))
sidx <- match(lng$fishing_season, seas_order) - 1

step("Spearman trends over fishing seasons", {
  ct <- suppressWarnings(stats::cor.test(sidx, lng$FL_cm, method = "spearman", exact = FALSE))
  chk_t07("T07 trend", "Trend in FL over fishing seasons (fish)", "Spearman rank", ct$estimate, ct$p.value)
  juv <- as.numeric(lng$FL_cm < L50)
  ct <- suppressWarnings(stats::cor.test(sidx, juv, method = "spearman", exact = FALSE))
  chk_t07("T07 trend", sprintf("Trend in share of fish < L50 (%.0f cm) over fishing seasons", L50), "Spearman",
          ct$estimate, ct$p.value)
  set_FL <- round(tapply(lng$FL_cm, lng$set_id, mean), 6)   # rounded as Python: equal set means tie the same way
  set_s  <- tapply(lng$fishing_season, lng$set_id, function(v) v[1])
  ct <- suppressWarnings(stats::cor.test(match(set_s, seas_order) - 1, as.numeric(set_FL), method = "spearman", exact = FALSE))
  chk_t07("T07 trend", "Trend in set-mean FL over fishing seasons (sets)", "Spearman rank", ct$estimate, ct$p.value,
          n = length(set_FL))
  med <- tapply(lng$FL_cm, lng$fishing_season, median)[seas_order]
  lr <- summary(stats::lm(as.numeric(med) ~ seq_along(med)))
  chk_t07("T07 trend", "Linear trend of seasonal median FL (cm per season)", "OLS on season medians",
          lr$coefficients[2, 1], lr$coefficients[2, 4], lr$r.squared)
})

step("set-level robustness (set means)", {
  sets <- data.frame(FL_cm = round(as.numeric(tapply(lng$FL_cm, lng$set_id, mean)), 6),   # as Python
                     fishing_season = as.character(tapply(lng$fishing_season, lng$set_id, function(v) v[!is.na(v)][1])),
                     monsoon_season = as.character(tapply(lng$monsoon_season, lng$set_id, function(v) v[!is.na(v)][1])),
                     province = as.character(tapply(lng$province, lng$set_id, function(v) v[!is.na(v)][1])))
  r <- kw_test(sets$FL_cm, sets$fishing_season)
  chk_t07("T07 set means", "Set-mean FL among fishing seasons (sets)", "Kruskal-Wallis", r$H, r$p, r$eps2, r$n)
  r <- kw_test(sets$FL_cm, sets$monsoon_season)
  chk_t07("T07 set means", "Set-mean FL among monsoon seasons (sets)", "Kruskal-Wallis", r$H, r$p, r$eps2, r$n)
  ss <- sets$FL_cm[sets$province %in% "Sindh"]; sb <- sets$FL_cm[sets$province %in% "Balochistan"]
  if (length(ss) >= 3 && length(sb) >= 3) {
    mw <- stats::wilcox.test(ss, sb, exact = FALSE, correct = TRUE)
    chk_t07("T07 set means", "Sindh vs Balochistan (set means)", "Mann-Whitney U", mw$statistic, mw$p.value,
            n = length(ss) + length(sb))
  }
})

# ---------------------------------------------------------------- Dunn post-hoc (FSA package)
dunn_check <- function(grp, file, d = lng) {
  py <- read_py(file)
  dd <- d[!is.na(d$FL_cm) & !is.na(d[[grp]]), ]
  dd$g <- factor(as.character(dd[[grp]]))
  dt <- FSA::dunnTest(FL_cm ~ g, data = dd, method = "bonferroni")$res
  parts <- strsplit(as.character(dt$Comparison), " - ", fixed = TRUE)
  key_r <- vapply(parts, function(p) paste(sort(p), collapse = " | "), "")
  if (is.null(py)) { chk(paste("T08 Dunn", grp), "Python table", NA, 1); return(invisible()) }
  key_p <- apply(py[, c("group_1", "group_2")], 1, function(p) paste(sort(trimws(as.character(p))), collapse = " | "))
  i <- match(key_p, key_r)
  chk(paste("T08 Dunn", grp), "pairs found in both", nrow(py), sum(!is.na(i)))
  chk(paste("T08 Dunn", grp), "largest |z| difference", 0, max(abs(abs(py$z) - abs(dt$Z[i])), na.rm = TRUE), tol = 6e-5)
  chk(paste("T08 Dunn", grp), "largest Bonferroni p difference", 0, max(abs(py$p_bonferroni - dt$P.adj[i]), na.rm = TRUE),
      tol = 6e-5)
  chk(paste("T08 Dunn", grp), "pairs significant at 0.05", sum(as_flag(py$significant)), sum(dt$P.adj[i] < ALPHA, na.rm = TRUE))
}
step("T08 Dunn fishing seasons", dunn_check("fishing_season", "T08_dunn_fishing_seasons"))
step("T08 Dunn monsoon seasons", dunn_check("monsoon_season", "T08_dunn_monsoon_seasons"))
step("T08 Dunn months", dunn_check("month", "T08_dunn_months"))
if (any(!is.na(lng$maritime_zone)))
  step("T08 Dunn maritime zones", dunn_check("maritime_zone", "T08_dunn_maritime_zones",
                                             lng[lng$maritime_zone %in% head(CFG$ZONE_ORDER, -1), ]))

step("T09 pairwise KS between monsoon seasons", {
  py <- read_py("T09_ks_monsoon_seasons_pairwise")
  seas <- CFG$SEASON_ORDER[CFG$SEASON_ORDER %in% lng$monsoon_season]
  pr <- utils::combn(seas, 2)
  for (j in seq_len(ncol(pr))) {
    a <- pr[1, j]; b <- pr[2, j]
    D <- suppressWarnings(stats::ks.test(lng$FL_cm[lng$monsoon_season == a], lng$FL_cm[lng$monsoon_season == b])$statistic)
    i <- if (is.null(py)) NA else which(py$group_1 == a & py$group_2 == b)
    chk("T09 KS monsoon", paste(a, "vs", b, "- D"), if (length(i) && !is.na(i[1])) py$D[i[1]] else NA, D, digits = 4)
  }
})

# ---------------------------------------------------------------- T09c within-vessel trend
step("T09c within-vessel trend (vessel fixed effects, SE clustered by vessel)", {
  py <- read_py("T09c_trend_vessel_adjusted")
  fe_trend <- function(y, t, g, w = NULL) {
    ok <- is.finite(y) & is.finite(t) & !is.na(g)
    if (!is.null(w)) ok <- ok & is.finite(w) & w > 0
    dd <- data.frame(y = y[ok], t = t[ok], g = factor(as.character(g[ok])))
    fit <- if (is.null(w)) stats::lm(y ~ 0 + t + g, data = dd) else stats::lm(y ~ 0 + t + g, data = dd, weights = w[ok])
    V <- vcov_cr1(fit, dd$g); G <- attr(V, "G")
    b <- coef(fit)[["t"]]; se <- sqrt(V["t", "t"])
    c(slope = b, SE = se, p = 2 * stats::pt(abs(b / se), G - 1, lower.tail = FALSE), vessels = G, fish = nrow(dd))
  }
  juv <- 100 * as.numeric(lng$FL_cm < L50)
  vs_n <- table(lng$Reg_no, lng$fishing_season)
  core <- rownames(vs_n)[rowSums(vs_n >= 30) >= 4]
  is_core <- lng$Reg_no %in% core
  out <- list()
  for (wtd in c(TRUE, FALSE)) {
    wl <- if (wtd) "catch-weighted" else "unweighted"
    for (sb in list(list("all vessels", rep(TRUE, nrow(lng))), list(sprintf("core vessels (n = %d)", length(core)), is_core))) {
      if (sum(sb[[2]]) == 0 || (sb[[1]] != "all vessels" && length(core) < 2)) next
      for (oc in list(list("FL (cm per season)", lng$FL_cm), list("share < L50 (percentage points per season)", juv))) {
        m <- sb[[2]]
        r <- fe_trend(oc[[2]][m], sidx[m], lng$Reg_no[m], if (wtd) lng$w_catch[m] else NULL)
        lab <- sprintf("within-vessel trend, %s, %s", sb[[1]], wl)
        i <- if (is.null(py)) integer(0) else which(py$analysis == lab & py$outcome == oc[[1]])
        g <- function(col) if (length(i)) py[[col]][i[1]] else NA
        chk("T09c within-vessel trend", paste(lab, "|", oc[[1]], "| slope"), g("slope_per_season"), r[["slope"]], digits = 4, rel = 1e-5)
        chk("T09c within-vessel trend", paste(lab, "|", oc[[1]], "| SE"), g("SE_clustered_by_vessel"), r[["SE"]], digits = 4, rel = 1e-5)
        chk("T09c within-vessel trend", paste(lab, "|", oc[[1]], "| p"), g("p"), r[["p"]], digits = 4, rel = 1e-5)
        out[[length(out) + 1]] <- data.frame(analysis = lab, outcome = oc[[1]], t(round(r, 5)))
      }
    }
  }
  save_r_table(do.call(rbind, out), "R05_T09c_within_vessel_trend")
})

# ---------------------------------------------------------------- T09e-T09g length model
step("T09e-T09g length model (mean FL of each record ~ season + month + area + vessel)", {
  MONTH_NAME <- c(`8` = "Aug", `9` = "Sep", `10` = "Oct", `11` = "Nov", `12` = "Dec", `1` = "Jan", `2` = "Feb",
                  `3` = "Mar", `4` = "Apr", `5` = "May")
  first_ <- function(v) v[1]
  ids <- unique(lng$row_id)
  rm_ <- data.frame(
    row_id = ids,
    mean_FL = as.numeric(tapply(lng$FL_cm, lng$row_id, mean)[as.character(ids)]),
    n_measured = as.numeric(tapply(lng$FL_cm, lng$row_id, length)[as.character(ids)]),
    TN_Count = as.numeric(tapply(lng$TN_Count, lng$row_id, first_)[as.character(ids)]),
    fishing_season = as.character(tapply(lng$fishing_season, lng$row_id, first_)[as.character(ids)]),
    month = as.numeric(tapply(lng$month, lng$row_id, first_)[as.character(ids)]),
    Reg_no = as.character(tapply(lng$Reg_no, lng$row_id, first_)[as.character(ids)]),
    maritime_zone = as.character(tapply(lng$maritime_zone, lng$row_id, first_)[as.character(ids)]),
    province = as.character(tapply(lng$province, lng$row_id, first_)[as.character(ids)]))
  use_zone <- sum(!is.na(rm_$maritime_zone)) > 0.5 * nrow(rm_) && length(unique(na.omit(rm_$maritime_zone))) > 1
  rm_$area <- if (use_zone) rm_$maritime_zone else rm_$province
  rm_$area[is.na(rm_$area)] <- "unknown"
  area_lab <- if (use_zone) "maritime zone" else "province"
  rm_$month_cat <- unname(MONTH_NAME[as.character(rm_$month)])
  rm_$TN_Count <- ifelse(!is.na(rm_$TN_Count) & rm_$TN_Count >= rm_$n_measured, rm_$TN_Count, rm_$n_measured)
  rm_ <- rm_[is.finite(rm_$mean_FL) & !is.na(rm_$Reg_no) & !is.na(rm_$fishing_season) & !is.na(rm_$month_cat), ]
  rm_$season_index <- match(rm_$fishing_season, sort(unique(rm_$fishing_season))) - 1
  for (f in c("fishing_season", "month_cat", "area", "Reg_no")) rm_[[f]] <- factor(rm_[[f]])
  cat(sprintf("  length model: %d catch records, %d vessels, area = %s\n", nrow(rm_), nlevels(rm_$Reg_no), area_lab))

  py_e <- read_py("T09e_length_model_factor_tests"); py_f <- read_py("T09f_length_model_adjusted_means")
  py_g <- read_py("T09g_length_model_trend")
  LAB <- c(fishing_season = "fishing season", month_cat = "month", area = area_lab, Reg_no = "vessel")
  FACT <- names(LAB)
  main_is_catch <- identical(CFG$WEIGHTING_MAIN, "catch")
  out_e <- list(); out_f <- list(); out_g <- list()
  for (wl in c("catch-weighted", "unweighted")) {
    rm_$w_ <- if (wl == "catch-weighted") rm_$TN_Count else rm_$n_measured
    tag <- if ((wl == "catch-weighted") == main_is_catch) paste(wl, "(MAIN)") else wl
    fit <- stats::lm(mean_FL ~ fishing_season + month_cat + area + Reg_no, data = rm_, weights = w_)
    if (any(is.na(coef(fit)))) message("  NOTE: ", sum(is.na(coef(fit))), " model columns are aliased (not estimable) - compare with care")
    V <- vcov_cr1(fit, rm_$Reg_no); G <- attr(V, "G")
    b <- coef(fit)[!is.na(coef(fit))]
    se_cr1 <- sqrt(diag(V))
    save_model(fit, paste0("R05_length_model_", sub("-", "_", wl)),
               extra = c(sprintf("Coefficients with standard errors clustered by vessel (CR1, %d vessels, t on %d df):", G, G - 1),
                         utils::capture.output(print(data.frame(term = names(b), estimate = round(b, 4), SE_CR1 = round(se_cr1, 4),
                                                                t = round(b / se_cr1, 3),
                                                                p = signif(2 * stats::pt(abs(b / se_cr1), G - 1, lower.tail = FALSE), 3)),
                                                     row.names = FALSE))))
    asg <- attr(model.matrix(fit), "assign")[!is.na(coef(fit))]
    tl <- attr(terms(fit), "term.labels")
    sse_full <- sum(weights(fit) * residuals(fit)^2)
    for (f in FACT) {
      idx <- which(asg == match(f, tl))
      red <- stats::update(fit, as.formula(paste(". ~ . -", f)))
      sse_red <- sum(weights(red) * residuals(red)^2)
      if (f == "Reg_no") {           # vessel is the cluster: classical drop-one F test, as in Python
        d1 <- nlevels(rm_$Reg_no) - 1; d2 <- nrow(rm_) - length(coef(fit))
        Fv <- ((sse_red - sse_full) / d1) / (sse_full / d2); pv <- stats::pf(Fv, d1, d2, lower.tail = FALSE)
      } else {                        # Wald F test clustered by vessel
        Fv <- as.numeric(t(b[idx]) %*% MASS::ginv(V[idx, idx, drop = FALSE]) %*% b[idx]) / length(idx)
        pv <- stats::pf(Fv, length(idx), G - 1, lower.tail = FALSE)
      }
      pr2 <- (sse_red - sse_full) / sse_red
      i <- if (is.null(py_e)) integer(0) else which(py_e$weighting == tag & py_e$term == LAB[[f]])
      g <- function(col) if (length(i)) py_e[[col]][i[1]] else NA
      chk("T09e factor tests", paste(tag, "|", LAB[[f]], "| F"), g("F"), Fv, digits = 4, rel = 1e-5)
      chk("T09e factor tests", paste(tag, "|", LAB[[f]], "| p"), g("p"), pv, digits = 4, rel = 1e-5)
      chk("T09e factor tests", paste(tag, "|", LAB[[f]], "| partial R2"), g("partial_R2"), pr2, digits = 4, rel = 1e-5)
      out_e[[length(out_e) + 1]] <- data.frame(weighting = tag, term = LAB[[f]], F = Fv, p = pv, partial_R2 = pr2)
    }
    # adjusted means: every record predicted with the factor set to one level, averaged with the model weights
    tt <- delete.response(terms(fit))
    for (f in c("fishing_season", "month_cat", "area")) {
      for (lev in levels(rm_[[f]])) {
        nd <- rm_; nd[[f]] <- factor(lev, levels = levels(rm_[[f]]))
        Xn <- model.matrix(tt, nd, xlev = fit$xlevels)[, !is.na(coef(fit)), drop = FALSE]
        a <- colSums(Xn * (rm_$w_ / sum(rm_$w_)))
        est <- sum(a * b); se <- sqrt(max(as.numeric(t(a) %*% V %*% a), 0))
        i <- if (is.null(py_f)) integer(0) else which(py_f$weighting == tag & py_f$term == LAB[[f]] & as.character(py_f$level) == lev)
        chk("T09f adjusted means", paste(tag, "|", LAB[[f]], "|", lev), if (length(i)) py_f$adjusted_mean[i[1]] else NA,
            est, digits = 2, rel = 1e-5)
        tq <- stats::qt(0.975, max(G - 1, 1))
        out_f[[length(out_f) + 1]] <- data.frame(weighting = tag, term = LAB[[f]], level = lev, adjusted_mean = est, SE = se,
                                                 CI95_low = est - tq * se, CI95_high = est + tq * se,
                                                 raw_mean = wmean(rm_$mean_FL[rm_[[f]] == lev], rm_$w_[rm_[[f]] == lev]))
      }
    }
    # season trend (season as a number), with and without vessel
    for (wv in c(TRUE, FALSE)) {
      fm <- if (wv) mean_FL ~ season_index + month_cat + area + Reg_no else mean_FL ~ season_index + month_cat + area
      ft <- stats::lm(fm, data = rm_, weights = w_)
      Vt <- vcov_cr1(ft, rm_$Reg_no); Gt <- attr(Vt, "G")
      bt <- coef(ft)[["season_index"]]; se <- sqrt(Vt["season_index", "season_index"])
      p <- 2 * stats::pt(abs(bt / se), Gt - 1, lower.tail = FALSE)
      mlab <- paste0("mean FL ~ season (numeric) + month + ", area_lab, " ", if (wv) "+ vessel" else "(no vessel)")
      i <- if (is.null(py_g)) integer(0) else which(py_g$weighting == tag & py_g$model == mlab)
      g <- function(col) if (length(i)) py_g[[col]][i[1]] else NA
      chk("T09g season trend", paste(tag, "|", if (wv) "with vessel" else "without vessel", "| slope"), g("slope_cm_per_season"),
          bt, digits = 4, rel = 1e-5)
      chk("T09g season trend", paste(tag, "|", if (wv) "with vessel" else "without vessel", "| SE"), g("SE_clustered"),
          se, digits = 4, rel = 1e-5)
      chk("T09g season trend", paste(tag, "|", if (wv) "with vessel" else "without vessel", "| p"), g("p"), p, digits = 4, rel = 1e-5)
      out_g[[length(out_g) + 1]] <- data.frame(weighting = tag, model = mlab, slope = bt, SE = se, p = p)
    }
  }
  save_r_table(do.call(rbind, out_e), "R05_T09e_length_model_factor_tests")
  AM <- do.call(rbind, out_f)
  save_r_table(AM, "R05_T09f_length_model_adjusted_means")
  am <- AM[grepl("MAIN", AM$weighting) & AM$term == "fishing season", ]
  p <- ggplot(am, aes(level)) +
    geom_point(aes(y = raw_mean, shape = "raw (catch-weighted) mean"), colour = "#8a8984", size = 2.2) +
    geom_pointrange(aes(y = adjusted_mean, ymin = CI95_low, ymax = CI95_high, shape = "model-adjusted mean (95% CI)"),
                    colour = "#5b9bd5") +
    geom_hline(yintercept = L50, linetype = 3) +
    annotate("text", x = Inf, y = L50, label = L50_LABEL, hjust = 1.02, vjust = -0.5, size = 3) +
    scale_shape_manual(values = c("model-adjusted mean (95% CI)" = 16, "raw (catch-weighted) mean" = 1)) +
    labs(x = "Fishing season (Aug-May)", y = "Mean fork length, FL (cm)", shape = NULL,
         title = paste("Length model: season effect after month,", area_lab, "and vessel (R)")) + theme_yft
  save_fig(p, "R05_F01_length_model_adjusted_means_by_season")
  save_r_table(do.call(rbind, out_g), "R05_T09g_length_model_trend")
})

save_checks()
