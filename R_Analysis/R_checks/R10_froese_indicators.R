# =====================================================================================================
# R10_froese_indicators.R  -  checks Python script 10 (Froese 2004 length-based indicators)
#
#   Lopt = Linf * 3 / (3 + M/K)   (main M = IOTC 2024 composite adult M, Farley et al. 2023 growth)
#   Pmat = % >= L50,  Popt = % within Lopt +/- 10%,  Pmega = % > 1.1 Lopt,  Pobj = Pmat + Popt + Pmega
#   Compared with T11b (parameters) and T11 (indicators, overall and by group).
#   Bootstrap 95% CIs (whole vessels resampled) are recomputed in R as INFO rows next to T11d (random numbers differ).
# =====================================================================================================
source("R00_setup.R")
start_script("R10", "Froese length-based indicators (Python script 10)")
obs <- load_observer(); lng <- obs$lng
T11 <- read_py("T11_froese_indicators"); T11b <- read_py("T11b_froese_parameters"); T11d <- read_py("T11d_froese_indicators_bootstrap_CI")
LINF <- CFG$GROWTH_MAIN$Linf; K <- CFG$GROWTH_MAIN$K            # fork length (FL), as published
M <- if (identical(CFG$M_MAIN, "IOTC2024")) CFG$M_COMPOSITE_IOTC2024 else 4.118 * K^0.73 * LINF^-0.33
Lopt <- LINF * 3 / (3 + M / K)
cat(sprintf("  Linf %.1f cm FL, K %.3f, M %.3f -> Lopt %.1f cm FL\n", LINF, K, M, Lopt))

indicators <- function(x, w = NULL, l50 = L50) {
  if (is.null(w)) w <- rep(1, length(x))
  tot <- sum(w)
  r <- c(n = length(x), `Pmat_%` = 100 * sum(w[x >= l50]) / tot,
         `Popt_%` = 100 * sum(w[x >= 0.9 * Lopt & x <= 1.1 * Lopt]) / tot,
         `Pmega_%` = 100 * sum(w[x > 1.1 * Lopt]) / tot, Lmean = wmean(x, w))
  c(r, `Pobj_%` = r[["Pmat_%"]] + r[["Popt_%"]] + r[["Pmega_%"]])
}

step("T11b parameters", {
  chk("T11b parameters", "Linf (cm FL)", pyv(T11b, "value", row = "Linf_cm"), LINF, rel = 1e-6)
  chk("T11b parameters", "M per year", pyv(T11b, "value", row = "M_per_yr"), M, rel = 1e-6)
  chk("T11b parameters", "Lopt (cm FL)", pyv(T11b, "value", row = "Lopt_cm"), Lopt, rel = 1e-6)
})

rows <- list()
step("T11 indicators", {
  x <- lng$FL_cm
  sets <- list(list("overall", lng$w_main, L50, rep(TRUE, nrow(lng))),
               list(sprintf("overall, L50 sensitivity = %.0f cm FL", L50_SENS), lng$w_main, L50_SENS,
                    rep(TRUE, nrow(lng))),
               list("overall (unweighted)", NULL, L50, rep(TRUE, nrow(lng))),
               list(sprintf("overall (capped raising factors, P%g)", CFG$RAISE_CAP_PCTL), lng$w_catch_capped, L50, rep(TRUE, nrow(lng))))
  for (s in sort(unique(lng$fishing_season))) sets[[length(sets) + 1]] <- list(paste("season", s), lng$w_main, L50, lng$fishing_season == s)
  for (s in CFG$SEASON_ORDER) if (any(lng$monsoon_season == s)) sets[[length(sets) + 1]] <- list(s, lng$w_main, L50, lng$monsoon_season == s)
  for (s in c("Sindh", "Balochistan")) if (any(lng$province %in% s)) sets[[length(sets) + 1]] <- list(s, lng$w_main, L50, lng$province %in% s)
  for (st in sets) {
    m <- st[[4]]
    r <- indicators(x[m], if (is.null(st[[2]])) NULL else st[[2]][m], st[[3]])
    for (nm in c("Pmat_%", "Popt_%", "Pmega_%", "Pobj_%", "Lmean"))
      chk("T11 indicators", paste(st[[1]], "|", nm), pyv(T11, nm, row = st[[1]]), r[[nm]], digits = 1)
    rows[[length(rows) + 1]] <- data.frame(group = st[[1]], t(round(r, 2)), check.names = FALSE)
  }
  TI <- do.call(rbind, rows)
  save_r_table(TI, "R10_T11_froese_indicators")
  sel <- TI$group %in% c("overall", "overall (unweighted)") | startsWith(TI$group, "season ")
  long <- do.call(rbind, lapply(c("Pmat_%", "Popt_%", "Pmega_%"), function(k)
    data.frame(group = sub("^season ", "", TI$group[sel]), indicator = sub("_%", "", k), pct = TI[[k]][sel])))
  long$group <- factor(long$group, levels = unique(long$group))
  long$indicator <- factor(long$indicator, levels = c("Pmat", "Popt", "Pmega"))
  p <- ggplot(long, aes(group, pct, fill = indicator)) + geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    scale_fill_manual(values = c(Pmat = "#5b9bd5", Popt = "#5aae61", Pmega = "#a07cc5")) +
    labs(x = NULL, y = "% of the catch", fill = NULL,
         title = sprintf("Froese indicators (L50 %.1f cm FL, Lopt %.1f cm FL); seasons catch-weighted (R)", L50, Lopt)) +
    theme_yft + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_fig(p, "R10_F01_froese_indicators")
})

step("T11d bootstrap CI (whole vessels resampled, INFO)", {
  set.seed(2026)
  B <- 1000
  okb <- !is.na(lng$Reg_no) & is.finite(lng$FL_cm)
  cl <- lng$Reg_no[okb]
  for (wtd in c(TRUE, FALSE)) {
    w <- if (wtd) lng$w_catch[okb] else rep(1, sum(okb))
    x <- lng$FL_cm[okb]
    g <- rowsum(cbind(all = w, mat = w * (x >= L50), opt = w * (x >= 0.9 * Lopt & x <= 1.1 * Lopt), mega = w * (x > 1.1 * Lopt)),
                as.character(cl))
    bt <- replicate(B, { s <- colSums(g[sample.int(nrow(g), nrow(g), replace = TRUE), , drop = FALSE]); 100 * s[2:4] / s[1] })
    ci <- apply(rbind(bt, Pobj = colSums(bt)), 1, stats::quantile, c(0.025, 0.975))
    lab <- if (wtd) "catch-weighted (catch-at-length) - MAIN" else "unweighted"
    i <- if (is.null(T11d)) integer(0) else which(T11d$resampling_unit == "vessels" & T11d$weighting == lab &
                                                     startsWith(T11d$L50, sprintf("L50 %.1f cm FL", L50)))
    for (j in 1:4) {
      nm <- c("Pmat", "Popt", "Pmega", "Pobj")[j]
      py_ci <- if (length(i)) T11d[[paste0(nm, "_95CI")]][i[1]] else NA
      lims <- suppressWarnings(as.numeric(strsplit(as.character(py_ci), "-", fixed = TRUE)[[1]]))
      chk("T11d bootstrap (vessels)", paste(lab, "|", nm, "| 95% CI low"), if (length(lims) == 2) lims[1] else NA, ci[1, j], kind = "info")
      chk("T11d bootstrap (vessels)", paste(lab, "|", nm, "| 95% CI high"), if (length(lims) == 2) lims[2] else NA, ci[2, j], kind = "info")
    }
  }
})

step("T11c indicators with the other growth curves", {
  T11c <- read_py("T11c_froese_growth_sensitivity")
  x <- lng$FL_cm; w <- lng$w_main
  for (j in seq_len(nrow(CFG$LIT_GROWTH))) {
    gname <- CFG$LIT_GROWTH$name[j]; Li <- CFG$LIT_GROWTH$Linf[j]; Ki <- CFG$LIT_GROWTH$K[j]
    if (abs(Li - LINF) < 1e-6 && abs(Ki - K) < 1e-6) next                     # the MAIN row, checked in T11
    Mi <- 4.118 * Ki^0.73 * Li^-0.33; Lo <- Li * 3 / (3 + Mi / Ki)
    i <- if (is.null(T11c)) NA else match(gname, T11c$growth)
    g <- function(col) if (is.na(i)) NA else T11c[[col]][i]
    chk("T11c growth sensitivity", paste(gname, "| M (Then 2015)"), g("M_per_yr"), Mi, digits = 2)
    chk("T11c growth sensitivity", paste(gname, "| Lopt"), g("Lopt_cm"), Lo, digits = 2)
    chk("T11c growth sensitivity", paste(gname, "| Popt %"), g("Popt_%"), wshare(x >= 0.9 * Lo & x <= 1.1 * Lo, w), digits = 2)
    chk("T11c growth sensitivity", paste(gname, "| Pmega %"), g("Pmega_%"), wshare(x > 1.1 * Lo, w), digits = 2)
  }
})

step("T11e ICES length-based indicators", {
  T11e <- read_py("T11e_length_based_indicators_ICES")
  e <- make_edges(lng$FL_cm, BIN)
  lbi <- function(x, w) {
    h <- hist_counts(x, e, w); Lc <- e[which(h >= 0.5 * max(h))[1]]
    o <- order(x, decreasing = TRUE); cw <- cumsum(w[o]) / sum(w)
    Lmax5 <- if (any(cw <= 0.05)) wmean(x[o][cw <= 0.05], w[o][cw <= 0.05]) else max(x)
    sel <- x >= Lc; Lmean <- wmean(x[sel], w[sel]); LFM <- 0.75 * Lc + 0.25 * LINF
    c("Lc / Lmat" = Lc / L50, "L25% / Lmat" = wquantile(x, w, 0.25) / L50, "Lmax5% / Linf" = Lmax5 / LINF,
      "Pmega" = wshare(x > 1.1 * Lopt, w), "Lmean / Lopt" = Lmean / Lopt, "Lmean / L_F=M" = Lmean / LFM)
  }
  r <- lbi(lng$FL_cm, lng$w_main)
  for (nm in names(r)) chk("T11e ICES indicators", nm, if (is.null(T11e)) NA else T11e$value[match(nm, T11e$indicator)], r[[nm]],
                           digits = 3, rel = if (nm == "Lmax5% / Linf") 1e-3 else 1e-6,
                           note = if (nm == "Lmax5% / Linf") "fish tied at the 5% boundary may be ordered differently (tiny effect)" else "")
})

step("T11f juvenile share by fishing season", {
  T11f <- read_py("T11f_juvenile_share_by_fishing_season")
  set.seed(2026)
  for (se in sort(unique(lng$fishing_season))) {
    d <- lng[lng$fishing_season == se, ]
    est <- wshare(d$FL_cm < L50, d$w_main)
    g <- rowsum(cbind(d$w_main, d$w_main * (d$FL_cm < L50)), d$Reg_no)
    bs <- replicate(500, { s <- colSums(g[sample.int(nrow(g), nrow(g), replace = TRUE), , drop = FALSE]); 100 * s[2] / s[1] })
    i <- if (is.null(T11f)) NA else match(se, T11f$fishing_season)
    g_ <- function(col) if (is.na(i)) NA else T11f[[col]][i]
    chk("T11f juveniles by season", paste(se, "| juveniles %"), g_("juveniles_%"), est, digits = 2)
    chk("T11f juveniles by season", paste(se, "| vessels"), g_("vessels"), nrow(g))
    chk("T11f juveniles by season", paste(se, "| 95% CI low"), g_("CI95_low"), stats::quantile(bs, 0.025), kind = "info")
    chk("T11f juveniles by season", paste(se, "| 95% CI high"), g_("CI95_high"), stats::quantile(bs, 0.975), kind = "info")
  }
})

save_checks()
