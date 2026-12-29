# =====================================================================================================
# RF07_growth_age.R  -  R versions of the figures and maps of Python scripts 07 (ELEFAN growth) and 07b (ages)
#   07: G_F01a/b (TropFishR restructured LFQ + growth curves), G_F02 (months pooled), G_F03 (K by group, Python G01),
#       G_F04 (growth curves), G_F05 (K-scan Python vs TropFishR), G_F06 (bootstrap, Python G03b/G03e),
#       G_F07 (Rn surface, TropFishR), G_F08 (sensitivity to class width and MA, TropFishR),
#       G_F09 (leave-one-vessel-out, TropFishR)
#   07b: A_F01-A_F04, A_M01-A_M03
# The TropFishR runs here take several minutes in total (G_F07, G_F08, G_F09).
# =====================================================================================================
source("RF_setup.R")
start_figs("RF07", "Figures and maps of scripts 07 and 07b (growth, age)")
suppressPackageStartupMessages(library(TropFishR))
G01 <- read_tab("G01_vbgm_all_runs"); G02 <- read_tab("G02_K_scan_Linf_fixed")
LINF_FIX <- CFG$LINF_FIXED

make_lfq <- function(d, bin = BIN, pooled = FALSE) {        # classes = recorded 5 cm classes in FL (4.66 cm)
  d <- d[is.finite(d$FL_cm) & !is.na(d$Fishing_Date), ]
  mon <- if (pooled) sprintf("%s-%02d", ifelse(as.integer(format(d$Fishing_Date, "%m")) >= 8, "2014", "2015"), as.integer(format(d$Fishing_Date, "%m")))
         else format(d$Fishing_Date, "%Y-%m")
  n_ <- table(mon); keep <- names(n_)[n_ >= 30]; d <- d[mon %in% keep, ]; mon <- mon[mon %in% keep]
  e <- make_edges(d$FL_cm, bin); k <- pmin(pmax(findInterval(d$FL_cm, e), 1), length(e) - 1)
  ms <- sort(unique(mon))
  catch <- matrix(as.numeric(table(factor(k, levels = seq_len(length(e) - 1)), factor(mon, levels = ms))), nrow = length(e) - 1)
  structure(list(sample.no = seq_along(ms), midLengths = e[-length(e)] + bin / 2, dates = as.Date(paste0(ms, "-15")), catch = catch),
            class = "lfq")
}
LFQ <- make_lfq(lng)
kscan <- function(lfq, Kr = seq(0.10, 1.50, by = 0.02), MA = 5) {
  ef <- TropFishR::ELEFAN(lfq, Linf_fix = LINF_FIX, K_range = Kr, MA = MA, hide.progressbar = TRUE, plot = FALSE, contour = FALSE)
  list(K = ef$par$K, Rn = ef$Rn_max, t_anchor = ef$par$t_anchor, scan = as.numeric(ef$score_mat), Kr = Kr, fit = ef)
}
g01v <- function(run, col) if (is.null(G01)) NA else suppressWarnings(as.numeric(G01[[col]][which(G01$run == run)[1]]))
lfq_fit_plot <- function(lfq, par, title) function() {
  rs <- TropFishR::lfqRestructure(lfq, MA = 5)
  graphics::par(mfrow = c(2, 1), mar = c(3, 4, 2.5, 1))
  plot(rs, Fname = "catch", date.axis = "modern")
  graphics::title(main = "(a) Observed monthly length frequencies (R, TropFishR)", cex.main = 0.9)
  ok <- all(is.finite(unlist(par[c("Linf", "K", "t_anchor")])))
  if (ok) plot(rs, Fname = "rcounts", date.axis = "modern", par = par) else plot(rs, Fname = "rcounts", date.axis = "modern")
  graphics::title(main = paste("(b) Restructured frequencies (black = peaks) and growth curves:", title), cex.main = 0.9)
}

D <- tryCatch(kscan(LFQ), error = function(e) NULL)
fig("G_F01a_elefan_lfq_used_run", w = 12, h = 8, src = "R data, TropFishR (Linf fixed, K from the TropFishR K-scan)", {
  if (is.null(D)) stop("TropFishR K-scan failed")
  lfq_fit_plot(LFQ, list(Linf = LINF_FIX, K = D$K, t_anchor = D$t_anchor), sprintf("TropFishR, Linf %.0f cm (fixed), K %.2f", LINF_FIX, D$K))
})
fig("G_F01b_elefan_lfq_comparison_run", w = 12, h = 8, src = "R data, TropFishR; growth parameters of Python run A (G01)", {
  ta <- g01v("A", "t_anchor"); if (!is.finite(ta)) ta <- 0.5
  lfq_fit_plot(LFQ, list(Linf = g01v("A", "Linf"), K = g01v("A", "K"), t_anchor = ta),
               sprintf("Python run A, Linf %.0f cm, K %.2f", g01v("A", "Linf"), g01v("A", "K")))
})
fig("G_F02_elefan_months_pooled", w = 8.5, h = 8, src = "R data, TropFishR (months pooled over years, Aug -> May)", {
  lp <- make_lfq(lng, pooled = TRUE); Dp <- kscan(lp)
  lfq_fit_plot(lp, list(Linf = LINF_FIX, K = Dp$K, t_anchor = Dp$t_anchor), sprintf("months pooled, Linf %.0f (fixed), K %.2f", LINF_FIX, Dp$K))
})
fig("G_F03_vbgm_estimates_by_group", w = 7.5, h = 6, src = "Python table G01_vbgm_all_runs (group fits are made by elefan_py)", {
  if (is.null(G01)) stop("G01 not found")
  g <- G01[!is.na(suppressWarnings(as.numeric(G01$K))), ]
  g$K <- as.numeric(g$K); g$lab <- paste(g$run, g$group, g$level, sep = " | ")
  g$plaus <- ifelse(g$K > 1 | as.numeric(g$phi_prime) < 3.8 | as.numeric(g$phi_prime) > 4.4, "implausible (K > 1 or phi' outside 3.8-4.4)", "plausible")
  ggplot(g, aes(K, stats::reorder(lab, K), shape = plaus)) + geom_point(colour = C_BAR, size = 2) +
    geom_vline(xintercept = CFG$GROWTH_MAIN$K, colour = "#a07cc5") + scale_shape_manual(values = c(4, 16), name = NULL) +
    labs(x = "K (per year)", y = NULL, title = "ELEFAN estimates of K by group (Python runs, drawn in R)") + theme_yft +
    theme(axis.text.y = element_text(size = 6))
})
fig("G_F04_vbgm_curves", w = 8.5, h = 5, {
  t <- seq(0, 10, by = 0.05)
  lit <- CFG$LIT_GROWTH                                              # published growth, FL
  d <- do.call(rbind, lapply(seq_len(nrow(lit)), function(i) data.frame(age = t, L = lit$Linf[i] * (1 - exp(-lit$K[i] * t)), curve = lit$name[i])))
  add <- list(c(sprintf("TropFishR, Linf %.0f fixed", LINF_FIX), LINF_FIX, if (is.null(D)) NA else D$K),
              c("Python ELEFAN run A", g01v("A", "Linf"), g01v("A", "K")))
  for (a in add) if (all(is.finite(as.numeric(a[2:3])))) d <- rbind(d, data.frame(age = t, L = as.numeric(a[2]) * (1 - exp(-as.numeric(a[3]) * t)), curve = a[1]))
  ggplot(d, aes(age, L, colour = curve)) + geom_line(linewidth = 0.9) + geom_hline(yintercept = L50, linetype = 3) +
    labs(x = "Relative age (years, t0 = 0)", y = "Fork length (cm)", colour = NULL, title = "von Bertalanffy growth curves (R)") +
    theme_yft + theme(legend.text = element_text(size = 7)) + guides(colour = guide_legend(ncol = 2))
})
fig("G_F05_K_scan", w = 6.5, h = 3.8, src = "R data (TropFishR) and Python table G02", {
  if (is.null(D)) stop("TropFishR K-scan failed")
  d <- data.frame(K = D$Kr, Rn = D$scan, program = "R: TropFishR")
  if (!is.null(G02)) d <- rbind(d, data.frame(K = G02$K, Rn = G02$Rn, program = "Python: elefan_py"))
  ggplot(d, aes(K, Rn, colour = program)) + geom_line(linewidth = 0.9) + scale_colour_manual(values = c(C_ACC, C_BAR), name = NULL) +
    labs(x = "K (per year)", y = "Rn", title = sprintf("K-scan with Linf fixed at %.0f cm (run D) (R)", LINF_FIX)) + theme_yft
})
fig("G_F06_bootstrap", w = 7, h = 4, src = "Python tables G03e / G03b (bootstrap of elefan_py)", {
  b <- read_tab("G03e_vbgm_bootstrap_raw_Linf_fixed"); if (is.null(b)) b <- read_tab("G03b_vbgm_bootstrap_raw")
  if (is.null(b)) stop("bootstrap table not found")
  ggplot(b, aes(K)) + geom_histogram(bins = 30, fill = C_BAR, colour = "white") +
    geom_vline(xintercept = stats::quantile(b$K, c(0.025, 0.975), na.rm = TRUE), linetype = 2) +
    labs(x = "K (per year)", y = "Bootstrap runs", title = sprintf("Bootstrap distribution of K (Linf fixed at %.0f cm FL) (Python runs, drawn in R)", LINF_FIX)) + theme_yft
})
fig("G_F07_Rn_response_surface", w = 7, h = 5, src = "R data, TropFishR::ELEFAN grid", {
  Lr <- seq(130, 205, by = 3); Kr <- seq(0.10, 1.50, by = 0.05)
  ef <- TropFishR::ELEFAN(LFQ, Linf_range = Lr, K_range = Kr, MA = 5, hide.progressbar = TRUE, plot = FALSE, contour = FALSE)
  sm <- as.matrix(ef$score_mat)
  dn <- if (!is.null(dimnames(sm)) && !is.null(dimnames(sm)[[1]])) lapply(dimnames(sm), as.numeric) else
    if (nrow(sm) == length(Lr)) list(Lr, Kr) else list(Kr, Lr)
  d <- expand.grid(a = dn[[1]], b = dn[[2]]); d$Rn <- as.vector(sm)
  if (mean(d$a) > 50) names(d)[1:2] <- c("Linf", "K") else names(d)[1:2] <- c("K", "Linf")
  ggplot(d, aes(Linf, K, fill = Rn)) + geom_raster() + scale_fill_viridis_c(name = "Rn") +
    geom_point(aes(x = ef$par$Linf, y = ef$par$K), colour = "white", shape = 3, size = 3, inherit.aes = FALSE) +
    labs(x = "Linf (cm FL)", y = "K (per year)", title = "ELEFAN score surface (Rn) over Linf and K (R, TropFishR)") + theme_yft
})
fig("G_F08_sensitivity_bin_MA", w = 5.5, h = 3.6, src = "R data, TropFishR K-scans (Linf fixed)", {
  d <- expand.grid(bin = c(2, 3, 5), MA = c(5, 7, 9)); d$K <- NA         # recorded class widths (as script 07, H runs)
  for (i in seq_len(nrow(d))) d$K[i] <- tryCatch(kscan(make_lfq(lng, class_width(d$bin[i])), MA = d$MA[i])$K, error = function(e) NA)
  ggplot(d, aes(factor(bin), K, colour = factor(MA), group = factor(MA))) + geom_point(size = 2.5) + geom_line() +
    labs(x = "Length-class width (cm, recorded classes)", y = "K (per year)", colour = "MA", title = "Sensitivity of the ELEFAN K estimate (R, TropFishR)") + theme_yft
})
fig("G_F09_leave_one_vessel_out", w = 6.5, h = 0.32 * n_distinct(lng$Reg_no) + 1.6, src = "R data, TropFishR K-scans (Linf fixed)", {
  vs <- sort(unique(lng$Reg_no))
  # anonymous codes (V01, V02 ...): registration numbers are private and must not appear on figures
  d <- data.frame(vessel_left_out = sprintf("V%02d", seq_along(vs)), K = vapply(vs, function(v) tryCatch(kscan(make_lfq(lng[lng$Reg_no != v, ]))$K, error = function(e) NA_real_), 0))
  ggplot(d, aes(K, stats::reorder(vessel_left_out, K))) + geom_point(colour = C_BAR, size = 2) +
    geom_vline(xintercept = if (is.null(D)) NA else D$K, colour = C_ACC) +
    labs(x = "K (per year)", y = "Vessel left out", title = sprintf("Leave-one-vessel-out K, Linf fixed at %.0f cm (R, TropFishR)", LINF_FIX)) + theme_yft +
    theme(axis.text.y = element_text(size = 6))
})

# ---------------------------------------------------------------- 07b ages
GR <- CFG$AGE_GROWTH_SFL
GR$t0[is.na(GR$t0)] <- -10^(-0.3922 - 0.2752 * log10(GR$Linf_sfl[is.na(GR$t0)]) - 1.038 * log10(GR$K[is.na(GR$t0)]))
AP <- CFG$AGE_PLUS; AGE_LAB <- c(as.character(0:(AP - 1)), paste0(AP, "+"))
sfl <- lng$FL_cm                                       # fork length, as the growth curves
age_of <- function(j, L = sfl) GR$t0[j] - log(1 - pmin(L, 0.995 * GR$Linf_sfl[j]) / GR$Linf_sfl[j]) / GR$K[j]
jm <- match(CFG$AGE_GROWTH_MAIN, GR$name); if (is.na(jm)) jm <- 1
lng$age <- age_of(jm); lng$age_class <- factor(AGE_LAB[pmin(pmax(floor(lng$age), 0), AP) + 1], levels = AGE_LAB)

fig("A_F01_growth_curves_age", w = 7, h = 4.2, {
  t <- seq(0, 8, by = 0.05)
  d <- do.call(rbind, lapply(seq_len(nrow(GR)), function(j) data.frame(age = t, L = pmax(GR$Linf_sfl[j] * (1 - exp(-GR$K[j] * (t - GR$t0[j]))), 0),
                                                                       curve = GR$name[j])))
  ggplot(d, aes(age, L, colour = curve)) + geom_line(linewidth = 1) + geom_hline(yintercept = L50, linetype = 3) +
    labs(x = "Age (years)", y = "Fork length (cm)", colour = NULL, title = "Growth curves used to give each fish an age (R)") +
    theme_yft + guides(colour = guide_legend(ncol = 1))
})
fig("A_F02_catch_at_age_by_fishing_season", w = 7, h = 4, {
  d <- as.data.frame(xtabs(w_main ~ fishing_season + age_class, lng))
  d$pct <- 100 * d$Freq / ave(d$Freq, d$fishing_season, FUN = sum)
  ggplot(d, aes(fishing_season, pct, fill = age_class)) + geom_col(width = 0.7) + scale_fill_brewer(palette = "PuBu", name = "Age (years)") +
    labs(y = "Catch (%)", title = sprintf("Catch-at-age by fishing season (cohort slicing, %s growth) (R)", CFG$AGE_GROWTH_MAIN)) +
    lab_season() + theme_yft
})
fig("A_F03_modal_progression", w = 7.2, h = 2.6 * ceiling(n_distinct(lng$fishing_season) / 2) + 0.6, {
  e <- make_edges(lng$FL_cm, BIN); mo <- list()
  for (s in seasons_of(lng$fishing_season)) for (m in MONTH_ORDER) {
    k <- lng$fishing_season == s & lng$month == m
    if (sum(k) >= 30) { h <- hist_counts(lng$FL_cm[k], e, lng$w_main[k]); mo[[length(mo) + 1]] <- data.frame(season = s, month = m, mode = e[which.max(h)] + BIN / 2) }
  }
  mo <- do.call(rbind, mo); mo$mi <- match(mo$month, MONTH_ORDER) - 1
  pr <- do.call(rbind, lapply(split(mo, mo$season), function(x) {
    x <- x[order(x$mi), ]; L0 <- x$mode[1]; mi <- x$mi[1]:9; dt <- (mi - x$mi[1]) / 12
    do.call(rbind, lapply(seq_len(nrow(GR)), function(j) data.frame(season = x$season[1], mi = mi, curve = GR$name[j],
      L = GR$Linf_sfl[j] - (GR$Linf_sfl[j] - L0) * exp(-GR$K[j] * dt))))
  }))
  ggplot() + geom_line(data = pr, aes(mi, L, colour = curve)) + geom_point(data = mo, aes(mi, mode), size = 1.8) +
    facet_wrap(~season, ncol = 2) + scale_x_continuous(breaks = 0:9, labels = substr(MONTH_LAB, 1, 1)) +
    labs(x = "Month (Aug -> May)", y = "Modal FL (cm)", colour = NULL,
         title = "Length modes month by month (points) and growth predicted by each curve from the first mode (R)") + theme_yft
})
fig("A_F04_age_composition_by_curve", w = 7, h = 3.6, {
  d <- do.call(rbind, lapply(seq_len(nrow(GR)), function(j) {
    cl <- factor(AGE_LAB[pmin(pmax(floor(age_of(j)), 0), AP) + 1], levels = AGE_LAB)
    rbind(data.frame(curve = GR$name[j], w = "catch-weighted", age = AGE_LAB, pct = 100 * as.numeric(tapply(lng$w_main, cl, sum)) / sum(lng$w_main)),
          data.frame(curve = GR$name[j], w = "unweighted", age = AGE_LAB, pct = 100 * as.numeric(table(cl)) / nrow(lng)))
  }))
  d$pct[is.na(d$pct)] <- 0; d$age <- factor(d$age, levels = rev(AGE_LAB))
  ggplot(d, aes(w, pct, fill = age)) + geom_col(width = 0.7) + facet_wrap(~curve) + coord_flip() +
    scale_fill_brewer(palette = "PuBu", direction = -1, name = "Age") +
    labs(x = NULL, y = "% of fish", title = "Age composition: growth curve and weighting (R)") + theme_yft
})
age_cells <- function(age_vec, val) {
  p <- lng[is.finite(lng$lat), ]; a <- age_vec[is.finite(lng$lat)]
  k <- paste(floor(p$lat) + 0.5, floor(p$lon) + 0.5)
  g <- data.frame(k = unique(k)); g$clat <- floor(p$lat[match(g$k, k)]) + 0.5; g$clon <- floor(p$lon[match(g$k, k)]) + 0.5
  g$n <- as.numeric(table(k)[g$k])
  g$v <- vapply(g$k, function(x) { m <- k == x; if (val == "mean") wmean(a[m], p$w_main[m]) else wshare(floor(a[m]) <= 0, p$w_main[m]) }, 0)
  g[g$n >= 10, ]
}
fig("A_M01_mean_age_1deg", kind = "map", w = 8, h = 6.5,
    map_plot(list(geom_tile(data = age_cells(lng$age, "mean"), aes(clon, clat, fill = v), width = 1, height = 1, colour = "white"),
                  scale_fill_distiller(palette = "PuBu", direction = 1, name = "Mean age\n(years)")),
             title = sprintf("Catch-weighted mean age per 1-degree cell (>= 10 fish; %s growth) (R)", CFG$AGE_GROWTH_MAIN)))
fig("A_M02_pct_age0_1deg", kind = "map", w = 8, h = 6.5,
    map_plot(list(geom_tile(data = age_cells(lng$age, "age0"), aes(clon, clat, fill = v), width = 1, height = 1, colour = "white"),
                  scale_fill_distiller(palette = "Oranges", direction = 1, limits = c(0, 100), name = "% age 0")),
             title = "Age-0 fish (% of the catch) per 1-degree cell (>= 10 fish) (R)"))
fig("A_M03_mean_age_comparison_growth_1deg", kind = "map", w = 12, h = 5, {
  d <- do.call(rbind, lapply(seq_len(nrow(GR)), function(j) { g <- age_cells(age_of(j), "mean"); g$curve <- GR$name[j]; g }))
  map_plot(list(geom_tile(data = d, aes(clon, clat, fill = v), width = 1, height = 1, colour = "white"),
                scale_fill_distiller(palette = "PuBu", direction = 1, name = "Mean age"), facet_wrap(~curve)),
           title = "Mean age per 1-degree cell under each growth curve (R)") + theme(legend.position = "bottom")
})

save_figs()
