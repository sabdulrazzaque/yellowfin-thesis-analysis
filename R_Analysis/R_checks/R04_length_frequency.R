# =====================================================================================================
# R04_length_frequency.R  -  checks Python script 04 (descriptive statistics and length frequency)
#
#   T02  unweighted descriptive statistics (n, mean, SD, median, mode class, min, max, P5, P95)
#   T02w catch-weighted statistics (MAIN), overall and by fishing season and monsoon season
#   T05  length-frequency counts in the recorded 5 cm classes expressed in FL (4.66 cm FL wide, class_edges());
#   T05w catch-weighted % per class
# =====================================================================================================
source("R00_setup.R")
start_script("R04", "Length frequency and descriptive statistics (Python script 04)")
obs <- load_observer(); rec <- obs$rec; lng <- obs$lng
x <- lng$FL_cm; w <- lng$w_catch

step("T02 unweighted, overall", {
  t02 <- read_py("T02_descriptives_overall")
  e <- make_edges(x, BIN); cnt <- hist_counts(x, e)
  modal <- e[which.max(cnt)] + BIN / 2
  q <- stats::quantile(x, c(0.05, 0.5, 0.95), type = 7)     # type 7 = pandas / numpy default
  r <- c(n = length(x), mean = mean(x), SD = sd(x), median = unname(q[2]), min = min(x), max = max(x),
         P5 = unname(q[1]), P95 = unname(q[3]))
  for (nm in names(r)) chk("T02 overall", nm, pyv(t02, nm), r[[nm]], digits = 1)
  chk("T02 overall", "modal class mid-point", pyv(t02, paste0("mode_", BIN_LABEL, "_class_mid")), modal, digits = 1)
})

describe_w <- function(xx, ww) {
  q <- wquantile(xx, ww, c(0.05, 0.25, 0.5, 0.75, 0.95))
  c(fish_measured = length(xx), raised_fish = sum(ww), mean = wmean(xx, ww), SD = wsd(xx, ww),
    P5 = q[1], P25 = q[2], median = q[3], P75 = q[4], P95 = q[5],
    pct_below_L50 = wshare(xx < L50, ww), pct_below_sens = wshare(xx < L50_SENS, ww))
}
py_sens_col <- function(tab) { s <- grep("^pct_below_L50_sens", names(tab), value = TRUE); if (length(s)) s[1] else "none" }

step("T02w catch-weighted, overall (MAIN)", {
  t <- read_py("T02w_descriptives_overall_catch_weighted")
  r <- describe_w(x, w)
  for (nm in setdiff(names(r), "pct_below_sens")) chk("T02w overall", nm, pyv(t, nm), r[[nm]], digits = 1)
  chk("T02w overall", sprintf("pct_below_L50 sensitivity (%.1f cm)", L50_SENS), pyv(t, py_sens_col(t)), r[["pct_below_sens"]], digits = 1)
  save_r_table(data.frame(statistic = names(r), R_value = round(unname(r), 3)), "R04_T02w_overall_catch_weighted")
})

for (g in c("fishing_season", "monsoon_season")) {
  step(paste("T02w catch-weighted by", g), {
    t <- read_py(paste0("T02w_descriptives_", g, "_catch_weighted"))
    out <- list()
    for (lev in sort(unique(lng[[g]]))) {
      m <- lng[[g]] == lev
      r <- describe_w(x[m], w[m])
      for (nm in c("fish_measured", "mean", "median", "pct_below_L50"))
        chk(paste("T02w by", g), paste(lev, nm), pyv(t, nm, row = lev), r[[nm]], digits = 1)
      out[[lev]] <- data.frame(group = lev, t(round(r, 2)), check.names = FALSE)
    }
    save_r_table(do.call(rbind, out), paste0("R04_T02w_by_", g))
  })
}

# class labels as script 04: pd.cut rounds the limits to 3 decimals, then int() truncates
lf_labels <- function(e) { r <- trunc(round(e, 3)); sprintf("%d-%d", as.integer(r[-length(e)]), as.integer(r[-1])) }

step("T05 length-frequency counts (4.66 cm FL classes)", {
  t05 <- read_py(paste0("T05_LF_overall_", BIN_LABEL))
  e <- make_edges(x, BIN)
  cls <- cut(x, e, right = FALSE)                       # [a, b) classes, as pandas pd.cut(right=False)
  cnt <- as.numeric(table(cls))
  lab <- lf_labels(e)
  if (!is.null(t05)) {
    py_n <- t05$n[match(lab, t05[[1]])]
    chk("T05 counts", "number of length classes", nrow(t05), length(lab))
    chk("T05 counts", "largest class difference |R - Python| (fish)", 0, max(abs(cnt - py_n), na.rm = TRUE))
    chk("T05 counts", "fish counted in T05", sum(t05$n), sum(cnt))
  }
  # The top class edge: a fish exactly AT the last edge falls outside every [a, b) class.
  at_top <- sum(is.na(cls))
  chk("T05 counts", "fish left out of T05/T05w (length = upper edge of the last class)", 0, at_top, kind = "info",
      note = if (at_top > 0) sprintf(paste("PYTHON NOTE: %d fish of %.0f cm (the longest) are not counted in T05/T05w,",
                                           "because pd.cut(right=False) leaves the last class open on the right;",
                                           "the catch curve (np.histogram) includes them. Effect is tiny but can be",
                                           "fixed by adding one more class edge in script 04."),
                                     at_top, max(x)) else "no fish lost at the top edge")
  save_r_table(data.frame(class = lab, R_count = cnt), "R04_T05_LF_overall")
})

step("T05w catch-weighted % per class", {
  t05w <- read_py(paste0("T05w_LF_overall_", BIN_LABEL, "_catch_weighted_pct"))
  e <- make_edges(x, BIN)
  cls <- cut(x, e, right = FALSE)
  s <- tapply(w, cls, sum); s[is.na(s)] <- 0
  pct <- 100 * s / sum(s)
  lab <- lf_labels(e)
  if (!is.null(t05w)) {
    py_p <- t05w$raised_fish[match(lab, t05w[[1]])]
    chk("T05w %", "largest class difference |R - Python| (percentage points)", 0, max(abs(pct - py_p), na.rm = TRUE),
        tol = 0.005 + 1e-9)
  }
})

step("figure: length frequency, catch-weighted and unweighted", {
  e <- make_edges(x, BIN); mid <- e[-length(e)] + BIN / 2
  cw <- hist_counts(x, e, w); cu <- hist_counts(x, e)
  df <- rbind(data.frame(L_mid = mid, pct = 100 * cw / sum(cw), weighting = "catch-weighted (main)"),
              data.frame(L_mid = mid, pct = 100 * cu / sum(cu), weighting = "unweighted"))
  p <- ggplot(df, aes(L_mid, pct, fill = weighting)) +
    geom_col(position = "identity", alpha = 0.6, width = BIN) +
    geom_vline(xintercept = L50, linetype = 2) +
    annotate("text", x = L50, y = max(df$pct), label = sprintf(" L50 = %.1f cm FL", L50),
             hjust = 0, vjust = 1, size = 3) +
    scale_fill_manual(values = COL_W) +
    labs(x = "Fork length (cm)", y = "% of fish", fill = NULL,
         title = sprintf("Fork length frequency, %.2f cm FL classes (= recorded 5 cm) (R)", BIN)) + theme_yft
  save_fig(p, "R04_F01_length_frequency")
  save_r_table(df, "R04_LF_by_weighting_pct")
})

save_checks()
