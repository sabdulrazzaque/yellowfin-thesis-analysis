# =====================================================================================================
# RF04_length_frequency.R  -  R versions of the figures of Python script 04
#   F01, F02, F02b, F03, F04, F05, F14, F18, F19
# =====================================================================================================
source("RF_setup.R")
start_figs("RF04", "Figures of script 04 (length frequency)")
E5 <- make_edges(lng$FL_cm, BIN)
w_other <- if (identical(CFG$WEIGHTING_MAIN, "catch")) rep(1, nrow(lng)) else lng$w_catch
lng$month_name <- factor(month.abb[lng$month], levels = MONTH_LAB)

lf_df <- function(d, wm, wo, group = "all") {
  mid <- E5[-length(E5)] + BIN / 2
  data.frame(group = group, mid = mid, pct = lf_pct(d$FL_cm, wm, E5), pct_other = lf_pct(d$FL_cm, wo, E5),
             stage = ifelse(mid < L50, "juvenile", "mature"))
}
lf_plot <- function(d, title = NULL) {
  ggplot(d, aes(mid)) + geom_col(aes(y = pct, fill = stage), width = 0.92 * BIN) +
    geom_step(aes(x = mid - BIN / 2, y = pct_other, colour = CFG$OTHER_LABEL), direction = "hv", linewidth = 0.5) +
    geom_vline(xintercept = L50, linewidth = 0.4) + juv_fill + scale_colour_manual(values = "#333333", name = NULL) +
    labs(x = "Fork length (cm)", y = "Fish (%)", title = title,
         caption = sprintf("bars: %s; line: %s; vertical line L50 = %.1f cm FL", CFG$WEIGHT_LABEL, CFG$OTHER_LABEL, L50)) +
    theme_yft
}

fig("F01_LF_overall", w = 7.5, h = 4.2, {
  d <- lf_df(lng, lng$w_main, w_other)
  lf_plot(d, sprintf("Length frequency of the yellowfin catch, %s to %s (n = %s; %.0f%% juveniles) (R)",
                     min(lng$fishing_season), max(lng$fishing_season), format(nrow(lng), big.mark = ","), pct_juv(lng$FL_cm, lng$w_main)))
})
panel_fig <- function(by, order, name) {
  order <- order[order %in% unique(as.character(lng[[by]]))]
  d <- do.call(rbind, lapply(order, function(k) {
    m <- as.character(lng[[by]]) == k
    lf_df(lng[m, ], lng$w_main[m], w_other[m], sprintf("%s (n = %s; %.0f%% juveniles)", k, format(sum(m), big.mark = ","),
                                                         pct_juv(lng$FL_cm[m], lng$w_main[m])))
  }))
  d$group <- factor(d$group, levels = unique(d$group))
  fig(name, w = 7.5, h = 2.3 * ceiling(length(order) / 2) + 0.8, lf_plot(d) + facet_wrap(~group, ncol = 2) +
        theme(strip.text = element_text(size = 7.5)))
}
panel_fig("fishing_season", seasons_of(lng$fishing_season), "F02_LF_by_fishing_season")
panel_fig("monsoon_season", CFG$SEASON_ORDER, "F03_LF_by_monsoon_season")
panel_fig("province", c("Sindh", "Balochistan", "Unknown"), "F04_LF_by_province")
panel_fig("month_name", MONTH_LAB, "F14_LF_by_month_all_years")

fig("F02b_catch_at_length_by_fishing_season", w = 7, h = 0.75 * n_distinct(lng$fishing_season) + 1.4, {
  S <- seasons_of(lng$fishing_season)
  d <- do.call(rbind, lapply(seq_along(S), function(i) {
    m <- lng$fishing_season == S[i]; h <- lf_pct(lng$FL_cm[m], lng$w_main[m], E5)
    data.frame(season = S[i], base = length(S) - i, mid = E5[-length(E5)] + BIN / 2, h = h / max(h) * 0.9)
  }))
  d$stage <- ifelse(d$mid < L50, "juvenile", "mature")
  ggplot(d) + geom_rect(aes(xmin = mid - BIN / 2, xmax = mid + BIN / 2, ymin = base, ymax = base + h, fill = stage)) +
    geom_vline(xintercept = L50, linewidth = 0.4) + juv_fill +
    scale_y_continuous(breaks = (length(S) - 1):0, labels = S) +
    labs(x = "Fork length (cm)", y = NULL, title = "Catch-at-length by fishing season (catch-weighted) (R)") + theme_yft
})

fig("F05_bhattacharya_overall", w = 7, h = 3.4, src = "R data; fitted segments from Python table T06_bhattacharya_overall", {
  cnt <- hist_counts(lng$FL_cm, E5, lng$w_main)
  ok <- cnt[-length(cnt)] > 0 & cnt[-1] > 0
  dln <- rep(NA_real_, length(cnt) - 1); dln[ok] <- log(cnt[-1][ok]) - log(cnt[-length(cnt)][ok])
  d <- data.frame(x = E5[2:(length(E5) - 1)], dln = dln)
  p <- ggplot(d, aes(x, dln)) + geom_hline(yintercept = 0, colour = "#8a8984") + geom_line(colour = C_BAR, na.rm = TRUE) +
    geom_point(colour = C_BAR, size = 1.5, na.rm = TRUE)
  t6 <- read_tab("T06_bhattacharya_overall")
  if (!is.null(t6)) {
    t6 <- t6[t6$weighting == CFG$WEIGHT_LABEL, ]
    for (j in seq_len(nrow(t6))) {
      seg <- d[d$x >= t6$from_cm[j] & d$x <= t6$to_cm[j], ]
      p <- p + geom_point(data = seg, colour = C_ACC, size = 2.4) +
        annotate("text", x = t6$mean_cm[j], y = max(d$dln, na.rm = TRUE), label = sprintf("%.0f", t6$mean_cm[j]), size = 2.8, colour = C_ACC)
    }
  }
  p + labs(x = "Fork length (cm)", y = "Delta ln N", title = sprintf("Bhattacharya plot, all years, %s (R)", CFG$WEIGHT_LABEL)) + theme_yft
})

fig("F18_sampling_intensity_fish_per_tonne", w = 9, h = 4, {
  q <- (as.integer(format(rec$Fishing_Date, "%m")) - 1) %/% 3 + 1; ql <- (as.integer(format(lng$Fishing_Date, "%m")) - 1) %/% 3 + 1
  k <- paste(rec$fishing_season, q); kl <- paste(lng$fishing_season, ql)
  t <- data.frame(k = sort(unique(k))); t$catch_t <- as.numeric(tapply(rec$TW_kg, k, sum, na.rm = TRUE)[t$k]) / 1000
  t$measured <- getv(table(kl), t$k); t$fpt <- t$measured / t$catch_t
  t$season <- sub(" .*$", "", t$k); t$quarter <- paste0("Q", sub("^.* ", "", t$k))
  ggplot(t, aes(quarter, fpt)) + geom_col(fill = C_BAR, width = 0.8) + facet_grid(~season, scales = "free_x", space = "free_x") +
    geom_hline(aes(yintercept = 1, linetype = "IOTC minimum: 1 fish measured per tonne"), colour = "#e06666") +
    scale_linetype_manual(values = 2, name = NULL) +
    labs(x = NULL, y = "Fish measured per tonne of catch",
         title = sprintf("Size-sampling intensity by fishing season and quarter (overall %.1f fish per t) (R)",
                         nrow(lng) / (sum(rec$TW_kg, na.rm = TRUE) / 1000))) + theme_yft
})

fig("F19_weighting_comparison", w = 7, h = 4, {
  S <- seasons_of(lng$fishing_season)
  alt_lab <- paste("raised to", if (identical(CFG$RAISE_UNIT, "record")) "vessel-day" else "record")
  d <- do.call(rbind, lapply(S, function(s) { m <- lng$fishing_season == s
    data.frame(season = s, w = c("catch-weighted (main)", "unweighted", alt_lab),
               pct = c(pct_juv(lng$FL_cm[m], lng$w_catch[m]), pct_juv(lng$FL_cm[m], rep(1, sum(m))), pct_juv(lng$FL_cm[m], lng$w_catch_alt[m]))) }))
  cols <- setNames(c(WCOL[["catch"]], WCOL[["unweighted"]], WCOL[["vessel_day"]] %or% "#66c2a5"), c("catch-weighted (main)", "unweighted", alt_lab))
  ggplot(d, aes(season, pct, colour = w, group = w, linetype = w == "catch-weighted (main)")) + geom_line(linewidth = 1) + geom_point(size = 2) +
    scale_colour_manual(values = cols, name = NULL) + scale_linetype_manual(values = c(`TRUE` = "solid", `FALSE` = "dotted"), guide = "none") +
    ylim(0, 100) + labs(y = sprintf("Juveniles (%% of fish < L50, %.1f cm FL)", L50),
                        title = "Juvenile share of the catch under three weightings (R)") + lab_season() + theme_yft
})

save_figs()
