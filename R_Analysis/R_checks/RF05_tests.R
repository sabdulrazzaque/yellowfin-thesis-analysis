# =====================================================================================================
# RF05_tests.R  -  R versions of the figures of Python script 05
#   F06, F07, F08 (box plots), F09 (ECDF), F20 (trend and vessel turnover), F21, F22 (length model)
#   F21 / F22 use the length model fitted in R by R05_tests_and_length_model.R (Output_R/tables/R05_T09*).
# =====================================================================================================
source("RF_setup.R")
start_figs("RF05", "Figures of script 05 (tests in time and space, length model)")

box_fig <- function(by, order, xlab, name) {
  order <- order[order %in% unique(lng[[by]])]
  d <- lng[lng[[by]] %in% order, ]; d$g <- factor(d[[by]], levels = order)
  wm <- data.frame(g = factor(order, levels = order), m = vapply(order, function(k) wmean(d$FL_cm[d$g == k], d$w_main[d$g == k]), 0),
                   n = as.numeric(table(d$g)))
  fig(name, w = max(6.5, 1.1 * length(order) + 2.5), h = 3.8, {
    ggplot(d, aes(g, FL_cm)) + geom_boxplot(fill = "#dbe9f6", colour = "#2f5f8f", outlier.size = 0.4, width = 0.5) +
      geom_point(data = wm, aes(g, m, shape = "catch-weighted mean"), colour = C_ACC, size = 2.6) +
      geom_hline(yintercept = L50, linetype = 2, colour = "#8a8984") +
      geom_text(data = wm, aes(g, -Inf, label = paste0("n=", format(n, big.mark = ","))), vjust = -0.5, size = 2.6) +
      scale_shape_manual(values = 18, name = NULL) +
      labs(x = xlab, y = "Fork length (cm)", title = sprintf("Fork length by %s (R)", tolower(sub(" \\(.*$", "", xlab)))) + theme_yft
  })
}
box_fig("fishing_season", seasons_of(lng$fishing_season), "Fishing season (Aug-May)", "F06_box_fishing_season")
box_fig("monsoon_season", CFG$SEASON_ORDER, "Monsoon season", "F07_box_monsoon_season")
box_fig("province", c("Sindh", "Balochistan", "Unknown"), "Province of the fishing position", "F08_box_province")

fig("F09_ecdf_province", w = 5.5, h = 3.5, {
  d <- lng[lng$province %in% c("Sindh", "Balochistan"), ]
  n_ <- table(d$province); d$lab <- sprintf("%s (n=%s)", d$province, format(as.numeric(n_[d$province]), big.mark = ","))
  ggplot(d, aes(FL_cm, colour = lab)) + stat_ecdf(linewidth = 0.9) + scale_colour_manual(values = c(C_BAR, C_ACC), name = NULL) +
    labs(x = "Fork length (cm)", y = "Cumulative proportion", title = "Fork length, Sindh vs Balochistan (R)") + theme_yft
})

fig("F20_trend_vessel_turnover", w = 7.5, h = 3.8, {
  S <- seasons_of(lng$fishing_season)
  vs_n <- table(lng$Reg_no, lng$fishing_season); core <- rownames(vs_n)[rowSums(vs_n >= 30) >= 4]
  one <- function(m, wtd, lab) data.frame(season = S, lab = lab, v = vapply(S, function(s) {
    k <- m & lng$fishing_season == s; wmean(lng$FL_cm[k], if (wtd) lng$w_catch[k] else rep(1, sum(k))) }, 0))
  all_ <- rep(TRUE, nrow(lng))
  d <- rbind(one(all_, TRUE, "all vessels, catch-weighted"), one(all_, FALSE, "all vessels, unweighted"),
             if (length(core)) one(lng$Reg_no %in% core, TRUE, sprintf("core vessels (n = %d), catch-weighted", length(core))))
  sidx <- match(lng$fishing_season, S) - 1
  dd <- data.frame(y = lng$FL_cm, t = sidx, g = factor(lng$Reg_no), w = lng$w_catch)
  ft <- stats::lm(y ~ 0 + t + g, data = dd, weights = w); V <- vcov_cr1(ft, dd$g); G <- attr(V, "G")
  b <- coef(ft)[["t"]]; se <- sqrt(V["t", "t"]); tq <- stats::qt(0.975, G - 1)
  ggplot(d, aes(season, v, colour = lab, group = lab, linetype = lab)) + geom_line(linewidth = 0.9, na.rm = TRUE) + geom_point(size = 2, na.rm = TRUE) +
    scale_colour_manual(values = c(WCOL[["catch"]], WCOL[["unweighted"]], WCOL[["core"]] %or% "#66c2a5"), name = NULL) +
    scale_linetype_manual(values = c("solid", "dotted", "dashed"), name = NULL) +
    annotate("text", x = 1, y = Inf, hjust = 0, vjust = 1.5, size = 2.8,
             label = sprintf("within-vessel trend: %.2f cm per season (95%% CI %.2f to %.2f, p = %.3g)", b, b - tq * se, b + tq * se,
                             2 * stats::pt(abs(b / se), G - 1, lower.tail = FALSE))) +
    labs(y = "Mean fork length (cm)", title = "Size trend over fishing seasons: does it survive vessel turnover? (R)") +
    lab_season() + theme_yft + theme(legend.text = element_text(size = 7))
})

AM <- tryCatch(utils::read.csv(file.path(R_TAB, "R05_T09f_length_model_adjusted_means.csv")), error = function(e) NULL)
FE <- tryCatch(utils::read.csv(file.path(R_TAB, "R05_T09e_length_model_factor_tests.csv")), error = function(e) NULL)
TG <- tryCatch(utils::read.csv(file.path(R_TAB, "R05_T09g_length_model_trend.csv")), error = function(e) NULL)
fig("F21_length_model_adjusted_means", w = 12, h = 3.8, src = "R length model (R05)", {
  if (is.null(AM)) stop("run R05_tests_and_length_model.R first (it fits the length model in R)")
  a <- AM[grepl("MAIN", AM$weighting), ]
  ps <- lapply(unique(a$term), function(tm) {
    x <- a[a$term == tm, ]
    if (tm == "month") x$level <- factor(x$level, levels = intersect(MONTH_LAB, x$level))
    ggplot(x, aes(level)) + geom_pointrange(aes(y = adjusted_mean, ymin = CI95_low, ymax = CI95_high), colour = C_BAR) +
      geom_point(aes(y = raw_mean), shape = 1, colour = "#8a8984", size = 2) + geom_hline(yintercept = L50, linetype = 3) +
      labs(x = NULL, y = "Mean fork length (cm)", title = paste("Adjusted for the other terms:", tm)) + theme_yft +
      theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 7))
  })
  patchwork::wrap_plots(ps, nrow = 1) + patchwork::plot_annotation(
    title = "Length model: mean FL ~ season + month + area + vessel (dots: model-adjusted, 95% CI clustered by vessel; circles: raw) (R)")
})
fig("F22_length_model_effects_and_trend", w = 11, h = 3.8, src = "R length model (R05)", {
  if (is.null(FE) || is.null(TG)) stop("run R05_tests_and_length_model.R first")
  a <- ggplot(FE, aes(100 * partial_R2, term, fill = weighting)) + geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    scale_fill_manual(values = c(WCOL[["catch"]], WCOL[["unweighted"]]), name = NULL) +
    labs(x = "Partial R2 (% of variance explained by the term)", y = NULL, title = "(a) Which factors explain record mean length") + theme_yft
  G <- n_distinct(lng$Reg_no); tq <- stats::qt(0.975, G - 1)
  TG$lab <- paste0(ifelse(grepl("no vessel", TG$model), "without vessel", "with vessel"), " | ", TG$weighting)
  b <- ggplot(TG, aes(slope, lab)) + geom_vline(xintercept = 0, linetype = 3) +
    geom_errorbar(aes(xmin = slope - tq * SE, xmax = slope + tq * SE), width = 0.2, colour = C_BAR) + geom_point(colour = C_BAR, size = 2) +
    labs(x = "Change in mean FL per fishing season (cm, 95% CI clustered by vessel)", y = NULL,
         title = "(b) Season trend with and without vessel") + theme_yft
  a + b + patchwork::plot_layout(widths = c(1, 1.25))
})

save_figs()
