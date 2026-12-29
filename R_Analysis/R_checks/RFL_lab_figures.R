# =====================================================================================================
# RFL_lab_figures.R  -  R versions of the laboratory figures (Python scripts L01-L05)
#   L01_F01, L01_F02, L02_F01-F03, L03_F01-F04, L04_F01-F06, L05_F01, L05_F01b, L05_F02, L05_F03
#   (L06 draws no figure.)  Saved in Output_R/figures with the Python names.
# =====================================================================================================
source("RF_setup.R")
start_figs("RFL", "Laboratory figures (L01-L05)")
lab_clean <- if (!is.null(CFG$LAB$CLEAN_FILE) && file.exists(CFG$LAB$CLEAN_FILE)) CFG$LAB$CLEAN_FILE else LAB_CLEAN
lab <- utils::read.csv(lab_clean, stringsAsFactors = FALSE)
for (c_ in intersect(c("sfl", "cfl", "tw", "girth", "height", "girth_ratio", "height_ratio", "mature", "mat", "gsi", "gonad_len_index"), names(lab)))
  lab[[c_]] <- suppressWarnings(as.numeric(lab[[c_]]))
lab$sex3 <- ifelse(lab$sex_code %in% c("F", "M"), ifelse(lab$sex_code == "F", "female", "male"), "unsexed")
SEXCOL <- c(female = "#d6604d", male = "#4393c3", unsexed = "#bababa")
ym_levels <- sort(unique(na.omit(lab$year_month)))
lab$ym <- factor(lab$year_month, levels = ym_levels)
rot <- theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
FL <- function(name, expr, w = 8, h = 4) fig(name, expr, kind = "lab", w = w, h = h)

lwr <- function(L, W) {                    # log10 fit, |externally studentised residual| > 3 removed (as lab_tools)
  ok <- is.finite(L) & is.finite(W) & L > 0 & W > 0; x <- log10(L[ok]); y <- log10(W[ok])
  keep <- if (length(x) >= 5) abs(stats::rstudent(stats::lm(y ~ x))) <= 3 else rep(TRUE, length(x))
  f <- stats::lm(y[keep] ~ x[keep]); used <- rep(FALSE, length(L)); used[which(ok)[keep]] <- TRUE
  list(a = 10^coef(f)[[1]], b = coef(f)[[2]], used = used, Lmin = min(10^x[keep]), Lmax = max(10^x[keep]))
}
fs <- lwr(lab$sfl, lab$tw); fc <- lwr(lab$cfl, lab$tw)

FL("L01_F01_samples_per_month", ggplot(lab[!is.na(lab$ym), ], aes(ym, fill = sex3)) + geom_bar(width = 0.8) +
     scale_fill_manual(values = SEXCOL, name = NULL) + labs(x = NULL, y = "Fish sampled", title = "Lab samples per month, by sex (R)") + theme_yft + rot)
FL("L01_F02_length_range", ggplot(lab[!is.na(lab$ym) & !is.na(lab$sfl), ], aes(ym, sfl)) + geom_boxplot(fill = "#d9efe6", outlier.size = 0.5) +
     labs(x = NULL, y = "Straight fork length (cm)", title = "Length range of lab fish by month (targeted small fish - not a length frequency) (R)") + theme_yft + rot)

FL("L02_F01_SFL_CFL", w = 11, h = 4.5, {
  d <- lab[is.finite(lab$sfl) & is.finite(lab$cfl), ]; if ("flag_cfl_sfl" %in% names(d)) d <- d[!as_flag(d$flag_cfl_sfl), ]
  f <- stats::lm(cfl ~ sfl, d); df <- d$cfl - d$sfl; m <- mean(df); s <- sd(df)
  a <- ggplot(d, aes(sfl, cfl)) + geom_point(size = 1, alpha = 0.6, colour = "#7fa7d9") + geom_smooth(method = "lm", formula = y ~ x, colour = "black", linewidth = 0.7) +
    geom_abline(slope = 1, intercept = 0, linetype = 3, colour = "#e07b7b") +
    labs(x = "Straight fork length, SFL (cm)", y = "Curved fork length, CFL (cm)", title = sprintf("CFL = %.3f + %.4f SFL (R)", coef(f)[1], coef(f)[2])) + theme_yft
  b <- ggplot(data.frame(mn = (d$cfl + d$sfl) / 2, df = df), aes(mn, df)) + geom_point(size = 1, alpha = 0.6, colour = "#7fa7d9") +
    geom_hline(yintercept = c(m, m - 1.96 * s, m + 1.96 * s), linetype = c(1, 2, 2)) +
    labs(x = "Mean of SFL and CFL (cm)", y = "CFL - SFL (cm)", title = sprintf("Bland-Altman: mean difference %.2f cm, limits %.2f to %.2f", m, m - 1.96 * s, m + 1.96 * s)) + theme_yft
  a + b
})
FL("L02_F02_girth_height", w = 11, h = 4.5, {
  ps <- lapply(intersect(c("girth", "height"), names(lab)), function(v) {
    d <- lab[is.finite(lab$sfl) & is.finite(lab[[v]]), ]; fl <- paste0("flag_", v, "_ratio"); if (fl %in% names(d)) d <- d[!as_flag(d[[fl]]), ]
    ggplot(d, aes(sfl, .data[[v]])) + geom_point(size = 1, alpha = 0.6, colour = "#7fa7d9") + geom_smooth(method = "lm", formula = y ~ x, colour = "black", linewidth = 0.7) +
      labs(x = "Straight fork length, SFL (cm)", y = paste0(tools::toTitleCase(v), " (cm)"), title = paste(tools::toTitleCase(v), "vs SFL (R)")) + theme_yft
  })
  patchwork::wrap_plots(ps, nrow = 1)
})
FL("L02_F03_body_shape_by_month", w = 11, h = 4, {
  long <- rbind(data.frame(ym = lab$ym, v = lab$girth_ratio, var = "Girth / SFL"), data.frame(ym = lab$ym, v = lab$height_ratio, var = "Height / SFL"))
  ggplot(long[!is.na(long$ym) & is.finite(long$v), ], aes(ym, v)) + geom_boxplot(fill = "#d9efe6", outlier.size = 0.5) + facet_wrap(~var, scales = "free_y") +
    labs(x = NULL, y = NULL, title = "Body shape by month (R)") + theme_yft + rot
})

FL("L03_F01_LWR", w = 7, h = 4.5, {
  d <- lab[is.finite(lab$sfl) & is.finite(lab$tw), ]; d$used <- fs$used[is.finite(lab$sfl) & is.finite(lab$tw)]
  cv <- data.frame(sfl = seq(min(d$sfl), max(d$sfl), length.out = 200)); cv$tw <- fs$a * cv$sfl^fs$b
  ggplot(d, aes(sfl, tw)) + geom_point(aes(colour = ifelse(used, "used", "outlier (|studentised residual| > 3)")), size = 1.2, alpha = 0.7) +
    geom_line(data = cv, linewidth = 0.9) + scale_colour_manual(values = c("#1b9e77", "#e06666"), name = NULL) +
    labs(x = "Straight fork length (cm)", y = "Total weight (kg)", title = sprintf("Length-weight relationship of laboratory yellowfin: W = %.3g L^%.3f (R)", fs$a, fs$b)) + theme_yft
})
FL("L03_F02_LWR_by_sex", w = 6, h = 4.5, {
  d <- lab[is.finite(lab$sfl) & is.finite(lab$tw) & lab$sex3 != "unsexed", ]
  ggplot(d, aes(sfl, tw, colour = sex3)) + geom_point(size = 1, alpha = 0.6) +
    geom_smooth(method = "glm", formula = y ~ log(x), method.args = list(family = stats::gaussian(link = "log")), se = FALSE) +
    scale_colour_manual(values = SEXCOL, name = NULL) + labs(x = "Straight fork length (cm)", y = "Total weight (kg)", title = "Length-weight relationship by sex (R)") + theme_yft
})
cond <- lab[is.finite(lab$sfl) & is.finite(lab$tw) & fs$used & !is.na(lab$ym), ]
cond$Kn <- cond$tw / (fs$a * cond$sfl^fs$b); cond$fulton <- 100 * cond$tw * 1000 / cond$sfl^3
FL("L03_F03_Kn_by_month", ggplot(cond, aes(ym, Kn)) + geom_boxplot(fill = "#d9efe6", outlier.size = 0.5) + geom_hline(yintercept = 1, linetype = 2) +
     labs(x = NULL, y = "Relative condition Kn", title = "Relative condition Kn by month (lab yellowfin) (R)") + theme_yft + rot)
FL("L03_F04_FultonK_by_month", ggplot(cond, aes(ym, fulton)) + geom_boxplot(fill = "#d9efe6", outlier.size = 0.5) +
     labs(x = NULL, y = "Fulton K = 100 W(g) / L^3", title = "Fulton condition factor by month (lab yellowfin) (R)") + theme_yft + rot)

FL("L04_F01_sex_ratio_month", {
  d <- lab[lab$sex_code %in% c("F", "M") & !is.na(lab$ym), ]
  a <- do.call(rbind, lapply(split(d, d$ym, drop = TRUE), function(x) { b <- stats::binom.test(sum(x$sex_code == "F"), nrow(x))
    data.frame(ym = x$ym[1], p = mean(x$sex_code == "F"), lo = b$conf.int[1], hi = b$conf.int[2], n = nrow(x)) }))
  ggplot(a, aes(ym, p)) + geom_pointrange(aes(ymin = lo, ymax = hi), colour = SEXCOL[["female"]]) + geom_hline(yintercept = 0.5, linetype = 2) +
    geom_text(aes(y = -0.03, label = n), size = 2.5) + labs(x = NULL, y = "Proportion female (95% CI)", title = "Sex ratio by month (dashed line = 1:1) (R)") + theme_yft + rot
})
FL("L04_F02_maturity_month", {
  d <- lab[!is.na(lab$mat) & !is.na(lab$ym), ]; d$stage <- factor(if ("mat_label" %in% names(d)) paste(d$mat, d$mat_label) else d$mat)
  ggplot(d, aes(ym, fill = stage)) + geom_bar(position = "fill", width = 0.8) + scale_fill_brewer(palette = "YlGnBu", name = "Stage") +
    scale_y_continuous(labels = scales::percent) + labs(x = NULL, y = "Fish", title = "Macroscopic maturity stage by month (R)") + theme_yft + rot
})
for (v in list(c("gsi", "L04_F03_GSI_month", "GSI (%)"), c("gonad_len_index", "L04_F04_gonad_length_index_month", "Gonad length index (%)"))) {
  FL(v[2], {
    if (!(v[1] %in% names(lab)) || !any(is.finite(lab[[v[1]]]))) stop("no valid ", v[3], " values")
    d <- lab[is.finite(lab[[v[1]]]) & !is.na(lab$ym) & lab$sex3 != "unsexed", ]
    ggplot(d, aes(ym, .data[[v[1]]], fill = sex3)) + geom_boxplot(outlier.size = 0.4) + scale_fill_manual(values = SEXCOL, name = NULL) +
      labs(x = NULL, y = v[3], title = paste(v[3], "by month and sex (R)")) + theme_yft + rot
  })
}
FL("L04_F05_maturity_ogive", w = 6.5, h = 4.5, {
  d <- lab[!is.na(lab$mature) & is.finite(lab$sfl), ]
  f <- stats::glm(mature ~ sfl, binomial, d); l50 <- -coef(f)[1] / coef(f)[2]
  og <- data.frame(sfl = seq(min(d$sfl), max(d$sfl), length.out = 200)); og$p <- stats::predict(f, og, type = "response")
  cls <- floor(d$sfl / 5) * 5 + 2.5; ob <- data.frame(sfl = sort(unique(cls)), p = as.numeric(tapply(d$mature, cls, mean)), n = as.numeric(table(cls)))
  ggplot(og, aes(sfl, p)) + geom_line(colour = "#1b9e77", linewidth = 1) + geom_point(data = ob, aes(size = n), shape = 21, fill = "white") +
    geom_hline(yintercept = 0.5, linetype = 3) + geom_vline(xintercept = l50, linetype = 2) +
    labs(x = "Straight fork length (cm)", y = "Proportion mature", size = "fish per 5 cm",
         title = sprintf("Maturity ogive - indicative only (small-fish sampling): L50 = %.1f cm SFL (R)", l50)) + theme_yft
})
FL("L04_F06_age_of_lab_fish", w = 7, h = 4, {
  GR <- CFG$AGE_GROWTH_SFL; j <- match(CFG$AGE_GROWTH_MAIN, GR$name); if (is.na(j)) j <- 1
  t0 <- if (is.na(GR$t0[j])) 0 else GR$t0[j]
  d <- lab[is.finite(lab$sfl), ]; d$age <- t0 - log(1 - pmin(d$sfl, 0.995 * GR$Linf_sfl[j]) / GR$Linf_sfl[j]) / GR$K[j]
  d$mat_lab <- ifelse(is.na(d$mature), "maturity not recorded", ifelse(d$mature == 1, "mature", "immature"))
  ggplot(d, aes(age, fill = mat_lab)) + geom_histogram(binwidth = 0.25, boundary = 0, colour = "white") +
    scale_fill_manual(values = c(immature = C_JUV, mature = C_MAT, `maturity not recorded` = "#d9d9d9"), name = NULL) +
    labs(x = sprintf("Age from length (years, %s growth)", CFG$AGE_GROWTH_MAIN), y = "Fish", title = "Age of laboratory yellowfin from length (otoliths not read) (R)") + theme_yft
})

lit <- CFG$LAB$LIT_LWR
lwr_curves <- function(Lr, in_range = FALSE) {
  L <- seq(Lr[1], Lr[2], length.out = 200)
  d <- data.frame(L = L, W = fs$a * L^fs$b, source = sprintf("this study, laboratory (SFL): b = %.2f", fs$b))
  if (!is.null(lit)) for (i in seq_len(nrow(lit))) {
    Li <- L; if (in_range && is.finite(lit$L_min[i])) Li <- L[L >= lit$L_min[i] & L <= lit$L_max[i]]
    if (length(Li)) d <- rbind(d, data.frame(L = Li, W = lit$a_kg[i] * Li^lit$b[i], source = sprintf("%s: b = %.2f", lit$name[i], lit$b[i])))
  }
  ggplot(d, aes(L, W, colour = source, linewidth = startsWith(source, "this study"))) + geom_line() +
    scale_linewidth_manual(values = c(`TRUE` = 1.3, `FALSE` = 0.7), guide = "none") +
    labs(x = "Fork length (cm)", y = "Weight (kg)", colour = NULL) + theme_yft + guides(colour = guide_legend(ncol = 1))
}
FL("L05_F01_LWR_vs_published", w = 8, h = 5, lwr_curves(c(30, 180)) + labs(title = "Laboratory length-weight relationship and published relationships (R)"))
FL("L05_F01b_LWR_vs_published_lab_range", w = 8, h = 5, lwr_curves(c(fs$Lmin, fs$Lmax), TRUE) +
     labs(title = "Within the laboratory length range only (R)"))
FL("L05_F02_b_comparison", w = 7, h = 4, {
  W02 <- read_tab("W02_length_weight_relationship")
  d <- data.frame(source = sprintf("this study, laboratory (n = %d)", sum(fs$used)), b = fs$b, grp = "laboratory")
  if (!is.null(W02)) d <- rbind(d, data.frame(source = "this study, observer single-fish records", b = as.numeric(W02$b[1]), grp = "observer"))
  if (!is.null(lit)) d <- rbind(d, data.frame(source = lit$name, b = lit$b, grp = "published"))
  ggplot(d, aes(b, stats::reorder(source, b), colour = grp)) + geom_vline(xintercept = 3, linetype = 3) + geom_point(size = 3) +
    scale_colour_manual(values = c(laboratory = "#1b9e77", observer = C_ACC, published = "#8a8984"), name = NULL) +
    labs(x = "Length-weight exponent b", y = NULL, title = "Length-weight exponent b: laboratory sampling, observer data and published studies (R)") + theme_yft
})
FL("L05_F03_observer_weight_ratio", w = 8, h = 4.5, {
  Lm <- as.matrix(rec[, c("Length_1_cm", "Length_2_cm", "Length_3_cm")]); Lm[!is.na(Lm) & !(Lm >= CFG$FL_MIN_RECORDED & Lm <= round(fl_to_recorded_cfl(CFG$IOTC_YFT_SFL_MAX), 1))] <- NA
  Lm <- recorded_cfl_to_fl(Lm)                                       # observer lengths converted to FL (as L05 PRIMARY)
  ok <- !is.na(rec$TN_Count) & rec$TN_Count >= 1 & !is.na(rec$TW_kg) & rec$TW_kg > 0 & rowSums(!is.na(Lm)) >= 1
  r <- rec$TW_kg[ok] / (rec$TN_Count[ok] * rowMeans(fs$a * Lm[ok, , drop = FALSE]^fs$b, na.rm = TRUE))
  cls <- cut(rec$TN_Count[ok], c(0, 1, 3, 10, 30, Inf), labels = c("1", "2-3", "4-10", "11-30", ">30"))
  ggplot(data.frame(cls, r), aes(cls, r)) + geom_boxplot(fill = "#fde0c5", outlier.size = 0.4) + geom_hline(yintercept = 1, linetype = 2) +
    scale_y_log10() + labs(x = "Fish in the catch record (TN_Count)", y = "Recorded / predicted weight (log scale)",
                           title = sprintf("Observer recorded weights vs predicted weights (lab LWR on FL; median %.2f) (R)", stats::median(r))) + theme_yft
})

save_figs()
