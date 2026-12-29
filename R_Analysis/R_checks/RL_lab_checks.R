# =====================================================================================================
# RL_lab_checks.R  -  checks the laboratory scripts L02, L03 and L04 from the cleaned lab table (L01_lab_clean.csv)
#
#   L02  SFL from CFL and CFL from SFL regressions (the conversion used in the whole observer analysis),
#        paired t-test, Bland-Altman limits of agreement
#   L03  length-weight relationship on log10 scale, |externally studentised residual| > 3 removed and refitted,
#        t-test of b = 3, Theil-Sen check; on straight and on curved fork length
#   L04  sex ratio (chi-square and exact binomial against 1:1), L50 by logistic regression (glm)
# =====================================================================================================
source("R00_setup.R")
start_script("RL", "Laboratory analysis (Python scripts L02-L04)")
lab_clean <- if (!is.null(CFG$LAB$CLEAN_FILE) && file.exists(CFG$LAB$CLEAN_FILE)) CFG$LAB$CLEAN_FILE else LAB_CLEAN
lab_tab <- if (!is.null(CFG$LAB$TAB_DIR) && dir.exists(CFG$LAB$TAB_DIR)) CFG$LAB$TAB_DIR else LAB_TAB
OUTL <- if (!is.null(CFG$LAB$OUTLIER_STUDENT_RESID)) CFG$LAB$OUTLIER_STUDENT_RESID else 3
MIN_L50 <- if (!is.null(CFG$LAB$MIN_MATURE_FOR_L50)) CFG$LAB$MIN_MATURE_FOR_L50 else 10
if (!file.exists(lab_clean)) stop(lab_clean, " not found - run lab script L01 first.")
lab <- utils::read.csv(lab_clean, stringsAsFactors = FALSE)
for (c_ in c("sfl", "cfl", "tw", "mature")) lab[[c_]] <- suppressWarnings(as.numeric(lab[[c_]]))
cat(sprintf("Lab data: %d yellowfin\n", nrow(lab)))

step("L02 length conversion", {
  REG <- read_py_xlsx("L02_lab_morphometrics.xlsx", "Regressions", lab_tab)
  DIF <- read_py_xlsx("L02_lab_morphometrics.xlsx", "CFL_minus_SFL", lab_tab)
  flag <- if ("flag_cfl_sfl" %in% names(lab)) as_flag(lab$flag_cfl_sfl) else rep(FALSE, nrow(lab))
  d <- lab[!is.na(lab$sfl) & !is.na(lab$cfl) & !flag, ]
  for (spec in list(list("SFL from CFL", sfl ~ cfl), list("CFL from SFL", cfl ~ sfl))) {
    f <- stats::lm(spec[[2]], data = d); s <- summary(f)
    save_model(f, paste0("RL_L02_", gsub(" ", "_", spec[[1]])))
    i <- row_starting(REG, "Relationship", spec[[1]])
    g <- function(col) if (is.na(i)) NA else REG[[col]][i]
    chk("L02 regressions", paste(spec[[1]], "| n"), g("n"), nrow(d))
    chk("L02 regressions", paste(spec[[1]], "| a"), g("a"), coef(f)[[1]], rel = 1e-7)
    chk("L02 regressions", paste(spec[[1]], "| b"), g("b"), coef(f)[[2]], rel = 1e-7)
    chk("L02 regressions", paste(spec[[1]], "| r2"), g("r2"), s$r.squared, rel = 1e-7)
    chk("L02 regressions", paste(spec[[1]], "| residual SD"), g("residual_SD"), s$sigma, rel = 1e-7)
    if (spec[[1]] == "SFL from CFL") {
      chk("L02 regressions", "SFL from CFL | a, as used in cbop_config.py (3 decimals)", CFG$SFL_FROM_CFL[1], coef(f)[[1]], digits = 3)
      chk("L02 regressions", "SFL from CFL | b, as used in cbop_config.py (4 decimals)", CFG$SFL_FROM_CFL[2], coef(f)[[2]], digits = 4)
    }
  }
  fc <- stats::lm(sfl ~ cfl, data = d)
  p <- ggplot(d, aes(cfl, sfl)) + geom_point(size = 0.8, alpha = 0.4, colour = "#1b9e77") +
    geom_abline(intercept = 0, slope = 1, linetype = 3) +
    geom_abline(intercept = coef(fc)[[1]], slope = coef(fc)[[2]], colour = "#0b0b0b") +
    annotate("text", x = min(d$cfl), y = max(d$sfl), hjust = 0, vjust = 1, size = 3,
             label = sprintf("SFL = %.3f + %.4f CFL\nn = %d, r2 = %.3f", coef(fc)[[1]], coef(fc)[[2]], nrow(d), summary(fc)$r.squared)) +
    labs(x = "Curved fork length, CFL (cm)", y = "Straight fork length, SFL (cm)", title = "Lab length conversion (R); dotted = 1:1",
         subtitle = sprintf("Fitted on %.0f-%.0f cm CFL: observer lengths above this range are extrapolated", min(d$cfl), max(d$cfl))) +
    theme_yft + theme(plot.subtitle = element_text(size = 8))
  save_fig(p, "RL_F01_SFL_from_CFL", width = 5.5, height = 5)
  diff <- d$cfl - d$sfl; pt_ <- stats::t.test(d$cfl, d$sfl, paired = TRUE)
  dv <- function(pattern) {                       # find the statistic by a plain-ASCII pattern
    if (is.null(DIF)) return(NA)
    i <- grep(pattern, DIF$Statistic, ignore.case = TRUE)
    if (length(i)) suppressWarnings(as.numeric(DIF$Value[i[1]])) else NA
  }
  chk("L02 CFL - SFL", "mean difference (cm)", dv("^Mean CFL"), mean(diff), rel = 1e-7)
  chk("L02 CFL - SFL", "SD of difference (cm)", dv("^SD of difference"), sd(diff), rel = 1e-7)
  chk("L02 CFL - SFL", "Bland-Altman lower limit", dv("^Bland.*lower"), mean(diff) - 1.96 * sd(diff), rel = 1e-7)
  chk("L02 CFL - SFL", "Bland-Altman upper limit", dv("^Bland.*upper"), mean(diff) + 1.96 * sd(diff), rel = 1e-7)
  chk("L02 CFL - SFL", "paired t", dv("^Paired t$"), pt_$statistic, rel = 1e-7)
})

theil_sen <- function(x, y) {
  o <- order(x); x <- x[o]; y <- y[o]; n <- length(x)
  sl <- vector("list", n - 1)
  for (i in seq_len(n - 1)) { dx <- x[(i + 1):n] - x[i]; sl[[i]] <- ((y[(i + 1):n] - y[i]) / dx)[dx > 0] }
  stats::median(unlist(sl, use.names = FALSE))
}
lwr_fit <- function(L, W) {
  ok <- is.finite(L) & is.finite(W) & L > 0 & W > 0
  x <- log10(L[ok]); y <- log10(W[ok])
  keep <- rep(TRUE, length(x))
  if (length(x) >= 5) keep <- abs(stats::rstudent(stats::lm(y ~ x))) <= OUTL     # externally studentised, as lab_tools
  f <- stats::lm(y[keep] ~ x[keep]); s <- summary(f)
  b <- coef(f)[[2]]; se <- s$coefficients[2, 2]
  list(n_used = sum(keep), n_removed = sum(!keep), a_kg = 10^coef(f)[[1]], b = b, r2 = s$r.squared, se_b = se,
       L_min = 10^min(x[keep]), L_max = 10^max(x[keep]),
       p_b3 = 2 * stats::pt(abs((b - 3) / se), f$df.residual, lower.tail = FALSE), ts_b = theil_sen(x[keep], y[keep]))
}

step("L03 length-weight relationship", {
  LWR <- read_py_xlsx("L03_lab_length_weight.xlsx", "LWR", lab_tab)
  Lc <- if (!is.null(CFG$LAB$LENGTH_FOR_LWR)) CFG$LAB$LENGTH_FOR_LWR else "sfl"
  d <- lab[!is.na(lab[[Lc]]) & !is.na(lab$tw), ]
  fits <- list(list(sprintf("All fish (%s)", toupper(Lc)), d[[Lc]], d$tw))
  dc <- d[!is.na(d$cfl), ]
  if (nrow(dc) >= 5) fits[[2]] <- list("All fish (CFL)", dc$cfl, dc$tw)
  for (ft in fits) {
    r <- lwr_fit(ft[[2]], ft[[3]])
    i <- if (is.null(LWR)) NA else match(ft[[1]], LWR$Group)
    g <- function(col) if (is.na(i)) NA else LWR[[col]][i]
    chk("L03 LWR", paste(ft[[1]], "| n used"), g("n_used"), r$n_used)
    chk("L03 LWR", paste(ft[[1]], "| outliers removed"), g("n_outliers_removed"), r$n_removed)
    chk("L03 LWR", paste(ft[[1]], "| a (kg)"), g("a_kg"), r$a_kg, rel = 1e-6)
    chk("L03 LWR", paste(ft[[1]], "| b"), g("b"), r$b, rel = 1e-7)
    chk("L03 LWR", paste(ft[[1]], "| r2"), g("r2"), r$r2, rel = 1e-7)
    chk("L03 LWR", paste(ft[[1]], "| p (b = 3)"), g("p_(b=3)"), r$p_b3, tol = 1e-9, rel = 1e-5)
    chk("L03 LWR", paste(ft[[1]], "| Theil-Sen b"), g("TheilSen_b"), r$ts_b, rel = 1e-7)
  }
})

step("L04 sex ratio", {
  SR <- read_py_xlsx("L04_lab_reproduction.xlsx", "Sex_ratio", lab_tab)
  nf <- sum(lab$sex_code %in% "F"); nm <- sum(lab$sex_code %in% "M")
  cs <- stats::chisq.test(c(nf, nm)); bt <- stats::binom.test(nf, nf + nm, 0.5)
  i <- if (is.null(SR)) NA else match("All fish", SR$Group)
  g <- function(col) if (is.na(i)) NA else SR[[col]][i]
  chk("L04 sex ratio", "females", g("n_F"), nf)
  chk("L04 sex ratio", "males", g("n_M"), nm)
  chk("L04 sex ratio", "chi-square", g("chi2"), cs$statistic, rel = 1e-7)
  chk("L04 sex ratio", "p (chi-square)", g("p_chi2"), cs$p.value, tol = 1e-9, rel = 1e-5)
  chk("L04 sex ratio", "p (exact binomial)", g("p_binomial"), bt$p.value, tol = 1e-9, rel = 1e-5)
})

step("L04 L50 (logistic regression)", {
  L50T <- read_py_xlsx("L04_lab_reproduction.xlsx", "L50", lab_tab)
  m <- lab[!is.na(lab$mature) & !is.na(lab$sfl), ]
  for (grp in list(list("Females", "F"), list("Both sexes", c("F", "M", "U")))) {
    sub <- m[m$sex_code %in% grp[[2]], ]
    nmat <- sum(sub$mature == 1); nimm <- sum(sub$mature == 0)
    i <- if (is.null(L50T)) NA else match(grp[[1]], L50T$Group)
    g <- function(col) if (is.na(i) || !(col %in% names(L50T))) NA else L50T[[col]][i]
    chk("L04 L50", paste(grp[[1]], "| n"), g("n"), nrow(sub))
    chk("L04 L50", paste(grp[[1]], "| mature"), g("n_mature"), nmat)
    if (nmat >= MIN_L50 && nimm >= MIN_L50) {
      f <- stats::glm(mature ~ sfl, family = stats::binomial, data = sub)
      cf <- coef(f)
      save_model(f, paste0("RL_L04_L50_logistic_", gsub(" ", "_", grp[[1]])),
                 extra = sprintf("L50 = %.1f cm SFL (indicative only: sampling targeted small fish)", -cf[[1]] / cf[[2]]))
      og <- data.frame(sfl = seq(min(sub$sfl), max(sub$sfl), length.out = 200))
      og$p <- stats::predict(f, og, type = "response")
      cls <- floor(sub$sfl / 5) * 5 + 2.5
      obs_ <- data.frame(sfl = sort(unique(cls)), p = as.numeric(tapply(sub$mature, cls, mean)), n = as.numeric(table(cls)))
      # 5 Dec 2026 review: the lab fish stop near 97 cm, so the fitted L50 sits at (or beyond) the edge of the data.
      # Same rule as Python L04: fewer than 20 fish at or above L50, or L50 outside the sampled range -> not estimable.
      L50_fit <- -cf[[1]] / cf[[2]]
      n_above <- sum(sub$sfl >= L50_fit)
      estimable <- L50_fit > min(sub$sfl) && L50_fit < max(sub$sfl) && n_above >= 20
      mstage <- if (!is.null(CFG$LAB$MATURE_MIN_STAGE)) CFG$LAB$MATURE_MIN_STAGE else 3
      ttl <- if (estimable) sprintf("Maturity ogive, %s: L50 = %.1f cm SFL (indicative, R)", tolower(grp[[1]]), L50_fit) else
        sprintf("Maturity ogive, %s: L50 not estimable from the lab sample (R)", tolower(grp[[1]]))
      sub_ <- sprintf("Mature = macroscopic stage >= %d. Largest fish %.0f cm; %d fish >= fitted %.1f cm.\nDashed: %s",
                      mstage, max(sub$sfl), n_above, L50_fit, L50_LABEL)
      p <- ggplot(og, aes(sfl, p)) + geom_line(colour = "#1b9e77", linewidth = 0.9) +
        geom_point(data = obs_, aes(size = n), shape = 21, fill = "white") +
        geom_hline(yintercept = 0.5, linetype = 3) +
        geom_vline(xintercept = L50, linetype = 2, colour = "grey35") +
        scale_y_continuous(limits = c(0, 1)) +
        scale_x_continuous(limits = c(min(sub$sfl), max(L50 + 3, max(sub$sfl)))) +
        labs(x = "Straight fork length (cm)", y = "Proportion mature", size = "fish per 5 cm class",
             title = ttl, subtitle = sub_) + theme_yft +
        theme(plot.subtitle = element_text(size = 8))
      save_fig(p, paste0("RL_F02_maturity_ogive_", gsub(" ", "_", grp[[1]])), width = 6, height = 4.2)
      chk("L04 L50", paste(grp[[1]], "| L50 (cm SFL)"), g("L50_cm"), -cf[[1]] / cf[[2]], rel = 1e-4,
          note = "maximum likelihood: glm (R) vs BFGS (Python)")
      chk("L04 L50", paste(grp[[1]], "| slope"), g("slope"), cf[[2]], rel = 1e-3)
    }
  }
})

step("L01 cleaned lab data (KEY sheet)", {
  KEY <- read_py_xlsx("L01_lab_QC.xlsx", "KEY", lab_tab)
  kv <- function(item) { if (is.null(KEY)) return(NA); i <- match(item, KEY$Item); if (is.na(i)) NA else suppressWarnings(as.numeric(KEY$Value[i])) }
  chk("L01 lab data", "yellowfin after cleaning", kv("Yellowfin fish after cleaning"), nrow(lab))
  chk("L01 lab data", "sampling days", kv("Sampling days"), n_distinct(lab$date))
  chk("L01 lab data", "months sampled", kv("Months sampled"), n_distinct(lab$year_month))
  chk("L01 lab data", "SFL median (cm)", kv("SFL median (cm)"), stats::median(lab$sfl, na.rm = TRUE), digits = 1)
  if ("flag_weight_for_length" %in% names(lab))
    chk("L01 lab data", "weights flagged as implausible for length", kv("Weight flagged as implausible for length"),
        sum(as_flag(lab$flag_weight_for_length)))
})

step("lab values typed into cbop_config.py are the current lab results", {
  d <- lab[!is.na(lab$sfl) & !is.na(lab$tw), ]
  fs <- lwr_fit(d$sfl, d$tw); dc <- d[!is.na(d$cfl), ]; fc <- lwr_fit(dc$cfl, dc$tw)
  chk("config vs lab", "LAB_LWR_SFL b (3 decimals)", CFG$LAB_LWR_SFL$b, fs$b, digits = 3)
  chk("config vs lab", "LAB_LWR_SFL a (kg, 4 significant digits)", CFG$LAB_LWR_SFL$a_kg, fs$a_kg, tol = 0, rel = 5e-4)
  chk("config vs lab", "LAB_LWR_CFL b (3 decimals)", CFG$LAB_LWR_CFL$b, fc$b, digits = 3)
  chk("config vs lab", "LAB_LWR_CFL a (kg, 4 significant digits)", CFG$LAB_LWR_CFL$a_kg, fc$a_kg, tol = 0, rel = 5e-4)
})

step("L05 lab LWR vs observer weights and observer b", {
  RT <- read_py_xlsx("L05_lab_vs_observer.xlsx", "Observer_weight_ratio", lab_tab)
  BZ <- read_py_xlsx("L05_lab_vs_observer.xlsx", "Lab_vs_observer_b", lab_tab)
  d <- lab[!is.na(lab$sfl) & !is.na(lab$tw), ]
  fs <- lwr_fit(d$sfl, d$tw); dc <- d[!is.na(d$cfl), ]; fc <- lwr_fit(dc$cfl, dc$tw)
  W02 <- read_py("W02_length_weight_relationship")
  i <- row_starting(W02, "model", "single-fish records (log-log")
  if (!is.na(i)) {
    se_o <- (W02$b_95CI_high[i] - W02$b_95CI_low[i]) / (2 * 1.96)
    z <- (fs$b - W02$b[i]) / sqrt(fs$se_b^2 + se_o^2)
    chk("L05 lab b vs observer b", "z", if (is.null(BZ)) NA else BZ$z[1], z, rel = 1e-5, tol = 1e-6)
  }
  rec <- load_observer()$rec
  Lm <- as.matrix(rec[, c("Length_1_cm", "Length_2_cm", "Length_3_cm")])
  Lm[!is.na(Lm) & !(Lm >= CFG$FL_MIN_RECORDED & Lm <= round(fl_to_recorded_cfl(CFG$IOTC_YFT_SFL_MAX), 1))] <- NA      # recorded (curved) lengths, OBS_LEN_RANGE (20-255.4 cm = IOTC 239 cm FL)
  nm_ <- rowSums(!is.na(Lm))
  ok <- !is.na(rec$TN_Count) & rec$TN_Count >= 1 & !is.na(rec$TW_kg) & rec$TW_kg > 0 & nm_ >= 1
  Lm <- Lm[ok, , drop = FALSE]; tn <- rec$TN_Count[ok]; tw <- rec$TW_kg[ok]; nm_ <- nm_[ok]
  # (5 Dec 2026) PRIMARY = lab LWR on straight FL, observer recorded lengths converted to FL with the lab conversion
  # (lab L02 regression, as L05); the lab LWR on CFL applied to the recorded lengths is kept as a check.
  flag <- if ("flag_cfl_sfl" %in% names(lab)) as_flag(lab$flag_cfl_sfl) else rep(FALSE, nrow(lab))
  dcv <- lab[!is.na(lab$sfl) & !is.na(lab$cfl) & !flag, ]
  cv <- coef(stats::lm(sfl ~ cfl, data = dcv))
  Lfl <- cv[[1]] + cv[[2]] * Lm
  scen <- list(list("Lab LWR on FL, observer lengths converted to FL (PRIMARY)", Lfl, fs, "L05 observer weights (PRIMARY)"),
               list("Lab LWR on CFL, observer recorded (curved) lengths", Lm, fc, "L05 observer weights (CFL check)"))
  for (sc in scen) {
    LL <- sc[[2]]; f_ <- sc[[3]]
    ratio <- tw / (tn * rowMeans(f_$a_kg * LL^f_$b, na.rm = TRUE))
    within <- apply(is.na(LL) | (LL >= f_$L_min & LL <= f_$L_max), 1, all) & nm_ == tn
    for (sb in list(list("All records", rep(TRUE, length(tn))), list("Fully measured, all fish inside lab length range", within))) {
      for (cl in list(list("All", tn >= 1), list("1", tn == 1))) {
        m <- sb[[2]] & cl[[2]]
        j <- if (is.null(RT)) integer(0) else which(RT$LWR == sc[[1]] & RT$Subset == sb[[1]] & as.character(RT$`TN_Count class`) == cl[[1]])
        chk(sc[[4]], paste(sb[[1]], "| TN_Count", cl[[1]], "| records"), if (length(j)) RT$`n records`[j[1]] else NA, sum(m))
        chk(sc[[4]], paste(sb[[1]], "| TN_Count", cl[[1]], "| median recorded / predicted"),
            if (length(j)) RT$`median ratio`[j[1]] else NA, stats::median(ratio[m]), rel = 1e-6, tol = 1e-9)
      }
    }
  }
})

save_checks()
