# =====================================================================================================
# R03_fishing_methods.R  -  checks Python script 03 (do fishing methods catch different sizes?)
#
#   M01 fish measured per method;  M02 length statistics per method
#   M03 Mann-Whitney (two methods) or Kruskal-Wallis + pairwise Mann-Whitney (Bonferroni), KS for the two main
#       methods, chi-square of method mix against fishing season;  M00 decision rule (pool or report by method)
#   Methods with >= 100 measured fish are tested, as in script 03.
# =====================================================================================================
source("R00_setup.R")
start_script("R03", "Fishing-method check (Python script 03)")
obs <- load_observer(); lng <- obs$lng
meth <- trimws(as.character(lng$Fishing_Method))
meth[is.na(meth) | meth %in% c("", "nan", "None")] <- "(blank)"
lng$method <- meth
MIN_N <- 100
cnt <- sort(table(lng$method), decreasing = TRUE)
main_m <- names(cnt)[cnt >= MIN_N]
cat("  measured fish by method:", paste(names(cnt), cnt, sep = " = ", collapse = "; "), "\n")

step("M01 / M02 fish and length by method", {
  M01 <- read_py("M01_fish_measured_by_method_and_season"); M02 <- read_py("M02_length_by_method")
  for (m in names(cnt)) {
    chk("M01 fish per method", m, pyv(M01, "Total", row = m), cnt[[m]])
    x <- lng$FL_cm[lng$method == m]
    q <- stats::quantile(x, c(0.05, 0.5, 0.95), type = 7)
    r <- c(n = length(x), mean = mean(x), median = unname(q[2]), P5 = unname(q[1]), P95 = unname(q[3]), min = min(x), max = max(x))
    for (nm in names(r)) chk("M02 length by method", paste(m, nm), pyv(M02, nm, row = m), r[[nm]], digits = 1)
  }
})

step("M03 method tests and M00 decision", {
  M03 <- read_py("M03_method_tests"); M00 <- read_py("M00_fishing_method_recommendation")
  m03 <- function(test_prefix, col) {
    if (is.null(M03)) return(NA)
    i <- which(startsWith(M03$test, test_prefix)); if (length(i)) M03[[col]][i[1]] else NA
  }
  if (length(main_m) < 2) {
    chk("M03 method tests", "methods with >= 100 measured fish", NA, length(main_m), kind = "info",
        note = "only one main fishing method: no tests in Python either; pooled analysis is effectively one method")
    if (!is.null(M00)) chk("M00 decision", "sizes differ (Python TRUE = 1)", as.numeric(as_flag(M00$sizes_differ[1])), 0)
  } else {
    sub <- lng[lng$method %in% main_m, ]
    if (length(main_m) == 2) {
      mw <- stats::wilcox.test(sub$FL_cm[sub$method == main_m[1]], sub$FL_cm[sub$method == main_m[2]], exact = FALSE, correct = TRUE)
      chk("M03 method tests", "Mann-Whitney U", m03("Mann-Whitney U", "statistic"), mw$statistic, digits = 5, rel = 1e-6)
      chk("M03 method tests", "Mann-Whitney p", m03("Mann-Whitney U", "p"), mw$p.value, digits = 5)
      p_first <- mw$p.value
    } else {
      kw <- stats::kruskal.test(sub$FL_cm, factor(sub$method))
      chk("M03 method tests", "Kruskal-Wallis H", m03("Kruskal-Wallis", "statistic"), kw$statistic, digits = 5, rel = 1e-6)
      chk("M03 method tests", "Kruskal-Wallis p", m03("Kruskal-Wallis", "p"), kw$p.value, digits = 5)
      p_first <- kw$p.value
    }
    ks <- suppressWarnings(stats::ks.test(sub$FL_cm[sub$method == main_m[1]], sub$FL_cm[sub$method == main_m[2]]))
    chk("M03 method tests", "KS D (two main methods)", m03("Kolmogorov-Smirnov", "statistic"), ks$statistic, digits = 5)
    ct <- table(sub$method, sub$fishing_season)
    cs <- suppressWarnings(stats::chisq.test(ct, correct = TRUE))     # = scipy chi2_contingency (Yates only for 2x2)
    chk("M03 method tests", "chi-square, method mix vs season", m03("Chi-square", "statistic"), cs$statistic, digits = 5, rel = 1e-6)
    chk("M03 method tests", "chi-square p", m03("Chi-square", "p"), cs$p.value, digits = 5)
    med <- tapply(sub$FL_cm, sub$method, median)
    differ <- p_first < ALPHA && (max(med) - min(med)) >= BIN
    if (!is.null(M00)) chk("M00 decision", "sizes differ (TRUE = 1): report by method?", as.numeric(as_flag(M00$sizes_differ[1])),
                           as.numeric(differ), note = sprintf("medians differ by %.1f cm", max(med) - min(med)))
  }
})

save_checks()
