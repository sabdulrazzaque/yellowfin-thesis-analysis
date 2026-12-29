# =====================================================================================================
# R07b_age_composition.R  -  checks Python script 07b (age of each fish by cohort slicing, catch-at-age)
#
#   age = t0 - ln(1 - L / Linf) / K   on fork length (FL; the observer lengths are FL since 5 Dec 2026);
#   lengths at or above 0.995 Linf get the age of 0.995 Linf; age classes 0, 1, 2, 3, 4+.
#   Compared with table A02 for every growth curve, catch-weighted (MAIN), unweighted and capped weights.
# =====================================================================================================
source("R00_setup.R")
start_script("R07b", "Age composition by cohort slicing (Python script 07b)")
obs <- load_observer(); lng <- obs$lng
lng <- lng[is.finite(lng$FL_cm), ]
sfl <- lng$FL_cm                                 # fork length, as the growth curves
A02 <- read_py("A02_catch_at_age_overall")
AP <- CFG$AGE_PLUS
AGE_LABELS <- c(as.character(0:(AP - 1)), paste0(AP, "+"))

age_of <- function(L, Linf, K, t0) t0 - log(1 - pmin(L, 0.995 * Linf) / Linf) / K
age_class <- function(a) AGE_LABELS[pmin(pmax(floor(a), 0), AP) + 1]

step("A02 catch-at-age, all growth curves", {
  gr <- CFG$AGE_GROWTH_SFL
  out <- list()
  for (j in seq_len(nrow(gr))) {
    t0 <- gr$t0[j]
    if (is.null(t0) || is.na(t0)) t0 <- -10^(-0.3922 - 0.2752 * log10(gr$Linf_sfl[j]) - 1.038 * log10(gr$K[j]))   # Pauly 1979
    a <- age_of(sfl, gr$Linf_sfl[j], gr$K[j], t0)
    cls <- age_class(a)
    wsets <- list(list(paste(CFG$WEIGHT_LABEL, "(MAIN)"), lng$w_main),
                  list(CFG$OTHER_LABEL, if (identical(CFG$WEIGHTING_MAIN, "catch")) rep(1, nrow(lng)) else lng$w_catch),
                  list("capped raising factors", lng$w_catch_capped))
    for (ws in wsets) {
      w <- ws[[2]]
      r <- c(setNames(vapply(AGE_LABELS, function(l) 100 * sum(w[cls == l]) / sum(w), 0), paste("age", AGE_LABELS)),
             `mean age` = wmean(a, w), `median age` = wquantile(a, w, 0.5))
      i <- if (is.null(A02)) integer(0) else which(A02$`growth curve` == gr$name[j] & A02$weighting == ws[[1]])
      main_curve <- gr$name[j] == CFG$AGE_GROWTH_MAIN
      for (nm in names(r)) {
        chk(if (main_curve) "A02 main growth curve" else "A02 other growth curves",
            paste(gr$name[j], "|", ws[[1]], "|", nm), if (length(i)) A02[[nm]][i[1]] else NA, r[[nm]], digits = 2)
      }
      out[[length(out) + 1]] <- data.frame(growth_curve = gr$name[j], weighting = ws[[1]], t(round(r, 3)), check.names = FALSE)
    }
  }
  A <- do.call(rbind, out)
  save_r_table(A, "R07b_A02_catch_at_age_overall")
  A01 <- read_py("A01_growth_curves_length_at_age")
  if (!is.null(A01)) for (j in seq_len(nrow(gr))) {
    i <- match(gr$name[j], A01$`growth curve`)
    t0 <- gr$t0[j]; if (is.null(t0) || is.na(t0)) t0 <- -10^(-0.3922 - 0.2752 * log10(gr$Linf_sfl[j]) - 1.038 * log10(gr$K[j]))
    for (a_ in 1:AP) chk("A01 length at age", sprintf("%s | FL at age %d", gr$name[j], a_),
                         if (is.na(i)) NA else A01[[paste("FL at age", a_)]][i],
                         max(gr$Linf_sfl[j] * (1 - exp(-gr$K[j] * (a_ - t0))), 0), digits = 1)
  }
  long <- do.call(rbind, lapply(AGE_LABELS, function(l) data.frame(growth_curve = A$growth_curve, weighting = A$weighting,
                                                                    age = l, pct = A[[paste("age", l)]])))
  long <- long[long$weighting != "capped raising factors", ]
  long$weighting <- ifelse(grepl("MAIN", long$weighting), "catch-weighted (main)", "unweighted")
  long$age <- factor(long$age, levels = rev(AGE_LABELS))
  long$growth_curve <- sub(", ", "\n", long$growth_curve)
  p <- ggplot(long, aes(weighting, pct, fill = age)) + geom_col(width = 0.7) + facet_wrap(~growth_curve) +
    scale_fill_brewer(palette = "PuBu", direction = -1) +
    labs(x = NULL, y = "% of fish", fill = "Age (years)", title = "Catch-at-age by growth curve and weighting (R)") +
    theme_yft
  save_fig(p, "R07b_F01_catch_at_age_by_growth_curve", width = 8)
})

save_checks()
