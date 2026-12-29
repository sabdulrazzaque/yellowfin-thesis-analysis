# =====================================================================================================
# R14_blicc.R  -  Bayesian Length-Interval Catch Curve (BLICC; Medley, R package fishblicc)
#
# A NEW ANALYSIS, not a check of a Python step: BLICC exists only in R (Stan), so R is the main program here.
# It extends the length-converted catch curve of Python script 09 in four ways:
#   1. it fits the whole length frequency (not only the descending limb) with a Bayesian model (Stan);
#   2. growth varies between fish (Linf gamma-distributed), so large fish are not forced to one Linf;
#   3. selectivity is estimated: logistic (asymptotic, as the Pauly catch curve assumes) or double-sided
#      normal (dome-shaped, as a gillnet);
#   4. natural mortality falls with length (length-inverse M, as the IOTC 2024 Lorenzen M-at-age).
# Outputs F/K, M/K, selectivity and the spawning potential ratio (SPR) with credible intervals.
#
# Inputs (all from Python, through export_for_R.py; nothing is typed here):
#   lengths  FL_cm and catch weights w_main of every measured fish (Shared_Data parquet)
#   classes  the recorded 5 cm classes in FL (4.663 cm, class_edges(), as every Python histogram)
#   Linf     prior mean = main growth (Farley et al. 2023, 169.8 cm FL), prior SD = LINF_CV x mean
#   M/K      IOTC 2024 M-at-age at the reference length L50 (Farley growth), divided by K
#   a, b     lab length-weight relationship on FL (LWR_MAIN);   L50 = 101.7 cm FL (75 cm sensitivity)
#
# Frequencies: BLICC's likelihood (negative binomial) needs counts. The catch-weighted length frequency is
# rescaled to the number of fish actually measured and rounded, so it keeps the catch-weighted SHAPE but the
# real sample size (raised numbers would give false precision). The unweighted counts are a sensitivity run.
#
# Key assumptions (state in Methods): the population is in a steady state over 2012-2018 (lengths pooled; the
# two-period runs below test this); one gear (gillnet) catches all the measured fish. With a single dome-shaped
# gear, a lack of large fish can be explained either by selectivity or by mortality, so F and SPR are poorly
# identified: the logistic run is the MAIN (comparable with script 09), the dome-shaped run shows how much the
# answer depends on selectivity (the IOTC 2024 BLICC trial for yellowfin rejected all-domed runs for this reason).
#
# Outputs (Output_R):
#   tables/R14_BLICC_priors.csv            priors of every run
#   tables/R14_BLICC_summary.csv           every scalar parameter / reference point: median and 90% interval
#   tables/R14_BLICC_vs_catch_curve.csv    BLICC next to the Python catch curve (H02 MAIN)
#   tables/R14_BLICC_lf_input.csv          the length frequencies given to BLICC
#   tables/R14_BLICC_fish_above_Lmax.csv   fish left out of the BLICC input (above prior Linf + 3 SD; 5 Dec 2026 fix)
#   figures/R14_BLICC_*_fit.png, _selectivity.png, _residuals.png
#   models/R14_BLICC_<run>.rds             data list, fit and reference points of every run
#   checks/R14_checks.csv                  INFO rows (MCMC convergence, comparison with Python) for the workbook
#
# PACKAGES: fishblicc (GitHub), rstan, posterior. They are NOT in the frozen R_Analysis library. Install once and
# record the change (environment guide, maintenance policy), then renv::snapshot():
#   install.packages(c("remotes", "rstan", "posterior"))          # Windows: Rtools must be installed first
#   remotes::install_github("PaulAHMedley/fishblicc")
#   renv::snapshot()
# Runtime: the MPD runs take seconds; the full MCMC of the main run takes several minutes.
# =====================================================================================================
source("R00_setup.R")
start_script("R14", "BLICC: Bayesian length-interval catch curve (new analysis, R only)")

for (pk_ in c("fishblicc", "rstan", "posterior")) {
  if (!requireNamespace(pk_, quietly = TRUE))
    stop("package ", pk_, " is not installed. See the PACKAGES note at the top of R14_blicc.R ",
         "(install once, record the change, renv::snapshot()).")
}
suppressPackageStartupMessages(library(fishblicc))

# ---------------------------------------------------------------- settings (change here)
RUN_MCMC_MAIN <- TRUE      # TRUE: full Bayesian fit (blicc_fit) for the MAIN run; others use the fast MPD fit
LINF_CV       <- 0.05      # prior SD of Linf = 5% of the prior mean
MK_SENS       <- 0.25      # M/K sensitivity: +/- 25%
SEED          <- 1

# ---------------------------------------------------------------- life history (from the Python settings)
G_   <- CFG$AGE_GROWTH_SFL                                   # name, Linf_sfl, K, t0 (FL)
gro  <- function(name) G_[G_$name == name, ][1, ]
farl <- gro(CFG$AGE_GROWTH_MAIN)                             # Farley et al. (2023), IOTC otoliths
kaym <- gro("Kaymaram et al. (2014), Oman Sea")
m_at_length <- function(L, g) {                              # IOTC 2024 M-at-age at the age of length L
  L <- pmin(L, 0.999 * g$Linf_sfl)
  age <- g$t0 - log(1 - L / g$Linf_sfl) / g$K
  stats::approx(CFG$M_AT_AGE_IOTC2024$age, CFG$M_AT_AGE_IOTC2024$M, xout = age, rule = 2)$y
}
REF_L  <- L50                                               # reference length of the length-inverse M
M_REF  <- m_at_length(REF_L, farl)
MK     <- M_REF / farl$K
cat(sprintf("  M at %.1f cm FL = %.3f /yr (IOTC 2024 M-at-age, %s); K %.2f -> M/K %.2f\n",
            REF_L, M_REF, farl$name, farl$K, MK))
LWR_A <- CFG$LWR_MAIN$a_kg; LWR_B <- CFG$LWR_MAIN$b

# ---------------------------------------------------------------- data
obs <- load_observer(); lng <- obs$lng
lng <- lng[is.finite(lng$FL_cm) & is.finite(lng$w_main) & lng$w_main > 0, ]

# Upper length limit of the BLICC length frequency (fix of the 5 Dec 2026 review).
# A few recorded fish lie far above the prior Linf (169.8 cm FL); with Linf varying by only LINF_CV between
# fish, the model gives such lengths a probability of about zero, so one class near 235 cm produced
# standardised residuals of 35-450 and pulled the whole fit. Fish above L_MAX_LF are left out of the BLICC
# input only (they stay in every other analysis) and are counted below, so the Methods can report them.
# L_MAX_LF = prior Linf + 3 prior SDs (about 195 cm FL for Farley growth): almost all fish of a population
# with that Linf are smaller. Set TRUNCATE_LF <- FALSE to reproduce the 5 Dec runs.
TRUNCATE_LF <- TRUE
L_MAX_LF    <- farl$Linf_sfl * (1 + 3 * LINF_CV)
n_all_  <- nrow(lng); w_all_ <- sum(lng$w_main)
big_    <- lng$FL_cm > L_MAX_LF
cat(sprintf("  %d fish (%.2f%% of the catch-weighted sample) are above %.1f cm FL: largest %.1f cm FL%s\n",
            sum(big_), 100 * sum(lng$w_main[big_]) / w_all_, L_MAX_LF,
            max(lng$FL_cm), if (TRUNCATE_LF) " -> left out of the BLICC length frequency" else " (kept)"))
chk("BLICC input", sprintf("fish above %.1f cm FL (prior Linf + 3 SD)", L_MAX_LF), NA, sum(big_), kind = "info",
    note = if (TRUNCATE_LF) "left out of the BLICC input only; check these records in the datasheets" else "kept")
chk("BLICC input", "largest FL in the measured sample (cm)", NA, max(lng$FL_cm), kind = "info",
    note = "IOTC maximum used in script 01: 239 cm FL")
if (TRUNCATE_LF && any(big_)) {
  save_r_table(as.data.frame(lng[big_, intersect(c("row_id", "Fishing_Date", "fishing_season", "length_slot",
                                                   "CFL_recorded_cm", "FL_cm", "w_main"), names(lng)), drop = FALSE]),
               "R14_BLICC_fish_above_Lmax")
  lng <- lng[!big_, ]
}
E   <- make_edges(lng$FL_cm)                 # recorded 5 cm classes in FL, as Python
LLB <- E[-length(E)]

lf_counts <- function(d, weighted = TRUE) {
  h <- hist_counts(d$FL_cm, E, if (weighted) d$w_main else NULL)
  if (weighted) h <- h / sum(h) * nrow(d)     # catch-weighted shape, real sample size
  as.integer(round(h))
}
FQ <- list(catch = lf_counts(lng, TRUE), unweighted = lf_counts(lng, FALSE))

# two periods (steady-state check): fishing seasons split at the middle
seas_ <- sort(unique(as.character(lng$fishing_season)))
half_ <- ceiling(length(seas_) / 2)
P1 <- seas_[1:half_]; P2 <- seas_[(half_ + 1):length(seas_)]
FQ$period1 <- lf_counts(lng[lng$fishing_season %in% P1, ], TRUE)
FQ$period2 <- lf_counts(lng[lng$fishing_season %in% P2, ], TRUE)
lab_p1 <- paste(range(P1), collapse = " to "); lab_p2 <- paste(range(P2), collapse = " to ")

save_r_table(data.frame(L_lower = LLB, L_upper = E[-1], catch_weighted_rescaled = FQ$catch,
                        unweighted = FQ$unweighted, period1 = FQ$period1, period2 = FQ$period2),
             "R14_BLICC_lf_input")
cat(sprintf("  %d fish measured, %d classes of %.3f cm FL (%.1f-%.1f cm)\n",
            nrow(lng), length(LLB), BIN, min(E), max(E)))

# ---------------------------------------------------------------- runs
#   id, description, selectivity, frequency, Linf prior mean, M/K, K (to turn F/K into F), L50, MCMC?
RUNS <- data.frame(
  id    = c("MAIN", "S1_dome", "S2_unweighted", "S3_Linf_Oman", "S4_Mk_low", "S5_Mk_high", "S6_L50_75",
            "S7_period1", "S8_period2"),
  label = c("MAIN: logistic selectivity, catch-weighted, Farley growth, IOTC M",
            "Dome-shaped selectivity (double-sided normal)",
            "Unweighted length frequency",
            sprintf("Linf prior %.1f cm (%s)", kaym$Linf_sfl, kaym$name),
            sprintf("M/K -%d%%", 100 * MK_SENS), sprintf("M/K +%d%%", 100 * MK_SENS),
            sprintf("L50 = %.0f cm FL (physiological maturity)", L50_SENS),
            paste("Period 1:", lab_p1), paste("Period 2:", lab_p2)),
  sel   = c("logistic", "dsnormal", rep("logistic", 7)),
  fq    = c("catch", "catch", "unweighted", "catch", "catch", "catch", "catch", "period1", "period2"),
  Linf  = c(rep(farl$Linf_sfl, 3), kaym$Linf_sfl, rep(farl$Linf_sfl, 5)),
  Mk    = c(MK, MK, MK, M_REF / kaym$K, MK * (1 - MK_SENS), MK * (1 + MK_SENS), MK, MK, MK),
  K     = c(rep(farl$K, 3), kaym$K, rep(farl$K, 5)),
  L50   = c(rep(L50, 6), L50_SENS, L50, L50),
  mcmc  = c(RUN_MCMC_MAIN, rep(FALSE, 8)),
  stringsAsFactors = FALSE)

run_blicc <- function(r) {
  dl <- blicc_dat(model_name = r$label, LLB = LLB, fq = list(Gillnet = FQ[[r$fq]]),
                  Linf = c(r$Linf, LINF_CV * r$Linf), sel_fun = r$sel, Catch = 1, gear_names = "Gillnet",
                  Mk = r$Mk, ref_length = REF_L, a = LWR_A, b = LWR_B, L50 = r$L50)
  set.seed(SEED)
  fit <- if (isTRUE(r$mcmc)) blicc_fit(dl) else blicc_mpd(dl)
  rp  <- blicc_ref_pts(fit, dl)
  list(dl = dl, fit = fit, rp = rp)
}

# every scalar quantity of the parameter draws (dr_df) and the reference-point draws (rp_df): median and 90% interval.
# 5 Dec 2026: the first run wrote no summary (and so no R14 rows in the workbook). The draws are now read in three
# ways (posterior draws object; wide table, one column per quantity; long table with a value column), and the
# structure of the result is written to models/R14_BLICC_<run>_structure.txt so any further mismatch can be seen.
# 6 Dec 2026: in fishblicc's dr_df / rp_df most quantities (F/K, selectivity, SPR ...) are LIST columns (one vector
# per draw) or rvar columns, so only 3-5 plain numeric columns were summarised and F/K and SPR came out NA. Every
# column is now flattened to plain numeric columns (name, or name[j] for vectors) before the quantiles are taken.
flatten_draws <- function(x) {
  x <- tryCatch(as.data.frame(x, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(x) || !nrow(x)) return(NULL)
  idc <- c(".chain", ".iteration", ".draw", "chain", "iteration", "draw")
  out <- list()
  put <- function(nm, m) {                                  # m: matrix, one row per draw
    if (is.null(m) || !length(m) || nrow(m) != nrow(x)) return(invisible(NULL))
    if (ncol(m) == 1) out[[nm]] <<- as.numeric(m[, 1]) else
      for (j in seq_len(ncol(m))) out[[sprintf("%s[%d]", nm, j)]] <<- as.numeric(m[, j])
  }
  for (nm in setdiff(names(x), idc)) {
    v <- x[[nm]]
    if (inherits(v, "rvar")) {
      a <- tryCatch(posterior::draws_of(v), error = function(e) NULL)
      if (!is.null(a)) put(nm, matrix(a, nrow = dim(a)[1]))
    } else if (is.numeric(v) || is.logical(v)) {
      out[[nm]] <- as.numeric(v)
    } else if (is.list(v) && length(v)) {
      ok <- vapply(v, function(e) is.numeric(e) || is.logical(e), TRUE)
      ln <- lengths(v)
      if (all(ok) && length(unique(ln)) == 1 && ln[1] > 0)
        put(nm, do.call(rbind, lapply(v, function(e) as.numeric(e))))
    }
  }
  if (!length(out)) return(NULL)
  as.data.frame(out, check.names = FALSE)
}
summ_one <- function(x) {
  f <- flatten_draws(x)
  if (is.null(f)) return(NULL)
  qs <- function(v) c(median = stats::median(v, na.rm = TRUE), stats::quantile(v, c(0.05, 0.95), na.rm = TRUE))
  out <- do.call(rbind, lapply(f, qs))
  data.frame(variable = rownames(out), out, rhat = NA_real_, ess_bulk = NA_real_, check.names = FALSE)
}
# MCMC convergence: fishblicc keeps its own summary (rhat, effective sample size) in rp$mcmc_summary
conv_table <- function(res) {
  m <- tryCatch(as.data.frame(res$rp$mcmc_summary), error = function(e) NULL)
  if (is.null(m) || !nrow(m)) return(NULL)
  rc <- grep("rhat", names(m), ignore.case = TRUE, value = TRUE)[1]
  ec <- c(grep("ess_bulk|bulk_ess", names(m), ignore.case = TRUE, value = TRUE),
          grep("ess|n_eff", names(m), ignore.case = TRUE, value = TRUE))[1]
  vc <- c(intersect(c("variable", "parameter", "par", "name"), names(m)),
          names(m)[!vapply(m, is.numeric, TRUE)])[1]                        # first text column = parameter names
  out <- data.frame(variable = if (!is.na(vc)) as.character(m[[vc]]) else rownames(m),
                    rhat = if (!is.na(rc)) suppressWarnings(as.numeric(m[[rc]])) else NA_real_,
                    ess_bulk = if (!is.na(ec)) suppressWarnings(as.numeric(m[[ec]])) else NA_real_)
  # fishblicc's summary may hold no usable ESS: then compute bulk ESS from the draws (posterior::ess_bulk),
  # split by chain when the draws carry a .chain column
  if (all(is.na(out$ess_bulk)) && requireNamespace("posterior", quietly = TRUE)) {
    raw <- tryCatch(as.data.frame(res$rp$dr_df), error = function(e) NULL)
    d <- tryCatch(flatten_draws(raw), error = function(e) NULL)
    d2 <- tryCatch(flatten_draws(as.data.frame(res$rp$rp_df)), error = function(e) NULL)   # SPR and other derived values
    if (!is.null(d) && !is.null(d2) && nrow(d2) == nrow(d)) d <- c(d, d2[setdiff(names(d2), names(d))])
    if (!is.null(d)) {
      cc <- intersect(c(".chain", "chain"), names(raw))[1]
      ch <- if (!is.na(cc)) raw[[cc]] else rep(1L, length(d[[1]]))
      ess_of <- function(v) {
        v <- suppressWarnings(as.numeric(v)); if (all(!is.finite(v))) return(NA_real_)
        k <- split(v, ch); n <- min(lengths(k))
        tryCatch(posterior::ess_bulk(sapply(k, function(z) z[seq_len(n)])), error = function(e) NA_real_)
      }
      key <- function(x) gsub("\\[1\\]$", "", x)
      for (i in seq_len(nrow(out))) {
        nm <- intersect(c(out$variable[i], key(out$variable[i]), paste0(key(out$variable[i]), "_1")), names(d))[1]
        if (!is.na(nm)) out$ess_bulk[i] <- ess_of(d[[nm]])
      }
      attr(out, "ess_note") <- if (!is.na(cc)) "ESS from draws by chain" else "ESS from pooled draws"
    }
  }
  writeLines(c("mcmc_summary columns:", paste(names(m), collapse = ", ")),
             file.path(R_MOD, "R14_BLICC_MAIN_mcmc_summary_columns.txt"))
  out
}
summ_draws <- function(res, r) {
  cls_ <- function(d) if (is.data.frame(d)) paste(names(d), vapply(d, function(v) paste(class(v), collapse = "/"), ""),
                                                  sep = ": ") else character(0)
  writeLines(c(utils::capture.output(utils::str(res$rp, max.level = 2, give.attr = FALSE)),
               "", "dr_df column classes:", cls_(res$rp$dr_df), "", "rp_df column classes:", cls_(res$rp$rp_df)),
             file.path(R_MOD, paste0("R14_BLICC_", r$id, "_structure.txt")))
  parts <- list()
  for (nm in c("dr_df", "rp_df")) {
    x <- res$rp[[nm]]
    if (is.null(x)) next
    s <- summ_one(x)
    if (!is.null(s)) parts[[nm]] <- cbind(source = nm, s)
  }
  if (!length(parts)) return(NULL)
  out <- do.call(rbind, parts)
  names(out) <- sub("^5%$", "q05", sub("^95%$", "q95", names(out)))
  for (c_ in c("median", "q05", "q95", "rhat", "ess_bulk")) if (!c_ %in% names(out)) out[[c_]] <- NA_real_
  cbind(run = r$id, description = r$label, fit = if (isTRUE(r$mcmc)) "MCMC" else "MPD",
        out[, c("source", "variable", "median", "q05", "q95", "rhat", "ess_bulk")])
}

RES <- list(); SUMM <- list(); PRI <- list()
for (i in seq_len(nrow(RUNS))) {
  r <- RUNS[i, ]
  step(paste("BLICC", r$id), {
    res <- run_blicc(r)
    RES[[r$id]] <- res
    save_model(res, paste0("R14_BLICC_", r$id),
               extra = c(r$label, sprintf("selectivity %s, Linf prior %.1f (SD %.1f), M/K %.2f at %.1f cm, L50 %.1f",
                                          r$sel, r$Linf, LINF_CV * r$Linf, r$Mk, REF_L, r$L50)))
    p_ <- tryCatch(as.data.frame(blicc_prior(res$dl)), error = function(e) NULL)
    if (!is.null(p_)) PRI[[r$id]] <- cbind(run = r$id, p_)
    s_ <- summ_draws(res, r)
    if (!is.null(s_)) SUMM[[r$id]] <- s_
    chk("BLICC runs", paste(r$id, "| quantities summarised"), NA, if (is.null(s_)) 0 else nrow(s_), kind = "info",
        note = if (is.null(s_)) "no summary: see models/R14_BLICC_<run>_structure.txt" else r$label)
    # figures (fishblicc plots are ggplot objects; skipped quietly if a version returns something else)
    for (f_ in list(list("fit", function() plot_posterior(res$rp, gear = 1)),
                    list("selectivity", function() plot_selectivity(res$rp)),
                    list("residuals", function() plot_residuals(res$rp)))) {
      g_ <- tryCatch(f_[[2]](), error = function(e) NULL)
      if (inherits(g_, "ggplot")) save_fig(g_ + ggplot2::theme_bw(base_size = 11) +
                                             ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                                                            legend.position = "none") +
                                             ggplot2::labs(x = "Fork length, FL (cm)", title = NULL,
                                                           caption = paste(r$label, "(R, fishblicc)")),
                                           paste0("R14_BLICC_", r$id, "_", f_[[1]]))
    }
  })
}
if (length(PRI))  save_r_table(do.call(rbind, PRI), "R14_BLICC_priors")
if (length(SUMM)) {
  S <- do.call(rbind, SUMM)
  save_r_table(S, "R14_BLICC_summary")

  # MCMC convergence of the MAIN run (Rhat <= 1.01 and bulk ESS >= 400 are the usual targets), from fishblicc's summary
  cv_ <- if (!is.null(RES$MAIN)) conv_table(RES$MAIN) else NULL
  if (!is.null(cv_) && nrow(cv_)) {
    save_r_table(cv_, "R14_BLICC_MAIN_convergence")
    chk("BLICC MAIN convergence", "max Rhat", NA, suppressWarnings(max(cv_$rhat, na.rm = TRUE)), kind = "info",
        note = "should be <= 1.01")
    chk("BLICC MAIN convergence", "min bulk ESS", NA, suppressWarnings(min(cv_$ess_bulk, na.rm = TRUE)), kind = "info",
        note = "should be >= 400")
  }

  # BLICC next to the Python length-converted catch curve (script 09, H02 MAIN)
  step("BLICC vs Python catch curve", {
    H02 <- read_py("H02_mortality_exploitation_all_runs")
    h_  <- H02[H02$analysis == "MAIN", ][1, ]
    pick <- function(run, pattern) {                 # first scalar whose name matches pattern
      x <- S[S$run == run & grepl(pattern, S$variable, ignore.case = TRUE), ]
      x <- x[order(grepl("\\[", x$variable) & !grepl("\\[1\\]$", x$variable), grepl("\\[", x$variable)), ]   # scalar, then [1]
      if (nrow(x)) x[1, c("variable", "median", "q05", "q95")] else data.frame(variable = NA, median = NA, q05 = NA, q95 = NA)
    }
    rows <- list()
    for (id_ in names(SUMM)) {
      r_ <- RUNS[RUNS$id == id_, ]
      fk <- pick(id_, "^Fk|F/k|Fk$"); spr <- pick(id_, "SPR")
      rows[[id_]] <- data.frame(run = id_, description = r_$label, selectivity = r_$sel,
                                Mk_prior = r_$Mk, K = r_$K,
                                Fk_variable = fk$variable, Fk_median = fk$median, Fk_q05 = fk$q05, Fk_q95 = fk$q95,
                                F_per_yr_median = fk$median * r_$K,
                                SPR_variable = spr$variable, SPR_median = spr$median, SPR_q05 = spr$q05, SPR_q95 = spr$q95)
    }
    cmp <- do.call(rbind, rows)
    cmp$Python_catch_curve_Z <- as.numeric(h_$Z)
    cmp$Python_catch_curve_F <- as.numeric(h_$F_main)
    cmp$Python_catch_curve_E <- as.numeric(h_$E_main)
    # every run in the workbook (INFO rows): F/K, F per year, Z at the reference length and SPR
    cmp$Z_at_ref_length_median <- (cmp$Fk_median + cmp$Mk_prior) * cmp$K
    for (j in seq_len(nrow(cmp))) {
      chk("BLICC results", paste(cmp$run[j], "| F/K median"), NA, cmp$Fk_median[j], kind = "info",
          note = sprintf("90%% interval %.2f-%.2f; %s", cmp$Fk_q05[j], cmp$Fk_q95[j], cmp$description[j]))
      chk("BLICC results", paste(cmp$run[j], "| F per year"), NA, cmp$F_per_yr_median[j], kind = "info")
      chk("BLICC results", paste(cmp$run[j], sprintf("| Z at %.1f cm = (F/K + M/K) x K", REF_L)), cmp$Python_catch_curve_Z[j],
          cmp$Z_at_ref_length_median[j], kind = "info", note = "Python column = catch-curve Z (script 09, MAIN)")
      chk("BLICC results", paste(cmp$run[j], "| SPR median"), NA, cmp$SPR_median[j], kind = "info",
          note = sprintf("90%% interval %.2f-%.2f", cmp$SPR_q05[j], cmp$SPR_q95[j]))
    }
    save_r_table(cmp, "R14_BLICC_vs_catch_curve")
    mn <- cmp[cmp$run == "MAIN", ]
    if (nrow(mn)) {
      chk("BLICC vs catch curve", "F per year: Python catch curve (09) vs BLICC MAIN", h_$F_main, mn$F_per_yr_median,
          kind = "info", note = "different models: catch curve uses the descending limb only, BLICC the whole LF")
    }
  })
}
save_checks()
cat("\nBLICC done. Read Output_R/tables/R14_BLICC_vs_catch_curve.csv first.\n")
