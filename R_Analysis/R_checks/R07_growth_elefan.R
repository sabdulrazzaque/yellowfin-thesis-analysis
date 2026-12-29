# =====================================================================================================
# R07_growth_elefan.R  -  checks Python script 07 (ELEFAN growth) with TropFishR, the R reference package
#
# The Python pipeline uses its own ELEFAN code (elefan_py.py, written after TropFishR). Here the same monthly
# length frequencies are given to TropFishR itself:
#   1. Linf fixed at the Oman Sea value (run D): K-scan, Rn against K (best starting point for each K)
#      -> compared with Python G01 run D and the K-scan G02 (figure R07_F01).
#   2. Linf and K both estimated (run A): ELEFAN_GA (genetic algorithm) if the GA package is in the library,
#      otherwise a response-surface grid search with ELEFAN().
# Results are INFO rows: both programs search the same score surface, but the search and some restructuring
# details differ, and K is not identifiable from these data (script 07). What matters is whether TropFishR
# also finds K poorly determined (several Rn peaks), which supports using published growth downstream.
# Figures (5 Dec 2026 decision: TropFishR replaces the Python ELEFAN figures G_F01-G_F09 in the thesis):
#   R07_F01  K-scan (Linf fixed), TropFishR, with the published K range shaded and Farley et al. (2023) K marked
#   R07_F02  ELEFAN score surface (Rn) over Linf and K, with the published growth parameters and the GA result
#   R07_F03  sensitivity of the best K to the length-class width and the moving average (MA)
#   R07_F04  restructured length frequencies with Farley et al. (2023) growth curves (does published growth fit?)
# Slow part: a few minutes (R07_F02 and R07_F03 run about 25 extra K-scans).
# =====================================================================================================
source("R00_setup.R")
start_script("R07", "Growth by ELEFAN in TropFishR (Python script 07)")
obs <- load_observer(); lng <- obs$lng
suppressPackageStartupMessages(library(TropFishR))
# the K-scan figure was renamed on 5 Dec 2026 (TropFishR only): an older copy is renamed with "_" (slides skip it)
old_f01 <- file.path(R_FIG, "R07_F01_K_scan_Python_vs_TropFishR.png")
if (file.exists(old_f01)) file.rename(old_f01, file.path(R_FIG, "_replaced_R07_F01_K_scan_Python_vs_TropFishR.png"))
MA <- 5; BIN_E <- BIN; MIN_FISH_MONTH <- 30      # classes = recorded 5 cm classes in FL (4.66 cm), as script 07
G01 <- read_py("G01_vbgm_all_runs"); G02 <- read_py("G02_K_scan_Linf_fixed")
g01 <- function(run, col) {
  if (is.null(G01)) return(NA)
  i <- which(G01$run == run & !is.na(suppressWarnings(as.numeric(G01$K))))
  if (length(i)) suppressWarnings(as.numeric(G01[[col]][i[1]])) else NA
}

step("monthly length frequencies (as script 07)", {
  d <- lng[!is.na(lng$FL_cm) & !is.na(lng$Fishing_Date), c("Fishing_Date", "FL_cm")]
  mon <- format(d$Fishing_Date, "%Y-%m")
  n_mon <- table(mon)
  keep <- names(n_mon)[n_mon >= MIN_FISH_MONTH]
  d <- d[mon %in% keep, ]; mon <- mon[mon %in% keep]
  e <- class_edges(min(d$FL_cm), max(d$FL_cm), BIN_E)      # origin = FL of 0 cm recorded (make_lfq origin)
  k <- pmin(pmax(findInterval(d$FL_cm, e), 1), length(e) - 1)       # = np.digitize + clip (largest fish included)
  months <- sort(unique(mon))
  catch <- matrix(0, nrow = length(e) - 1, ncol = length(months))
  tab <- table(factor(k, levels = seq_len(length(e) - 1)), factor(mon, levels = months))
  catch[, ] <- as.numeric(tab)
  LFQ <- structure(list(sample.no = seq_along(months), midLengths = e[-length(e)] + BIN_E / 2,
                         dates = as.Date(paste0(months, "-15")), catch = catch), class = "lfq")
  chk("data", "months used (>= 30 fish)", if (is.null(G01)) NA else pyv(G01, "n_months", row = "A", key = "run"), length(months))
  chk("data", "fish used", if (is.null(G01)) NA else pyv(G01, "n_fish", row = "A", key = "run"), sum(catch))
  cat(sprintf("  LFQ: %d months, %d length classes, %d fish\n", length(months), nrow(catch), sum(catch)))
})

step("run D: Linf fixed, K-scan (TropFishR::ELEFAN)", {
  K_grid <- seq(0.10, 1.50, by = 0.01)
  ef <- tryCatch(TropFishR::ELEFAN(LFQ, Linf_fix = CFG$LINF_FIXED, K_range = K_grid, MA = MA, method = "optimise",
                                   hide.progressbar = TRUE, plot = FALSE, contour = FALSE),
                 error = function(e) {
                   message("  ELEFAN(method = 'optimise') failed (", conditionMessage(e), "); using the default method")
                   TropFishR::ELEFAN(LFQ, Linf_fix = CFG$LINF_FIXED, K_range = K_grid, MA = MA,
                                     hide.progressbar = TRUE, plot = FALSE, contour = FALSE)
                 })
  Kd <- ef$par$K; Rn <- ef$Rn_max
  TFR_GROWTH <- data.frame(run = sprintf("run D (Linf fixed %.0f cm FL)", CFG$LINF_FIXED), Linf = CFG$LINF_FIXED, K = Kd,
                           Rn = Rn, method = sprintf("K-scan, MA %d", MA))
  save_model(ef, "R07_ELEFAN_runD_Linf_fixed_TropFishR",
             extra = sprintf("Linf fixed at %.1f cm FL; best K = %.3f per year; Rn = %.4f; MA = %d; %.3f cm FL classes",
                             CFG$LINF_FIXED, Kd, Rn, MA, BIN_E))
  saveRDS(LFQ, file.path(R_MOD, "R07_monthly_LFQ_TropFishR_input.rds"))
  chk("run D (Linf fixed)", sprintf("K with Linf fixed at %.1f cm FL", CFG$LINF_FIXED), g01("D", "K"), Kd, kind = "info")
  chk("run D (Linf fixed)", "Rn at the best K", g01("D", "Rn"), Rn, kind = "info")
  sc <- as.numeric(ef$score_mat)
  if (length(sc) == length(K_grid)) {
    ks <- data.frame(K = K_grid, Rn_TropFishR = sc)
    if (!is.null(G02)) ks$Rn_Python <- G02$Rn[match(round(K_grid, 2), round(G02$K, 2))]
    save_r_table(ks, "R07_K_scan_TropFishR_vs_Python")
    # local Rn peaks: several separate peaks = K not identifiable
    pk <- which(diff(sign(diff(sc))) == -2) + 1
    pk <- pk[sc[pk] >= 0.9 * max(sc)]
    chk("run D (Linf fixed)", "K-scan peaks within 10% of the best Rn (TropFishR)", NA, length(pk), kind = "info",
        note = paste("K at these peaks:", paste(K_grid[pk], collapse = ", ")))
    # TropFishR only (the Python elefan_py line is kept in the table R07_K_scan_TropFishR_vs_Python, not drawn)
    LIT <- as.data.frame(CFG$LIT_GROWTH)
    Kpub <- range(LIT$K)
    Kfar <- CFG$GROWTH_MAIN$K
    p <- ggplot(ks, aes(K, Rn_TropFishR)) +
      annotate("rect", xmin = Kpub[1], xmax = Kpub[2], ymin = -Inf, ymax = Inf, fill = "#a07cc5", alpha = 0.15) +
      geom_line(linewidth = 0.8, colour = "#1f4e79") +
      geom_vline(xintercept = Kfar, colour = "#a07cc5", linewidth = 0.8) +
      geom_point(data = data.frame(K = Kd, Rn_TropFishR = Rn), colour = "#c0504d", size = 2.5) +
      annotate("text", x = Kfar, y = Inf, vjust = 1.4, hjust = -0.05, size = 3,
               label = sprintf("Farley et al. (2023)\nK = %.2f", Kfar)) +
      annotate("text", x = mean(Kpub), y = -Inf, vjust = -0.6, size = 2.8,
               label = sprintf("published K %.2f-%.2f", Kpub[1], Kpub[2])) +
      annotate("text", x = Kd, y = Rn, vjust = -1, hjust = -0.1, size = 3, colour = "#c0504d", label = sprintf("best K %.2f", Kd)) +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +                 # room for the label above the peak
      labs(x = "K (per year)", y = "ELEFAN score Rn",
           title = sprintf("ELEFAN K-scan, Linf fixed at %.0f cm FL (R, TropFishR)", CFG$LINF_FIXED),
           subtitle = sprintf("%d months, MA = %d, %.2f cm FL classes. Shaded: K of the published growth curves",
                              ncol(LFQ$catch), MA, BIN_E)) +
      theme_yft + theme(plot.subtitle = element_text(size = 8))
    save_fig(p, "R07_F01_K_scan_TropFishR", height = 4.2)
  }
})

step("run A: Linf and K estimated", {
  ga <- NULL
  if (requireNamespace("GA", quietly = TRUE)) {
    ga <- tryCatch(TropFishR::ELEFAN_GA(LFQ, seasonalised = FALSE, MA = MA,
                               low_par = list(Linf = 130, K = 0.10, t_anchor = 0, C = 0, ts = 0),
                               up_par = list(Linf = 205, K = 1.50, t_anchor = 1, C = 1, ts = 1),
                               popSize = 60, maxiter = 150, run = 50, seed = 1, monitor = FALSE, plot = FALSE,
                               plot.score = FALSE, parallel = FALSE),
                   error = function(e) { message("  ELEFAN_GA failed (", conditionMessage(e), "); using the grid"); NULL })
  }
  if (!is.null(ga)) {
    La <- ga$par$Linf; Ka <- ga$par$K; Rna <- ga$Rn_max; how <- "ELEFAN_GA (genetic algorithm, seed 1)"
  } else {
    grid <- TropFishR::ELEFAN(LFQ, Linf_range = seq(130, 205, by = 3), K_range = seq(0.10, 1.50, by = 0.02), MA = MA,
                              hide.progressbar = TRUE, plot = FALSE, contour = FALSE)
    La <- grid$par$Linf; Ka <- grid$par$K; Rna <- grid$Rn_max
    how <- "ELEFAN response-surface grid (Linf 130-205 by 3, K 0.10-1.50 by 0.02)"
  }
  save_model(if (!is.null(ga)) ga else grid, "R07_ELEFAN_runA_Linf_K_free_TropFishR",
             extra = sprintf("%s; Linf = %.1f cm FL, K = %.3f per year, phi' = %.3f, Rn = %.4f", how, La, Ka,
                             log10(Ka) + 2 * log10(La), Rna))
  chk("run A (Linf and K free)", "Linf (cm FL)", g01("A", "Linf"), La, kind = "info", note = how)
  chk("run A (Linf and K free)", "K (per year)", g01("A", "K"), Ka, kind = "info", note = how)
  chk("run A (Linf and K free)", "phi' = log10 K + 2 log10 Linf", g01("A", "phi_prime"), log10(Ka) + 2 * log10(La), kind = "info")
  chk("run A (Linf and K free)", "Rn", g01("A", "Rn"), Rna, kind = "info")
  # growth of this study for Python script 11 (L01 table, L_F01, L_F02): read from Output_R/tables
  TFR_GROWTH <- rbind(if (exists("TFR_GROWTH")) TFR_GROWTH,
                      data.frame(run = "run A (Linf and K estimated)", Linf = La, K = Ka, Rn = Rna, method = how))
  save_r_table(TFR_GROWTH, "R07_TropFishR_growth")
  if (La >= 204 || La <= 131) message("  NOTE: TropFishR's Linf is at the edge of the search range too (as in Python run A).")
})

# ---------------------------------------------------------------- thesis figures (TropFishR)
kscan_K <- function(lfq, MA_ = MA, Kr = seq(0.10, 1.50, by = 0.02)) {
  ef <- TropFishR::ELEFAN(lfq, Linf_fix = CFG$LINF_FIXED, K_range = Kr, MA = MA_, hide.progressbar = TRUE,
                          plot = FALSE, contour = FALSE)
  c(K = ef$par$K, Rn = ef$Rn_max)
}
make_lfq_bin <- function(bw) {                    # monthly LFQ with another class width (same months, same fish)
  d <- lng[!is.na(lng$FL_cm) & !is.na(lng$Fishing_Date), c("Fishing_Date", "FL_cm")]
  mon <- format(d$Fishing_Date, "%Y-%m"); n_ <- table(mon); keep <- names(n_)[n_ >= MIN_FISH_MONTH]
  d <- d[mon %in% keep, ]; mon <- mon[mon %in% keep]
  e <- class_edges(min(d$FL_cm), max(d$FL_cm), bw); k <- pmin(pmax(findInterval(d$FL_cm, e), 1), length(e) - 1)
  ms <- sort(unique(mon))
  catch <- matrix(as.numeric(table(factor(k, levels = seq_len(length(e) - 1)), factor(ms[match(mon, ms)], levels = ms))),
                  nrow = length(e) - 1)
  structure(list(sample.no = seq_along(ms), midLengths = e[-length(e)] + bw / 2, dates = as.Date(paste0(ms, "-15")),
                 catch = catch), class = "lfq")
}

step("R07_F02 Rn response surface", {
  Lr <- seq(130, 205, by = 3); Kr <- seq(0.10, 1.50, by = 0.05)
  ef <- TropFishR::ELEFAN(LFQ, Linf_range = Lr, K_range = Kr, MA = MA, hide.progressbar = TRUE, plot = FALSE,
                          contour = FALSE)
  sm <- as.matrix(ef$score_mat)
  dn <- if (!is.null(dimnames(sm)) && !is.null(dimnames(sm)[[1]])) lapply(dimnames(sm), as.numeric) else
    if (nrow(sm) == length(Lr)) list(Lr, Kr) else list(Kr, Lr)
  d <- expand.grid(a = dn[[1]], b = dn[[2]]); d$Rn <- as.vector(sm)
  if (mean(d$a, na.rm = TRUE) > 50) names(d)[1:2] <- c("Linf", "K") else names(d)[1:2] <- c("K", "Linf")
  save_r_table(d, "R07_Rn_surface_TropFishR")
  LIT <- as.data.frame(CFG$LIT_GROWTH)
  LIT$short <- sub(" et al\\..*", " et al.", LIT$name)
  pts <- LIT[, c("Linf", "K", "short")]
  ga_m <- file.path(R_MOD, "R07_ELEFAN_runA_Linf_K_free_TropFishR.rds")
  pts_ga <- tryCatch({ m_ <- readRDS(ga_m); m_ <- if (!is.null(m_$model)) m_$model else m_
                       data.frame(Linf = m_$par$Linf, K = m_$par$K, short = "TropFishR run A") },
                     error = function(e) NULL)
  p <- ggplot(d, aes(Linf, K, fill = Rn)) + geom_raster() + scale_fill_viridis_c(name = "Rn") +
    geom_point(data = pts, aes(Linf, K), inherit.aes = FALSE, shape = 21, fill = "white", size = 2.6) +
    geom_text(data = pts, aes(Linf, K, label = short), inherit.aes = FALSE, colour = "white", size = 2.7,
              hjust = -0.12, vjust = -0.4) +
    labs(x = "Linf (cm FL)", y = "K (per year)", title = "ELEFAN score surface over Linf and K (R, TropFishR)",
         subtitle = "Circles: published growth. Several separate ridges = growth not identifiable from these data") +
    theme_yft + theme(plot.subtitle = element_text(size = 8))
  if (!is.null(pts_ga)) p <- p + geom_point(data = pts_ga, aes(Linf, K), inherit.aes = FALSE, shape = 4, colour = "red",
                                            size = 3, stroke = 1.2) +
    geom_text(data = pts_ga, aes(Linf, K, label = short), inherit.aes = FALSE, colour = "red", size = 2.7, vjust = 1.8)
  save_fig(p, "R07_F02_Rn_response_surface_TropFishR", width = 7, height = 5)
})

step("R07_F03 sensitivity to class width and MA", {
  d <- expand.grid(bin_recorded_cm = c(2, 3, 5), MA = c(5, 7, 9)); d$K <- NA; d$Rn <- NA
  for (i in seq_len(nrow(d))) {
    r_ <- tryCatch(kscan_K(make_lfq_bin(class_width(d$bin_recorded_cm[i])), MA_ = d$MA[i]), error = function(e) c(NA, NA))
    d$K[i] <- r_[1]; d$Rn[i] <- r_[2]
  }
  save_r_table(d, "R07_K_sensitivity_bin_MA_TropFishR")
  chk("sensitivity (Linf fixed)", "best K: range over class widths 2-5 cm and MA 5-9", NA,
      diff(range(d$K, na.rm = TRUE)), kind = "info",
      note = paste("K from", paste(sprintf("%.2f", range(d$K, na.rm = TRUE)), collapse = " to ")))
  p <- ggplot(d, aes(factor(bin_recorded_cm), K, colour = factor(MA), group = factor(MA))) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = min(CFG$LIT_GROWTH$K), ymax = max(CFG$LIT_GROWTH$K),
             fill = "#a07cc5", alpha = 0.15) +
    geom_hline(yintercept = CFG$GROWTH_MAIN$K, colour = "#a07cc5") +
    geom_point(size = 2.5) + geom_line() +
    labs(x = "Length-class width (cm, as recorded)", y = "Best K (per year)", colour = "MA",
         title = "Sensitivity of the ELEFAN K estimate (R, TropFishR)",
         subtitle = sprintf("Linf fixed at %.0f cm FL. Shaded: published K; line: Farley et al. (2023)", CFG$LINF_FIXED)) +
    theme_yft + theme(plot.subtitle = element_text(size = 8))
  save_fig(p, "R07_F03_K_sensitivity_bin_MA_TropFishR", width = 5.8, height = 3.8)
})

step("R07_F04 restructured LFQ with Farley growth", {
  far <- CFG$AGE_GROWTH_SFL[CFG$AGE_GROWTH_SFL$name == CFG$AGE_GROWTH_MAIN, ][1, ]
  # t_anchor (fraction of the year at length 0) chosen by TropFishR for Farley Linf and K fixed
  ef <- TropFishR::ELEFAN(LFQ, Linf_fix = far$Linf_sfl, K_range = far$K, MA = MA, hide.progressbar = TRUE,
                          plot = FALSE, contour = FALSE)
  chk("Farley growth on these data", sprintf("Rn with Linf %.1f, K %.2f fixed", far$Linf_sfl, far$K), NA, ef$Rn_max,
      kind = "info", note = "compare with the best Rn of the K-scan")
  f_ <- file.path(R_FIG, "R07_F04_restructured_LFQ_Farley_growth.png")
  grDevices::png(f_, width = 9, height = 5.5, units = "in", res = 300)          # thesis page width: readable text
  op_ <- graphics::par(cex = 1.15, cex.axis = 1.1, cex.lab = 1.2, mar = c(4.5, 4.5, 4, 2.5))
  rs <- TropFishR::lfqRestructure(LFQ, MA = MA)
  plot(rs, Fname = "rcounts", date.axis = "modern", par = list(Linf = far$Linf_sfl, K = far$K, t_anchor = ef$par$t_anchor),
       ylab = "Fork length (cm)")
  graphics::title(main = sprintf("Restructured length frequencies, Farley et al. (2023) growth\nLinf %.1f cm FL, K %.2f per year",
                                 far$Linf_sfl, far$K), cex.main = 1.0, adj = 0, line = 0.8)
  graphics::par(op_)
  grDevices::dev.off()
  cat("  figure:", basename(f_), "\n")
})

save_checks()
