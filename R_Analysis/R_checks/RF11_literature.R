# =====================================================================================================
# RF11_literature.R  -  R versions of the figures of Python script 11 (this study vs published studies)
#   L_F01 auximetric plot, L_F02 growth curves, L_F03 mortality, L_F04 length-weight b
#   Published values come from the literature compilation in Python table L01 (they are not data of this study);
#   this study's rows use the R results where R computes them (catch curve R09, observer and lab b).
# =====================================================================================================
source("RF_setup.R")
start_figs("RF11", "Figures of script 11 (comparison with published studies)")
L01 <- read_tab("L01_comparison_with_literature")
num <- function(v) suppressWarnings(as.numeric(v))
if (!is.null(L01)) { for (c_ in c("Linf", "K", "phi_prime", "Z", "E", "b")) L01[[c_]] <- num(L01[[c_]]); L01$own <- startsWith(L01$study, "This study") }
src_ <- "Python table L01 (literature compilation) + R results for this study"
ci_of <- function(v) { m <- regmatches(v, gregexpr("[0-9]+(\\.[0-9]+)?", v)); t(vapply(m, function(z) if (length(z) >= 2) as.numeric(z[1:2]) else c(NA_real_, NA_real_), c(0, 0))) }

fig("L_F01_auximetric_plot", w = 7, h = 5, src = src_, {
  if (is.null(L01)) stop("L01 not found")
  d <- L01[is.finite(L01$Linf) & is.finite(L01$K), ]
  iso <- do.call(rbind, lapply(c(3.8, 4.0, 4.2, 4.4), function(ph) { L <- seq(100, 260, length.out = 50); data.frame(phi = ph, lL = log10(L), lK = ph - 2 * log10(L)) }))
  ggplot(d, aes(log10(Linf), log10(K))) + geom_line(data = iso, aes(lL, lK, group = phi), linetype = 3, colour = "#8a8984") +
    geom_text(data = iso[iso$lL == max(iso$lL), ], aes(lL, lK, label = paste0("phi' ", phi)), hjust = 1, vjust = -0.3, size = 2.6, colour = "#8a8984") +
    geom_point(aes(colour = own), size = 2.5) + geom_text(aes(label = study), size = 2.2, vjust = -0.8, check_overlap = TRUE) +
    scale_colour_manual(values = c(`TRUE` = C_ACC, `FALSE` = "#8a8984"), labels = c(`TRUE` = "this study", `FALSE` = "published"), name = NULL) +
    labs(x = "log10 Linf (cm, straight FL where reported)", y = "log10 K", title = "Auximetric plot: growth of yellowfin tuna, this study vs published (R)") + theme_yft
})
fig("L_F02_growth_curves_literature", w = 8, h = 4.8, src = src_, {
  if (is.null(L01)) stop("L01 not found")
  d <- L01[is.finite(L01$Linf) & is.finite(L01$K), ]; t <- seq(0, 10, by = 0.1)
  cur <- do.call(rbind, lapply(seq_len(nrow(d)), function(i) data.frame(age = t, L = d$Linf[i] * (1 - exp(-d$K[i] * t)), study = d$study[i], own = d$own[i])))
  ggplot(cur, aes(age, L, group = study, colour = own, linewidth = own)) + geom_line() +
    scale_colour_manual(values = c(`TRUE` = C_ACC, `FALSE` = "#a9a9a9"), labels = c(`TRUE` = "this study", `FALSE` = "published"), name = NULL) +
    scale_linewidth_manual(values = c(`TRUE` = 1.1, `FALSE` = 0.5), guide = "none") + geom_hline(yintercept = L50, linetype = 3) +
    labs(x = "Relative age (years, t0 = 0)", y = "Fork length (cm)", title = "Growth curves of yellowfin: this study and published studies (R)") + theme_yft
})
fig("L_F03_mortality_comparison", w = 9.5, h = 4.5, src = src_, {
  if (is.null(L01)) stop("L01 not found")
  d <- L01[is.finite(L01$Z) | is.finite(L01$E), ]
  runs <- tryCatch(utils::read.csv(file.path(R_TAB, "R09_catch_curve_runs.csv")), error = function(e) NULL)
  if (!is.null(runs)) { i <- which(d$study == "This study, catch curve" | startsWith(d$study, "This study, catch curve"))
    if (length(i)) { d$Z[i] <- runs$Z[runs$run == "MAIN"]; d$E[i] <- runs$E_main[runs$run == "MAIN"] } }
  long <- rbind(data.frame(study = d$study, own = d$own, p = "Total mortality Z (per year)", v = d$Z),
                data.frame(study = d$study, own = d$own, p = "Exploitation rate E", v = d$E))
  ggplot(long[is.finite(long$v), ], aes(v, study, colour = own)) + geom_point(size = 2.5) + facet_wrap(~p, scales = "free_x") +
    scale_colour_manual(values = c(`TRUE` = C_ACC, `FALSE` = "#8a8984"), guide = "none") +
    labs(x = NULL, y = NULL, title = "Mortality and exploitation: this study (orange) and published studies (R)") + theme_yft
})
fig("L_F04_length_weight_b_comparison", w = 7, h = 4.5, src = src_, {
  if (is.null(L01)) stop("L01 not found")
  d <- L01[is.finite(L01$b), ]; ci <- ci_of(as.character(d$b_CI)); d$lo <- ci[, 1]; d$hi <- ci[, 2]
  ggplot(d, aes(b, stats::reorder(study, b), colour = own)) + geom_vline(xintercept = 3, linetype = 3) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.2, na.rm = TRUE) + geom_point(size = 2.5) +
    scale_colour_manual(values = c(`TRUE` = C_ACC, `FALSE` = "#8a8984"), guide = "none") +
    labs(x = "Length-weight exponent b (dotted: isometric growth, b = 3)", y = NULL,
         title = "Length-weight exponent b: published studies (grey) and this study (95% CI) (R)") + theme_yft
})

save_figs()
