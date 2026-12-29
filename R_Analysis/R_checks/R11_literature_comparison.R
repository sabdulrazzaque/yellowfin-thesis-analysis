# =====================================================================================================
# R11_literature_comparison.R  -  checks Python script 11 (this study set against published yellowfin studies)
#
#   L01: phi' = log10 K + 2 log10 Linf for every row; this study's ELEFAN Linf (FL, from G01);
#        catch-curve Z, M, F, E and Lc50 (from H02; all FL since 5 Dec 2026, no conversion);
#        lab b (cbop_config) and observer b (W02). Checks that script 11 carried the numbers over correctly.
# =====================================================================================================
source("R00_setup.R")
start_script("R11", "Comparison with published studies (Python script 11)")
L01 <- read_py("L01_comparison_with_literature"); G01 <- read_py("G01_vbgm_all_runs")
H02 <- read_py("H02_mortality_exploitation_all_runs"); W02 <- read_py("W02_length_weight_relationship")
l01 <- function(prefix, col) { i <- row_starting(L01, "study", prefix); if (is.na(i)) NA else suppressWarnings(as.numeric(L01[[col]][i])) }

step("phi' of every study", {
  if (!is.null(L01)) for (j in seq_len(nrow(L01))) {
    Li <- suppressWarnings(as.numeric(L01$Linf[j])); Ki <- suppressWarnings(as.numeric(L01$K[j]))
    if (is.finite(Li) && is.finite(Ki))
      chk("L01 phi'", L01$study[j], L01$phi_prime[j], log10(Ki) + 2 * log10(Li), digits = 3)
  }
})

step("this study: ELEFAN growth (FL)", {
  for (run in list(c("A", "This study, ELEFAN run A"), c("D", "This study, ELEFAN run D"))) {
    i <- if (is.null(G01)) integer(0) else which(G01$run == run[1] & !is.na(suppressWarnings(as.numeric(G01$K))))
    if (!length(i)) next
    Lc <- as.numeric(G01$Linf[i[1]])
    if (is.na(row_starting(L01, "study", run[2]))) {
      chk("L01 this study", paste(run[2], "| row"), NA, 1, kind = "info", note = "not in L01 (run marked implausible in script 07)"); next
    }
    chk("L01 this study", paste(run[2], "| Linf (cm FL)"), l01(run[2], "Linf"), Lc, digits = 3)
    chk("L01 this study", paste(run[2], "| K"), l01(run[2], "K"), as.numeric(G01$K[i[1]]), digits = 3)
  }
})

step("this study: catch curve and length-weight carried over", {
  h <- if (is.null(H02)) NULL else H02[H02$analysis == "MAIN", ][1, ]
  pre <- "This study, catch curve"
  if (!is.null(h)) {
    for (nm in c("Z", "M", "F", "E")) {
      src <- c(Z = "Z", M = "M_main", F = "F_main", E = "E_main")[[nm]]
      chk("L01 this study", paste("catch curve |", nm), l01(pre, nm), as.numeric(h[[src]]), digits = 3)
    }
    chk("L01 this study", "catch curve | Lc50 (cm FL)", l01(pre, "Lc50"), as.numeric(h$L50_capture), digits = 3)
  }
  chk("L01 this study", "laboratory b (straight FL)", l01("This study, laboratory", "b"), CFG$LAB_LWR_SFL$b, digits = 3)
  chk("L01 this study", "observer b (single-fish records)", l01("This study, observer", "b"),
      if (is.null(W02)) NA else as.numeric(W02$b[1]), digits = 3)
})

save_checks()
