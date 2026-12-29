# =====================================================================================================
# run_all_R_checks.R  -  runs every R check in order and writes Output_R/validation/R_vs_Python_check.xlsx
#
# Before the first run (and after every rerun of Python script 01):  python export_for_R.py
#
# Run from PowerShell:
#   Set-Location 'G:\Research_Projects\Mphil\R_Analysis\R_checks'
#   & 'C:\Program Files\R\R-4.6.2\bin\Rscript.exe' run_all_R_checks.R
# or open run_R_checks.ipynb in VS Code with the kernel "R (YFT_envi)".
# A script that fails does not stop the others; its error is listed in the workbook.
# =====================================================================================================
here_ <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NULL)   # folder of this file
if (!is.null(here_)) setwd(here_)
if (!file.exists("R00_setup.R")) stop("Run this from the R_checks folder (where R00_setup.R is), e.g. setwd(...)")

# Order: numerical checks R01-R13 and RL, then the new BLICC analysis (R14), then the summary workbook (R99).
SCRIPTS <- c("R01_data_and_catch_weights.R", "R02_observer_coverage.R", "R03_fishing_methods.R",
             "R04_length_frequency.R", "R05_tests_and_length_model.R", "R06_maps.R", "R07_growth_elefan.R",
             "R07b_age_composition.R", "R08_length_weight.R", "R09_catch_curve_mortality.R", "R10_froese_indicators.R",
             "R11_literature_comparison.R", "R12_cpue.R", "R13_summary_consistency.R", "RL_lab_checks.R",
             "R14_blicc.R")   # BLICC: new analysis (R only); needs fishblicc + rstan; several minutes

# R copies of the Python figures (RF scripts, about 100 figures). They duplicate the Python figures, so they are
# OFF by default: the thesis figures come from Python. Set TRUE only to compare figures side by side.
RUN_R_FIGURES <- FALSE
if (RUN_R_FIGURES)
  SCRIPTS <- c(SCRIPTS, "RF01_quality_coverage_methods.R", "RF04_length_frequency.R", "RF05_tests.R",
               "RF06_spatial_maps.R", "RF07_growth_age.R", "RF08_10_weight_mortality_indicators.R",
               "RF11_literature.R", "RF12_cpue_maps.R", "RFL_lab_figures.R")
.t_start <- Sys.time()
for (.script_file in SCRIPTS) {
  .ok <- tryCatch({ source(.script_file, echo = FALSE); TRUE },
                  error = function(e) { message("\n*** ", .script_file, " stopped: ", conditionMessage(e)); FALSE })
  if (!.ok) {   # record the stop so it appears in the workbook
    id <- sub("_.*$", "", .script_file)
    try(utils::write.csv(data.frame(script = id, section = "(whole script)", item = "(script stopped)", python = NA, R = NA,
                                difference = NA, tolerance = NA, status = "ERROR", note = "see the console message"),
                     file.path(if (exists("R_CHK")) R_CHK else "G:/Research_Projects/Mphil/Output_R/checks",
                               paste0(id, "_checks.csv")), row.names = FALSE), silent = TRUE)
  }
}
source("R99_summary.R")
cat(sprintf("\nAll R checks finished in %.1f minutes.\n", as.numeric(difftime(Sys.time(), .t_start, units = "mins"))))

# ---------------------------------------------------------------- refresh two Python outputs that read R results
# Python script 11 (literature comparison, L_F01/L_F02) uses the TropFishR growth of R07, and script 13
# (Chapter4_summary, figure index) lists the R figures. Both ran before R, so they are run once more here.
REFRESH_PY <- TRUE
PY_EXE <- "G:/Research_Projects/Mphil/YFT_envi/Scripts/python.exe"
OBS_DIR <- "G:/Research_Projects/Mphil/Scripts_Observers"
if (REFRESH_PY && file.exists(PY_EXE) && dir.exists(OBS_DIR)) {
  for (s_ in c("11_literature_comparison.py", "13_chapter4_summary.py")) {
    cat("\nPython", s_, "(uses the R results) ...\n")
    out_ <- system2(PY_EXE, c("-c", shQuote(sprintf("import os, runpy; os.chdir(r'%s'); runpy.run_path('%s', run_name='__main__')",
                                                   OBS_DIR, s_))), stdout = TRUE, stderr = TRUE)
    cat(tail(out_, 5), sep = "\n")
  }
}

# Slides are not made here: run Scripts_Slides/run_slides.ipynb (or make_slides_R.py) after R.
