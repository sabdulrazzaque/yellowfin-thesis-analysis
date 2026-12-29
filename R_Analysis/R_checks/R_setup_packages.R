# =====================================================================================================
# R_setup_packages.R  -  run ONCE (and again only if R says packages are missing)
#
# Puts every R package the R scripts need into the R_Analysis project library (renv) and records the change.
#   1. activates the R_Analysis renv project (installs renv itself first if this R has none)
#   2. renv::restore(): installs the packages already recorded in renv.lock (no change to the record)
#   3. installs any package still missing (normal packages from CRAN; fishblicc from GitHub)
#   4. renv::snapshot(): records the new packages in renv.lock
#   5. writes a dated line per installed package to R_Analysis/PACKAGE_CHANGES_LOG.txt (maintenance record)
#
# Run in the R notebook (kernel R (YFT_envi)):   source("R_setup_packages.R")
# or in PowerShell:
#   Set-Location 'G:\Research_Projects\Mphil\R_Analysis\R_checks'
#   & 'C:\Program Files\R\R-4.6.2\bin\Rscript.exe' R_setup_packages.R
# Needs internet. fishblicc and rstan need Rtools on Windows (https://cran.r-project.org/bin/windows/Rtools/,
# the version that matches your R, e.g. Rtools 4.6 for R 4.6). Installing rstan can take 10-20 minutes.
# =====================================================================================================
R_PROJECT <- "G:/Research_Projects/Mphil/R_Analysis"
INSTALL_BLICC <- TRUE       # FALSE: skip fishblicc / rstan / posterior (BLICC, script R14, will then not run)

CORE  <- c("arrow", "jsonlite", "openxlsx", "readxl", "FSA", "TropFishR", "ggplot2", "MASS")   # R00_setup.R
FIGS  <- c("sf", "rnaturalearth", "rnaturalearthdata", "scales", "patchwork")                 # R06 maps, RF scripts
BLICC <- c("rstan", "posterior", "remotes")                                                    # R14 (+ fishblicc)
NEED  <- c(CORE, FIGS, if (INSTALL_BLICC) BLICC)
options(repos = c(CRAN = "https://cloud.r-project.org"))

# ---- 1. renv project
if (!dir.exists(R_PROJECT)) stop("Folder not found: ", R_PROJECT)
if (!requireNamespace("renv", quietly = TRUE)) {
  message("renv is not installed in this R - installing it")
  install.packages("renv")
}
if (file.exists(file.path(R_PROJECT, "renv", "activate.R"))) {
  renv::load(project = R_PROJECT)
} else {
  message("No renv project in ", R_PROJECT, " yet - creating one (bare)")
  renv::init(project = R_PROJECT, bare = TRUE, restart = FALSE)
  renv::load(project = R_PROJECT)
}
cat("Library used:\n ", paste(.libPaths(), collapse = "\n  "), "\n")

have <- function(p) requireNamespace(p, quietly = TRUE)
before <- NEED[!vapply(NEED, have, logical(1))]
cat("Missing before setup:", if (length(before)) paste(before, collapse = ", ") else "none", "\n")

# ---- 2. restore what renv.lock already records
if (file.exists(file.path(R_PROJECT, "renv.lock")) && length(before)) {
  cat("\nRestoring the packages recorded in renv.lock ...\n")
  tryCatch(renv::restore(project = R_PROJECT, prompt = FALSE),
           error = function(e) message("renv::restore stopped: ", conditionMessage(e), " - continuing with install"))
}

# ---- 3. install what is still missing
still <- NEED[!vapply(NEED, have, logical(1))]
if (length(still)) {
  cat("\nInstalling:", paste(still, collapse = ", "), "\n")
  renv::install(still, project = R_PROJECT, prompt = FALSE)
}
if (INSTALL_BLICC && !have("fishblicc")) {
  if (.Platform$OS.type == "windows" && !nzchar(Sys.which("make")))
    message("WARNING: Rtools not found (no 'make'). fishblicc and rstan need Rtools on Windows; install it, restart R, ",
            "and run this script again.")
  cat("\nInstalling fishblicc from GitHub (PaulAHMedley/fishblicc) ...\n")
  tryCatch(renv::install("PaulAHMedley/fishblicc", project = R_PROJECT, prompt = FALSE),
           error = function(e) message("fishblicc install failed: ", conditionMessage(e)))
}

# ---- 4. record and 5. log
installed_now <- setdiff(c(before, if (INSTALL_BLICC) "fishblicc"), NEED[!vapply(NEED, have, logical(1))])
installed_now <- installed_now[vapply(installed_now, have, logical(1))]
renv::snapshot(project = R_PROJECT, prompt = FALSE, type = "all")
if (length(installed_now)) {
  ver <- vapply(installed_now, function(p) as.character(utils::packageVersion(p)), character(1))
  cat(paste0(format(Sys.time(), "%Y-%m-%d %H:%M"), "  installed/restored  ", installed_now, " ", ver,
             "  (R_setup_packages.R; reason: R checks and BLICC, MPhil analysis)"),
      file = file.path(R_PROJECT, "PACKAGE_CHANGES_LOG.txt"), sep = "\n", append = TRUE)
}

# ---- final report
final <- c(NEED[NEED != "remotes"], if (INSTALL_BLICC) "fishblicc")
ok <- vapply(final, have, logical(1))
cat("\n", strrep("=", 70), "\nPackage check\n", sep = "")
print(data.frame(package = final, available = ifelse(ok, "yes", "NO")), row.names = FALSE)
if (all(ok)) {
  cat("\nAll packages ready. Restart the R kernel, then run the R notebook (Run All).\n")
} else {
  cat("\nStill missing:", paste(final[!ok], collapse = ", "),
      "\nRead the messages above (no internet? Rtools missing for rstan/fishblicc?).\n")
}
