# =====================================================================================================
# R99_summary.R  -  collects every check into one workbook: Output_R/validation/R_vs_Python_check.xlsx
#   Sheet "Summary"      number of checks by script and status
#   Sheet "To look at"   DIFFERENT, ERROR and NOT FOUND rows (empty = everything agreed)
#   Sheet "All checks"   every comparison, Python value next to the R value
#   Sheet "Session"      R version, package versions and the Python settings used (for the thesis appendix)
# =====================================================================================================
source("R00_setup.R")
files <- list.files(R_CHK, pattern = "_checks\\.csv$", full.names = TRUE)
if (!length(files)) stop("No check files in ", R_CHK, ": run the R check scripts first.")
all_ <- do.call(rbind, lapply(files, utils::read.csv, stringsAsFactors = FALSE))
lev <- c("MATCH", "DIFFERENT", "INFO", "NOT FOUND", "ERROR")
all_$status <- factor(all_$status, levels = lev)
summ <- as.data.frame.matrix(table(all_$script, all_$status))
summ <- cbind(script = rownames(summ), summ, total = rowSums(summ))
summ <- rbind(summ, data.frame(script = "ALL", t(colSums(summ[, -1])), check.names = FALSE))
look <- all_[all_$status %in% c("DIFFERENT", "ERROR", "NOT FOUND"), ]

pk <- c("arrow", "jsonlite", "openxlsx", "readxl", "FSA", "TropFishR", "ggplot2", "MASS", "renv")
sess <- data.frame(
  item = c("date", "R", "R library", paste("package", pk), "Python settings exported", "Python",
           "main growth", "L50 (cm FL)", "class width (cm FL)", "main weighting"),
  value = c(format(Sys.time(), "%Y-%m-%d %H:%M"), R.version.string, .libPaths()[1],
            vapply(pk, function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) "not installed"), ""),
            CFG$created, CFG$python_version, CFG$GROWTH_MAIN$source, CFG$L50, CFG$BIN_WIDTH, CFG$WEIGHT_LABEL))

wb <- openxlsx::createWorkbook()
hs <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#DDEBF7", border = "bottom")
add <- function(name, df, widths = "auto") {
  for (c_ in names(df)) if (is.character(df[[c_]]))           # colour codes / control characters break the xlsx file
    df[[c_]] <- gsub("[[:cntrl:]]", " ", gsub("\033\\[[0-9;]*m", "", df[[c_]]))
  openxlsx::addWorksheet(wb, name)
  openxlsx::writeData(wb, name, df, headerStyle = hs)
  openxlsx::freezePane(wb, name, firstRow = TRUE)
  openxlsx::setColWidths(wb, name, cols = seq_len(ncol(df)), widths = widths)
}
add("Summary", summ)
add("To look at", if (nrow(look)) look else data.frame(result = "No differences, errors or missing values."))
add("All checks", all_)
add("Session", sess)
# figure index: every Python figure and map, and the R version made by the RF scripts
ff <- list.files(R_VAL, pattern = "^figures_.*\\.csv$", full.names = TRUE)
FIGS <- if (length(ff)) do.call(rbind, lapply(ff, utils::read.csv, stringsAsFactors = FALSE)) else NULL
py_dirs <- c(figure = CFG$FIG_DIR %||% "", map = CFG$MAP_DIR %||% "", lab = CFG$LAB$FIG_DIR %||% "")
py_all <- do.call(rbind, lapply(names(py_dirs), function(k) {
  f <- if (nzchar(py_dirs[[k]]) && dir.exists(py_dirs[[k]])) list.files(py_dirs[[k]], pattern = "\\.png$") else character(0)
  if (length(f)) data.frame(kind = k, figure = sub("\\.png$", "", f)) else NULL }))
if (!is.null(py_all)) {
  miss <- py_all[!(py_all$figure %in% FIGS$figure), ]
  if (nrow(miss)) FIGS <- rbind(FIGS, data.frame(script = "-", kind = miss$kind, figure = miss$figure, source = "-", python_file = TRUE,
                                                 R_file = FALSE, status = "NO R VERSION", note = "Python figure not redrawn in R"))
}
if (!is.null(FIGS)) {
  add("Figures", FIGS[order(FIGS$status != "SAVED", FIGS$script, FIGS$figure), ])
  cat(sprintf("Figures and maps: %d saved in R, %d not made, %d Python figures without an R version\n",
              sum(FIGS$status == "SAVED"), sum(FIGS$status == "ERROR"), sum(FIGS$status == "NO R VERSION")))
}
for (sh in c("To look at", "All checks")) {
  st <- all_$status
  if (sh == "To look at") st <- look$status
  if (!length(st)) next
  col <- which(names(all_) == "status")
  for (s in c("MATCH", "DIFFERENT", "ERROR", "INFO", "NOT FOUND")) {
    rows <- which(st == s) + 1
    if (length(rows)) openxlsx::addStyle(wb, sh, openxlsx::createStyle(fgFill = c(MATCH = "#E2EFDA", DIFFERENT = "#F8CBAD",
      ERROR = "#FF9999", INFO = "#EDEDED", `NOT FOUND` = "#FFF2CC")[[s]]), rows = rows, cols = col, gridExpand = TRUE)
  }
}
out <- file.path(R_VAL, "R_vs_Python_check.xlsx")
openxlsx::saveWorkbook(wb, out, overwrite = TRUE)
utils::write.csv(summ, file.path(R_VAL, "R_vs_Python_summary.csv"), row.names = FALSE)
writeLines(c(paste("R checks run:", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
             utils::capture.output(utils::sessionInfo())), file.path(R_VAL, "R_session_info.txt"))
cat("saved Output_R/validation/R_vs_Python_summary.csv and R_session_info.txt\n")
cat("\n", strrep("=", 90), "\nR vs Python check\n", strrep("=", 90), "\n", sep = "")
print(summ, row.names = FALSE)
cat("\nsaved", out, "\n")
if (nrow(look)) cat("\nOpen the sheet 'To look at' for the", nrow(look), "rows that need attention.\n") else
  cat("\nEvery comparable result agrees between R and Python.\n")
