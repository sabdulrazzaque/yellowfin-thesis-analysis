# =====================================================================================================
# R02_observer_coverage.R  -  checks Python script 02 (observer coverage and nominal CPUE per fishing day)
#
#   E01 / E02  vessels, trips, fishing days, sets, records and yellowfin catch by fishing season and calendar year
#   E03        fishing days by season and month (total)
#   E07 / E08  fishing days, sets and yellowfin by maritime zone and province
#   E11        nominal CPUE by fishing season: pooled kg and fish per fishing day, kg per set; vessel-season mean
#   Definitions as script 02: fishing day = vessel x date with fishing activity (all species); set = set_id.
# =====================================================================================================
source("R00_setup.R")
start_script("R02", "Observer coverage and nominal CPUE (Python script 02)")
obs <- load_observer(); yft <- obs$rec; lng <- obs$lng
allrec <- load_all_species()
fish <- allrec[allrec$is_fishing_activity, ]

summarise_by <- function(by_all, by_fish, by_yft, by_lng, levels_) {
  out <- list()
  for (lv in levels_) {
    ma <- by_all == lv & !is.na(by_all); mf <- by_fish == lv & !is.na(by_fish)
    my <- by_yft == lv & !is.na(by_yft); ml <- by_lng == lv & !is.na(by_lng)
    out[[as.character(lv)]] <- c(vessels = n_distinct(allrec$Reg_no[ma]), trips = n_distinct(allrec$trip_id[ma]),
      fishing_days = n_distinct(fish$fishing_day_id[mf]), sets = n_distinct(fish$set_id[mf]), records_all_species = sum(ma),
      yft_fishing_days = n_distinct(yft$fishing_day_id[my]), yft_records = sum(my),
      yft_fish_counted = sum(yft$TN_Count[my], na.rm = TRUE), yft_catch_kg = sum(yft$TW_kg[my], na.rm = TRUE),
      yft_fish_measured = sum(ml))
  }
  out
}
total_row <- function() c(vessels = n_distinct(allrec$Reg_no), trips = n_distinct(allrec$trip_id),
  fishing_days = n_distinct(fish$fishing_day_id), sets = n_distinct(fish$set_id), records_all_species = nrow(allrec),
  yft_fishing_days = n_distinct(yft$fishing_day_id), yft_records = nrow(yft), yft_fish_counted = sum(yft$TN_Count, na.rm = TRUE),
  yft_catch_kg = sum(yft$TW_kg, na.rm = TRUE), yft_fish_measured = nrow(lng))

step("E01 effort by fishing season", {
  E01 <- read_py("E01_effort_by_fishing_season")
  s <- summarise_by(allrec$fishing_season, fish$fishing_season, yft$fishing_season, lng$fishing_season,
                    sort(unique(na.omit(allrec$fishing_season))))
  s[["Total"]] <- total_row()
  tab <- list()
  for (lv in names(s)) {
    r <- s[[lv]]
    r[["pct_fishing_days_with_yft"]] <- 100 * r[["yft_fishing_days"]] / r[["fishing_days"]]
    for (nm in names(r)) chk("E01 by fishing season", paste(lv, nm), pyv(E01, nm, row = lv), r[[nm]], digits = 2)
    tab[[lv]] <- data.frame(fishing_season = lv, t(r))
  }
  save_r_table(do.call(rbind, tab), "R02_E01_effort_by_fishing_season")
})

step("E02 effort by calendar year", {
  E02 <- read_py("E02_effort_by_calendar_year")
  s <- summarise_by(allrec$year, fish$year, yft$year, lng$year, sort(unique(na.omit(allrec$year))))
  for (lv in names(s)) for (nm in c("vessels", "trips", "fishing_days", "sets", "yft_fish_counted", "yft_fish_measured"))
    chk("E02 by calendar year", paste(lv, nm), pyv(E02, nm, row = lv), s[[lv]][[nm]], digits = 2)
})

step("E03 fishing days by season and month", {
  E03 <- read_py("E03_fishing_days_season_by_month")
  fd <- tapply(fish$fishing_day_id, list(fish$fishing_season, fish$month), n_distinct)
  chk("E03 season x month", "total of all cells", if (is.null(E03)) NA else sum(as.matrix(E03[, -1]), na.rm = TRUE),
      sum(fd[, colnames(fd) %in% c(8:12, 1:5)], na.rm = TRUE))
})

for (zz in list(c("maritime_zone", "E07_effort_by_maritime_zone"), c("province", "E08_effort_by_province"))) {
  step(paste(zz[2]), {
    E <- read_py(zz[2]); v <- zz[1]
    if (!is.null(E) && v %in% names(allrec)) {
      for (lv in E[[1]]) {
        r <- c(fishing_days = n_distinct(fish$fishing_day_id[fish[[v]] %in% lv]), sets = n_distinct(fish$set_id[fish[[v]] %in% lv]),
               records_all_species = sum(allrec[[v]] %in% lv), yft_fish_counted = sum(yft$TN_Count[yft[[v]] %in% lv], na.rm = TRUE),
               yft_fish_measured = sum(lng[[v]] %in% lv))
        for (nm in names(r)) chk(zz[2], paste(lv, nm), pyv(E, nm, row = lv), r[[nm]])
      }
    }
  })
}

step("E11 nominal CPUE by fishing season", {
  E11 <- read_py("E11_nominal_cpue_by_fishing_season")
  key <- paste(fish$Reg_no, fish$fishing_season, sep = "||")
  ky <- paste(yft$Reg_no, yft$fishing_season, sep = "||")
  vs <- data.frame(key = unique(key[!is.na(fish$Reg_no) & !is.na(fish$fishing_season)]))
  vs$Reg_no <- sub("\\|\\|.*$", "", vs$key); vs$fishing_season <- sub("^.*\\|\\|", "", vs$key)
  vs$fishing_days <- as.numeric(tapply(fish$fishing_day_id, key, n_distinct)[vs$key])
  vs$sets <- as.numeric(tapply(fish$set_id, key, n_distinct)[vs$key])
  vs$yft_kg <- getv(tapply(yft$TW_kg, ky, sum, na.rm = TRUE), vs$key)
  vs$yft_fish <- getv(tapply(yft$TN_Count, ky, sum, na.rm = TRUE), vs$key)
  vs <- vs[vs$fishing_days > 0, ]
  vs$kg_per_fday <- vs$yft_kg / vs$fishing_days
  act <- tapply(vs$fishing_season, vs$Reg_no, n_distinct)
  core <- names(act)[act >= 4]
  for (grp in list(list("all vessels", vs), list(sprintf("core vessels (n = %d)", length(core)), vs[vs$Reg_no %in% core, ]))) {
    g <- grp[[2]]
    for (se in sort(unique(g$fishing_season))) {
      m <- g$fishing_season == se
      r <- c(vessels = n_distinct(g$Reg_no[m]), fishing_days = sum(g$fishing_days[m]), sets = sum(g$sets[m]),
             pooled_kg_per_fishing_day = sum(g$yft_kg[m]) / sum(g$fishing_days[m]),
             pooled_fish_per_fishing_day = sum(g$yft_fish[m]) / sum(g$fishing_days[m]),
             pooled_kg_per_set = sum(g$yft_kg[m]) / max(sum(g$sets[m]), 1),
             vessel_mean_kg_per_fishing_day = mean(g$kg_per_fday[m]))
      i <- if (is.null(E11)) integer(0) else which(E11$vessels_used == grp[[1]] & E11$fishing_season == se)
      for (nm in names(r)) chk("E11 nominal CPUE", paste(grp[[1]], se, nm), if (length(i)) E11[[nm]][i[1]] else NA, r[[nm]], digits = 2)
    }
  }
})

save_checks()
