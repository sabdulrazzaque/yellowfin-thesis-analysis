# =====================================================================================================
# RF01_quality_coverage_methods.R  -  R versions of the figures and maps of Python scripts 00, 01, 02 and 03
#   00  M00a_layer_panels, M00b_all_layers
#   01  QC_F02_within_day_records_and_raising, QC_digit_preference
#   02  F11, F12, F13, F17, M05, M06, M07
#   03  F15, F16
# =====================================================================================================
source("RF_setup.R")
start_figs("RF01", "Figures of scripts 00-03 (map layers, quality control, coverage, fishing methods)")
allrec <- load_all_species()
fish <- allrec[allrec$is_fishing_activity, ]
SEAS <- seasons_of(fish$fishing_season)

# ---------------------------------------------------------------- 00 map layers
fig("M00a_layer_panels", kind = "map", w = 11, h = 3.6 * ceiling(length(LAYERS) / 3), {
  ps <- lapply(LAYERS, function(L) {
    g <- ggplot()
    if (nrow(L$oth)) g <- g + geom_sf(data = L$oth, fill = NA, colour = "#c9c8c2", linewidth = 0.3)
    g <- g + geom_sf(data = L$pak, fill = if (L$geom == "poly") "#e3eefa" else NA, colour = C_BAR, linewidth = 0.4)
    g + coord_sf(xlim = EXT$x, ylim = EXT$y, expand = FALSE) +
      labs(title = sprintf("%s\n-> %s (%d used, %d neighbours)", L$name, L$label, nrow(L$pak), nrow(L$oth))) +
      theme_yft + theme(plot.title = element_text(size = 7), axis.text = element_text(size = 6))
  })
  patchwork::wrap_plots(ps, ncol = 3)
})
fig("M00b_all_layers", kind = "map", w = 8, h = 6.5, map_plot(title = "All map layers used (R)"))

# ---------------------------------------------------------------- 01 quality control
fig("QC_F02_within_day_records_and_raising", w = 10, h = 3.8, {
  rl <- tapply(lng$FL_cm, lng$row_id, mean)
  r <- rec[rec$row_id %in% names(rl) & !is.na(rec$TN_Count) & rec$TN_Count > 0, ]
  r$meanL <- as.numeric(rl[as.character(r$row_id)])
  nday <- table(r$fishing_day_id); r <- r[r$fishing_day_id %in% names(nday)[nday > 1], ]
  r$dm <- r$meanL - ave(r$meanL, r$fishing_day_id); r$tn_dm <- log(r$TN_Count) - ave(log(r$TN_Count), r$fishing_day_id)
  rho <- suppressWarnings(stats::cor(r$tn_dm, r$dm, method = "spearman"))
  a <- ggplot(r, aes(tn_dm, dm)) + geom_point(size = 0.8, alpha = 0.3, colour = C_BAR) + geom_hline(yintercept = 0, linetype = 3) +
    labs(x = "log TN_Count of record, minus the day's mean", y = "Record mean length minus day mean (cm)",
         title = sprintf("Records on the same vessel-day (Spearman rho = %.2f)", rho)) + theme_yft
  b <- ggplot(lng, aes(log10(raise_w_record))) + geom_histogram(bins = 40, fill = C_BAR, colour = "white") +
    labs(x = "log10 raising factor (fish represented by one measured fish)", y = "Measured fish",
         title = "Raising factors, record level") + theme_yft
  a + b
})
fig("QC_digit_preference", w = 5.5, h = 3.2, {
  dg <- round(lng$CFL_recorded_cm) %% 10; obs_ <- tabulate(dg + 1, 10)
  ggplot(data.frame(d = factor(0:9), p = 100 * obs_ / sum(obs_)), aes(d, p)) + geom_col(fill = C_BAR, width = 0.7) +
    geom_hline(yintercept = 10, linetype = 2) +
    labs(x = "Last digit of recorded length (cm, curved FL as measured)", y = "Measured fish (%)", title = "Digit preference in recorded lengths (R)") + theme_yft
})

# ---------------------------------------------------------------- 02 coverage
E <- data.frame(fishing_season = SEAS,
  fishing_days = vapply(SEAS, function(s) n_distinct(fish$fishing_day_id[fish$fishing_season %in% s]), 0),
  vessels = vapply(SEAS, function(s) n_distinct(allrec$Reg_no[allrec$fishing_season %in% s]), 0),
  trips = vapply(SEAS, function(s) n_distinct(allrec$trip_id[allrec$fishing_season %in% s]), 0))
fig("F11_effort_by_fishing_season", w = 7, h = 4, {
  ggplot(E, aes(fishing_season, fishing_days)) + geom_col(fill = C_BAR, width = 0.6) +
    geom_text(aes(label = sprintf("%d vessels\n%d trips", vessels, trips)), vjust = -0.3, size = 2.7) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
    labs(y = "Observed fishing days", title = "Observer coverage by fishing season (Aug-May) (R)") + lab_season() + theme_yft
})
fig("F12_fishing_days_season_month", w = 7.5, h = 0.5 * length(SEAS) + 1.4, {
  fd <- as.data.frame(as.table(tapply(fish$fishing_day_id, list(fish$fishing_season, fish$month), n_distinct)))
  names(fd) <- c("season", "month", "days"); fd$month <- factor(month.abb[as.integer(as.character(fd$month))], levels = MONTH_LAB)
  fd <- fd[!is.na(fd$month), ]
  ggplot(fd, aes(month, season, fill = days)) + geom_tile(colour = "white") + geom_text(aes(label = days), size = 2.8, na.rm = TRUE) +
    scale_fill_distiller(palette = "Blues", direction = 1, na.value = "white", name = "Fishing\ndays") +
    labs(x = NULL, y = NULL, title = "Fishing days observed, by fishing season and month (Jun-Jul closed) (R)") + theme_yft +
    theme(legend.position = "right", panel.grid = element_blank())
})
fig("F13_trip_timeline_by_vessel", w = 10, h = max(2.5, 0.28 * n_distinct(fish$Reg_no) + 1.2), {
  tr <- do.call(rbind, lapply(split(fish, fish$trip_id), function(d) data.frame(Reg_no = d$Reg_no[1],
          start = min(d$Fishing_Date, na.rm = TRUE), end = max(d$Fishing_Date, na.rm = TRUE) + 1)))
  tr <- tr[is.finite(tr$start), ]
  yrs <- as.integer(format(min(tr$start), "%Y")):as.integer(format(max(tr$end), "%Y"))
  closed <- data.frame(s = as.Date(paste0(yrs, "-06-01")), e = as.Date(paste0(yrs, "-08-01")))
  ggplot(tr) + geom_rect(data = closed, aes(xmin = s, xmax = e, ymin = -Inf, ymax = Inf), fill = "#eeeeee") +
    geom_segment(aes(x = start, xend = end, y = Reg_no, yend = Reg_no), linewidth = 2.2, colour = C_BAR) +
    labs(x = NULL, y = NULL, title = "Observed trips per vessel (grey bands = June-July closed season) (R)") + theme_yft +
    theme(axis.text.y = element_text(size = 6))
}, src = "R data (vessel numbers shown: keep this figure internal)")
fig("F17_nominal_cpue_by_fishing_season", w = 6.5, h = 3.6, {
  key <- paste(fish$Reg_no, fish$fishing_season, sep = "||")
  ky <- paste(rec$Reg_no, rec$fishing_season, sep = "||")
  vs <- data.frame(key = unique(key[!is.na(fish$Reg_no) & !is.na(fish$fishing_season)]))
  vs$Reg_no <- sub("\\|\\|.*$", "", vs$key); vs$season <- sub("^.*\\|\\|", "", vs$key)
  vs$fd <- as.numeric(tapply(fish$fishing_day_id, key, n_distinct)[vs$key]); vs$kg <- getv(tapply(rec$TW_kg, ky, sum, na.rm = TRUE), vs$key)
  act <- tapply(vs$season, vs$Reg_no, n_distinct); core <- names(act)[act >= 4]
  agg <- function(v, lab) { a <- aggregate(cbind(kg, fd) ~ season, v, sum); a$cpue <- a$kg / a$fd; a$group <- lab; a }
  d <- rbind(agg(vs, "all vessels"), if (length(core)) agg(vs[vs$Reg_no %in% core, ], sprintf("core vessels (n = %d)", length(core))))
  ggplot(d, aes(season, cpue, colour = group, group = group)) + geom_line(linewidth = 0.9) + geom_point(size = 2) +
    scale_colour_manual(values = c(C_BAR, C_ACC), name = NULL) + expand_limits(y = 0) +
    labs(y = "Yellowfin kg per fishing day", title = "Nominal yellowfin CPUE by fishing season (not standardised) (R)") + lab_season() + theme_yft
})
fpos <- fish[!is.na(fish$lat) & !duplicated(fish$fishing_day_id), ]
yday <- unique(rec$fishing_day_id)
fig("M05_fishing_days_grid", kind = "map", w = 7.5, h = 6.5, {
  gd <- CFG$GRID_DEG; ce <- grid_cells(fpos$lat, fpos$lon, gd)
  k <- paste(ce$clat, ce$clon); a <- data.frame(clat = ce$clat, clon = ce$clon, k = k)
  a <- aggregate(k ~ clat + clon, a, length); names(a)[3] <- "days"
  map_plot(list(geom_tile(data = a, aes(clon, clat, fill = days), width = gd, height = gd, colour = "white", linewidth = 0.2),
                scale_fill_distiller(palette = "Blues", direction = 1, name = "Fishing\ndays")),
           title = sprintf("Observed fishing days per %g-degree cell, %s to %s (R)", gd, SEAS[1], tail(SEAS, 1)))
})
fig("M06_fishing_days_by_season", kind = "map", w = 11, h = 3.9 * ceiling(length(SEAS) / 3), {
  d <- fpos; d$yft <- ifelse(d$fishing_day_id %in% yday, "fishing day with yellowfin", "fishing day without yellowfin")
  map_plot(list(geom_point(data = d, aes(lon, lat, colour = yft), size = 0.7),
                scale_colour_manual(values = c("fishing day with yellowfin" = C_BAR, "fishing day without yellowfin" = "#bcd7f0"), name = NULL),
                facet_wrap(~fishing_season, ncol = 3)), title = "Observed fishing days by fishing season (R)") +
    theme(legend.position = "bottom")
})
fig("M07_fishing_days_by_maritime_zone", kind = "map", w = 8.5, h = 6.5, {
  d <- fpos[!is.na(fpos$maritime_zone), ]
  zs <- c(CFG$ZONE_ORDER, "On land")[c(CFG$ZONE_ORDER, "On land") %in% d$maritime_zone]
  d$zone <- factor(d$maritime_zone, levels = zs)
  lab <- sprintf("%s (n=%d)", zs, as.numeric(table(d$zone)))
  map_plot(list(geom_point(data = d, aes(lon, lat, colour = zone), size = 0.9),
                scale_colour_manual(values = ZONE_COL[zs], labels = lab, name = "Fishing position in")),
           title = "Observed fishing days by maritime zone (R)")
})

# ---------------------------------------------------------------- 03 fishing methods
meth <- trimws(as.character(lng$Fishing_Method)); meth[is.na(meth) | meth == ""] <- "(blank)"
fig("F15_LF_by_fishing_method", w = 7, h = 3.8, {
  cnt <- sort(table(meth), decreasing = TRUE); ms <- names(cnt)[cnt >= 20]
  e <- make_edges(lng$FL_cm, BIN)
  d <- do.call(rbind, lapply(ms, function(m) data.frame(L = e[-length(e)], pct = lf_pct(lng$FL_cm[meth == m], NULL, e),
                                                        method = sprintf("%s (n = %s)", m, format(cnt[[m]], big.mark = ",")))))
  ggplot(d, aes(L, pct, colour = method)) + geom_step(linewidth = 0.9) +
    labs(x = "Fork length (cm)", y = "Fish (%)", colour = NULL, title = "Length frequency by fishing method (methods with >= 20 fish) (R)") + theme_yft
})
fig("F16_method_share_by_season", w = 7, h = 3.6, {
  tb <- prop.table(table(lng$fishing_season, meth), 1) * 100
  d <- as.data.frame(tb); names(d) <- c("season", "method", "pct")
  d <- d[d$method %in% names(sort(table(meth), decreasing = TRUE))[1:min(4, length(unique(meth)))], ]
  ggplot(d, aes(season, pct, colour = method, group = method)) + geom_line(linewidth = 0.9) + geom_point(size = 2) + ylim(0, 105) +
    labs(y = "Measured fish (%)", colour = NULL, title = "Share of measured fish by fishing method and fishing season (R)") + lab_season() + theme_yft
})

save_figs()
