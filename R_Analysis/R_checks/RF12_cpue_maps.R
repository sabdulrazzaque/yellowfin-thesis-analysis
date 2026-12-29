# =====================================================================================================
# RF12_cpue_maps.R  -  R versions of the figures and maps of Python script 12 (CPUE, IOTC grids, size categories)
#   C_F01-C_F06, C_M01-C_M10.  C_F05 uses the standardised CPUE fitted in R by R12_cpue.R.
# =====================================================================================================
source("RF_setup.R")
start_figs("RF12", "Figures and maps of script 12 (CPUE, IOTC grids, size categories)")
MIN_SETS_CELL <- 10; MIN_FISH_CELL <- 10
allrec <- load_all_species()
a <- allrec[allrec$is_fishing_activity & !is.na(allrec$Fishing_Date) & allrec$Fishing_Date >= as.Date(CFG$START_DATE) &
              allrec$Fishing_Date <= as.Date(CFG$END_DATE), ]
first_nn <- function(v) { v <- v[!is.na(v)]; if (length(v)) v[1] else NA }
ids <- unique(a$set_id)
f1 <- function(col) tapply(a[[col]], a$set_id, first_nn)[ids]
SETS <- data.frame(set_id = ids, trip_id = as.character(f1("trip_id")), fishing_season = as.character(f1("fishing_season")),
                   month = as.numeric(f1("month")), lat = as.numeric(f1("lat")), lon = as.numeric(f1("lon")),
                   maritime_zone = as.character(f1("maritime_zone")), Fishing_Date = as.Date(f1("Fishing_Date")))
SETS$yft_n <- getv(tapply(rec$TN_Count, rec$set_id, sum, na.rm = TRUE), ids)
SETS$yft_kg <- getv(tapply(rec$TW_kg, rec$set_id, sum, na.rm = TRUE), ids)
rec$TW_calc_R <- calc_catch_weight(rec, lng)$TW_calc_kg                       # length-based catch weight (sensitivity)
SETS$yft_kg_calc <- getv(tapply(rec$TW_calc_R, rec$set_id, sum, na.rm = TRUE), ids)
SZ <- cut(lng$FL_cm, CFG$SIZE_EDGES, right = FALSE, labels = CFG$SIZE_NAMES)
size_fill <- scale_fill_manual(values = setNames(SIZE_COL, CFG$SIZE_NAMES), name = "Size category (cm FL)")

per1000 <- function(g, B = 500, col = "yft_kg") {   # catch per 1,000 sets with a trip bootstrap CI
  set.seed(2026)
  do.call(rbind, lapply(sort(unique(na.omit(SETS[[g]]))), function(v) {
    s <- SETS[SETS[[g]] %in% v, ]; tr <- split(seq_len(nrow(s)), s$trip_id); y <- s[[col]]
    bt <- replicate(B, { i <- unlist(tr[sample(names(tr), length(tr), replace = TRUE)], use.names = FALSE); 1000 * sum(y[i]) / length(i) })
    data.frame(g = v, kg = 1000 * sum(y) / nrow(s), lo = stats::quantile(bt, 0.025), hi = stats::quantile(bt, 0.975), sets = nrow(s))
  }))
}
fig("C_F01_cpue_by_fishing_season", w = 7, h = 4, {
  d <- rbind(cbind(per1000("fishing_season"), what = "crew-reported weight"),
             cbind(per1000("fishing_season", col = "yft_kg_calc"), what = "length-based weight (sensitivity)"))
  ggplot(d, aes(g, kg / 1000, colour = what, shape = what, group = what)) +
    geom_point(size = 2.5, position = position_dodge(width = 0.3)) + geom_line(position = position_dodge(width = 0.3)) +
    geom_errorbar(aes(ymin = lo / 1000, ymax = hi / 1000), width = 0.2, position = position_dodge(width = 0.3)) +
    scale_colour_manual(values = c(C_BAR, "#f28e5b"), name = NULL) + scale_shape_manual(values = c(16, 15), name = NULL) +
    labs(x = "Fishing season (Aug-May)", y = "Yellowfin t per 1,000 sets", title = "Nominal yellowfin CPUE by fishing season (95% CI, trips resampled) (R)") + theme_yft
})
fig("C_F02_cpue_by_month", w = 7, h = 4, {
  d <- per1000("month"); d$g <- factor(month.abb[d$g], levels = MONTH_LAB)
  ggplot(d[!is.na(d$g), ], aes(g, kg / 1000)) + geom_col(fill = C_BAR, width = 0.6) + geom_errorbar(aes(ymin = lo / 1000, ymax = hi / 1000), width = 0.2) +
    labs(x = NULL, y = "Yellowfin t per 1,000 sets", title = "Nominal yellowfin CPUE by month (95% CI, trips resampled) (R)") + theme_yft
})
nsets <- table(SETS$fishing_season)
fig("C_F03_size_class_cpue_by_fishing_season", w = 7.5, h = 4, {
  d <- as.data.frame(xtabs(w_catch ~ fishing_season + SZ, data.frame(fishing_season = lng$fishing_season, SZ = SZ, w_catch = lng$w_catch)))
  d$per1000 <- 1000 * d$Freq / as.numeric(nsets[as.character(d$fishing_season)])
  ggplot(d, aes(fishing_season, per1000, fill = SZ)) + geom_col(width = 0.7) + size_fill +
    labs(x = "Fishing season (Aug-May)", y = "Fish per 1,000 sets (catch-weighted)", title = "Catch per 1,000 sets by size class and fishing season (R)") + theme_yft
})
fig("C_F04_juveniles_and_mature_per_set_by_season", w = 7, h = 4, {
  S <- seasons_of(lng$fishing_season)
  d <- do.call(rbind, lapply(S, function(s) { m <- lng$fishing_season == s; n <- as.numeric(nsets[s])
    data.frame(season = s, stage = c("juvenile", "mature"), v = 1000 * c(sum(lng$w_catch[m & lng$FL_cm < L50]), sum(lng$w_catch[m & lng$FL_cm >= L50])) / n,
               mfl = wmean(lng$FL_cm[m], lng$w_catch[m])) }))
  sc <- max(tapply(d$v, d$season, sum)) / max(d$mfl)
  ggplot(d, aes(season)) + geom_col(aes(y = v, fill = stage), width = 0.6) + juv_fill +
    geom_line(data = d[d$stage == "mature", ], aes(y = mfl * sc, group = 1), colour = "#333333") +
    geom_point(data = d[d$stage == "mature", ], aes(y = mfl * sc), colour = "#333333") +
    scale_y_continuous(name = "Fish per 1,000 sets", sec.axis = sec_axis(~ . / sc, name = "Catch-weighted mean FL (cm, line)")) +
    labs(x = "Fishing season (Aug-May)", title = "Catch rate of juvenile and mature yellowfin by fishing season (R)") + theme_yft
})
fig("C_F05_nominal_vs_standardised_cpue", w = 7, h = 4, src = "R standardised CPUE (R12)", {
  R13 <- tryCatch(utils::read.csv(file.path(R_TAB, "R12_C13_standardised_cpue.csv")), error = function(e) NULL)
  if (is.null(R13)) stop("run R12_cpue.R first (it fits the standardised CPUE in R)")
  d <- R13[R13$catch_unit == "kg", ]; mn <- mean(d$standardised_per_1000_sets)
  ggplot(d, aes(fishing_season, group = 1)) + geom_ribbon(aes(ymin = CI95_low / mn, ymax = CI95_high / mn), fill = C_BAR, alpha = 0.2, na.rm = TRUE) +
    geom_line(aes(y = standardised_per_1000_sets / mn, colour = "standardised (delta-lognormal)"), linewidth = 1) +
    geom_line(aes(y = nominal_per_1000_sets / mean(nominal_per_1000_sets), colour = "nominal"), linetype = 2) +
    geom_hline(yintercept = 1, linetype = 3) + scale_colour_manual(values = c(C_BAR, C_ACC), breaks = c("standardised (delta-lognormal)", "nominal"), name = NULL) +
    labs(x = "Fishing season (Aug-May)", y = "Relative CPUE (kg per set; mean = 1)", title = "Nominal and standardised yellowfin CPUE (delta-lognormal model) (R)") + theme_yft
})
fig("C_F06_size_categories_by_maritime_zone", w = 9, h = 0.6 * n_distinct(lng$maritime_zone) + 1.6, {
  d <- as.data.frame(xtabs(w_catch ~ zone + SZ, data.frame(zone = lng$maritime_zone, SZ = SZ, w_catch = lng$w_catch)))
  d$pct <- 100 * d$Freq / ave(d$Freq, d$zone, FUN = sum)
  ggplot(d, aes(pct, zone, fill = SZ)) + geom_col(width = 0.7) + size_fill +
    labs(x = "% of the catch (catch-weighted)", y = NULL, title = sprintf("Size categories of the yellowfin catch by maritime zone (juveniles < L50 = %.0f cm FL) (R)", L50)) + theme_yft
})

# ---------------------------------------------------------------- 1-degree and 5-degree maps
cell_tab <- function(deg) {
  s <- SETS[is.finite(SETS$lat), ]; s$clat <- floor(s$lat / deg) * deg + deg / 2; s$clon <- floor(s$lon / deg) * deg + deg / 2
  k <- paste(s$clat, s$clon)
  g <- data.frame(k = unique(k)); g$clat <- s$clat[match(g$k, k)]; g$clon <- s$clon[match(g$k, k)]
  g$sets <- as.numeric(table(k)[g$k]); g$kg <- as.numeric(tapply(s$yft_kg, k, sum)[g$k]); g$n <- as.numeric(tapply(s$yft_n, k, sum)[g$k])
  p <- lng[is.finite(lng$lat), ]; kp <- paste(floor(p$lat / deg) * deg + deg / 2, floor(p$lon / deg) * deg + deg / 2)
  g$fish_measured <- getv(table(kp), g$k)
  g$juv_raised <- vapply(g$k, function(x) sum(p$w_catch[kp == x & p$FL_cm < L50]), 0)
  g$raised <- vapply(g$k, function(x) sum(p$w_catch[kp == x]), 0)
  g$mean_FL <- vapply(g$k, function(x) if (any(kp == x)) wmean(p$FL_cm[kp == x], p$w_catch[kp == x]) else NA_real_, 0)
  g$pct_juv <- vapply(g$k, function(x) if (any(kp == x)) wshare(p$FL_cm[kp == x] < L50, p$w_catch[kp == x]) else NA_real_, 0)
  g
}
C1 <- cell_tab(1); C5 <- cell_tab(5)
tile1 <- function(d, col, sc, deg = 1) list(geom_tile(data = d, aes(clon, clat, fill = .data[[col]]), width = deg, height = deg, colour = "white", linewidth = 0.3), sc)
blues <- function(nm) scale_fill_distiller(palette = "Blues", direction = 1, name = nm)
oranges <- function(nm) scale_fill_distiller(palette = "YlOrBr", direction = 1, name = nm)
fig("C_M01_effort_sets_1deg", kind = "map", w = 8, h = 6.5, map_plot(tile1(C1, "sets", blues("Sets")), title = "Observed fishing effort: sets per 1-degree cell (all species) (R)"))
C1s <- C1[C1$sets >= MIN_SETS_CELL, ]; C1s$t1000 <- C1s$kg / C1s$sets; C1s$n1000 <- 1000 * C1s$n / C1s$sets
C1s$j1000 <- 1000 * C1s$juv_raised / C1s$sets
fig("C_M02_cpue_kg_1deg", kind = "map", w = 8, h = 6.5, map_plot(tile1(C1s, "t1000", oranges("t per\n1,000 sets")),
    title = sprintf("Yellowfin t per 1,000 sets, 1-degree cells (>= %d sets) (R)", MIN_SETS_CELL)))
fig("C_M03_cpue_numbers_1deg", kind = "map", w = 8, h = 6.5, map_plot(tile1(C1s, "n1000", oranges("fish per\n1,000 sets")),
    title = sprintf("Yellowfin per 1,000 sets (numbers), 1-degree cells (>= %d sets) (R)", MIN_SETS_CELL)))
fig("C_M04_juveniles_per_1000_sets_1deg", kind = "map", w = 8, h = 6.5, map_plot(tile1(C1s, "j1000", oranges("juveniles per\n1,000 sets")),
    title = sprintf("Juvenile yellowfin per 1,000 sets (catch-weighted), 1-degree cells (>= %d sets) (R)", MIN_SETS_CELL)))
C1f <- C1[C1$fish_measured >= MIN_FISH_CELL, ]
fig("C_M05_mean_FL_1deg", kind = "map", w = 8, h = 6.5, map_plot(tile1(C1f, "mean_FL", scale_fill_gradient2(low = "#d9772b", mid = "#f7f7f7",
    high = "#2f5f8f", midpoint = L50, limits = FL_LIM, oob = scales::squish, name = "Mean FL (cm)")),
    title = sprintf("Catch-weighted mean fork length, 1-degree cells (>= %d fish) (R)", MIN_FISH_CELL)))
fig("C_M06_pct_juveniles_1deg", kind = "map", w = 8, h = 6.5, map_plot(tile1(C1f, "pct_juv", scale_fill_gradient2(low = "#2f5f8f", mid = "#f7f7f7",
    high = "#d9772b", midpoint = 50, limits = c(0, 100), name = "% juveniles")),
    title = sprintf("%% juveniles (catch-weighted), 1-degree cells (>= %d fish) (R)", MIN_FISH_CELL)))
fig("C_M07_size_sampling_5deg", kind = "map", w = 8, h = 6.5, {
  d <- C5[C5$fish_measured > 0, ]; d$fpt <- d$fish_measured / (d$kg / 1000)
  map_plot(c(tile1(d, "fish_measured", blues("Fish measured"), deg = 5),
             list(geom_text(data = d, aes(clon, clat, label = sprintf("%s\n%.1f /t", format(fish_measured, big.mark = ","), fpt)), size = 2.6))),
           title = "Fish measured per 5-degree cell (IOTC size grid), with fish measured per tonne of catch (R)")
})
pie_layer <- function(cent, r_max = 1.6) {         # pies drawn as polygons: area ~ catch, wedges = size categories
  out <- list()
  for (j in seq_len(nrow(cent))) {
    pr <- as.numeric(unlist(cent[j, CFG$SIZE_NAMES])); pr[!is.finite(pr)] <- 0
    if (sum(pr) <= 0) next
    pr <- pr / sum(pr); r <- r_max * sqrt(cent$raised[j] / max(cent$raised, na.rm = TRUE))
    a0 <- 2 * pi * c(0, cumsum(pr))
    for (s in seq_along(pr)) if (pr[s] > 0) {
      th <- seq(a0[s], a0[s + 1], length.out = max(3, ceiling(60 * pr[s])))
      out[[length(out) + 1]] <- data.frame(id = paste(j, s), size = CFG$SIZE_NAMES[s],
                                           x = c(cent$x[j], cent$x[j] + r * sin(th) / cos(cent$y[j] * pi / 180), cent$x[j]),
                                           y = c(cent$y[j], cent$y[j] + r * cos(th), cent$y[j]))
    }
  }
  if (!length(out)) stop("no cells with measured fish to draw")
  d <- do.call(rbind, out); d$size <- factor(d$size, levels = CFG$SIZE_NAMES)
  list(geom_polygon(data = d, aes(x, y, group = id, fill = size), colour = "white", linewidth = 0.2), size_fill)
}
size_props <- function(key, keys, x, y) {
  m <- do.call(rbind, lapply(keys, function(k) { s <- !is.na(key) & key == k
    v <- vapply(CFG$SIZE_NAMES, function(c_) sum(lng$w_catch[s & SZ %in% c_]), 0)
    data.frame(k = k, t(v), raised = sum(lng$w_catch[s]), x = x[k], y = y[k], check.names = FALSE) }))
  m[m$raised > 0, ]
}
fig("C_M08_size_categories_5deg", kind = "map", w = 8.5, h = 7, {
  p <- is.finite(lng$lat); key <- ifelse(p, paste(floor(lng$lat / 5) * 5 + 2.5, floor(lng$lon / 5) * 5 + 2.5), NA)
  ks <- sort(unique(na.omit(key)))
  cent <- size_props(key, ks, setNames(as.numeric(sub("^.* ", "", ks)), ks), setNames(as.numeric(sub(" .*$", "", ks)), ks))
  map_plot(pie_layer(cent), title = "Size categories of the catch per 5-degree cell (IOTC size grid; catch-weighted; pie area ~ catch) (R)")
})
fig("C_M09_size_categories_by_maritime_zone", kind = "map", w = 8.5, h = 7, {
  z <- lng$maritime_zone; zs <- unique(na.omit(z))
  cx <- vapply(zs, function(v) wmean(lng$lon[z %in% v], lng$w_catch[z %in% v]), 0); cy <- vapply(zs, function(v) wmean(lng$lat[z %in% v], lng$w_catch[z %in% v]), 0)
  cent <- size_props(z, zs, setNames(cx, zs), setNames(cy, zs)); cent <- cent[is.finite(cent$x), ]
  map_plot(c(pie_layer(cent, 1.2), list(geom_text(data = cent, aes(x, y, label = k), vjust = 3.5, size = 2.6))),
           title = "Size categories of the catch by maritime zone (catch-weighted; pie at the zone's mean fishing position) (R)")
})
fig("C_M10_catch_by_quarter_1deg", kind = "map", w = 11, h = 9, {
  s <- SETS[is.finite(SETS$lat) & !is.na(SETS$Fishing_Date), ]
  s$q <- paste0("Q", (as.integer(format(s$Fishing_Date, "%m")) - 1) %/% 3 + 1, " (", c("Jan-Mar", "Apr-Jun", "Jul-Sep", "Oct-Dec")[(as.integer(format(s$Fishing_Date, "%m")) - 1) %/% 3 + 1], ")")
  s$clat <- floor(s$lat) + 0.5; s$clon <- floor(s$lon) + 0.5
  d <- aggregate(yft_kg ~ q + clat + clon, s, sum); d$t <- d$yft_kg / 1000
  map_plot(list(geom_tile(data = d[d$t > 0, ], aes(clon, clat, fill = t), width = 1, height = 1, colour = "white"),
                scale_fill_distiller(palette = "YlOrBr", direction = 1, transform = "sqrt", name = "Catch (t)"), facet_wrap(~q, ncol = 2)),
           title = "Observed yellowfin catch per 1-degree cell by calendar quarter, all years (IOTC catch grid) (R)")
})

save_figs()
