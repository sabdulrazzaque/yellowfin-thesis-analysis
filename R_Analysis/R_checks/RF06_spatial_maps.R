# =====================================================================================================
# RF06_spatial_maps.R  -  R versions of the maps of Python script 06
#   M00c study area, M01 positions by size class, M02 / M02b hotspot records, M03 mean FL, M04 % juveniles,
#   M_QC position checks (from Python table QC_02k), M08 landing ports
# =====================================================================================================
source("RF_setup.R")
start_figs("RF06", "Maps of script 06 (spatial)")
GD <- CFG$GRID_DEG
pos <- lng[is.finite(lng$lat) & is.finite(lng$lon), ]
recs <- rec[is.finite(rec$lat) & is.finite(rec$lon), ]

fl_scale <- scale_fill_gradient2(low = "#d9772b", mid = "#f7f7f7", high = "#2f5f8f", midpoint = L50, limits = FL_LIM,
                                 oob = scales::squish, name = sprintf("Mean FL (cm)\nwhite = L50 %.0f", L50))
juv_scale <- scale_fill_gradient2(low = "#2f5f8f", mid = "#f7f7f7", high = "#d9772b", midpoint = 50, limits = c(0, 100), name = "% juveniles")
cell_tiles <- function(df, col, fill_scale) list(geom_tile(data = df, aes(clon, clat, fill = .data[[col]]), width = GD, height = GD,
                                                           colour = "white", linewidth = 0.3), fill_scale)
cells_of <- function(r, p) {
  r$clon <- floor(r$lon / GD) * GD + GD / 2; r$clat <- floor(r$lat / GD) * GD + GD / 2
  p$clon <- floor(p$lon / GD) * GD + GD / 2; p$clat <- floor(p$lat / GD) * GD + GD / 2
  k <- paste(r$clon, r$clat); kp <- paste(p$clon, p$clat)
  g <- data.frame(k = unique(k)); g$clon <- r$clon[match(g$k, k)]; g$clat <- r$clat[match(g$k, k)]
  g$records <- as.numeric(table(k)[g$k]); g$fish_measured <- getv(table(kp), g$k)
  g$mean_FL_weighted <- vapply(g$k, function(x) if (any(kp == x)) wmean(p$FL_cm[kp == x], p$w_main[kp == x]) else NA_real_, 0)
  g$pct_below_L50 <- vapply(g$k, function(x) if (any(kp == x)) wshare(p$FL_cm[kp == x] < L50, p$w_main[kp == x]) else NA_real_, 0)
  g
}
G <- cells_of(recs, pos)

fig("M00c_study_area", kind = "map", w = 8, h = 6.5, {
  map_plot(list(geom_point(data = recs, aes(lon, lat, colour = sprintf("fishing position with yellowfin (n = %s)", format(nrow(recs), big.mark = ","))),
                           size = 0.5, alpha = 0.35),
                scale_colour_manual(values = C_BAR, name = NULL)),
           title = sprintf("Study area and fishing positions with yellowfin, %s to %s (R)", min(rec$fishing_season), max(rec$fishing_season)))
})
fig("M01_positions_by_size_class", kind = "map", w = 8.5, h = 6.5, {
  set.seed(2)
  p <- pos; p$size_class <- cut(p$FL_cm, CFG$SIZE_EDGES, right = FALSE, labels = CFG$SIZE_NAMES)
  p <- p[!is.na(p$size_class), ]; p <- p[order(p$size_class), ]
  p$lon <- p$lon + stats::rnorm(nrow(p), 0, 0.015); p$lat <- p$lat + stats::rnorm(nrow(p), 0, 0.015)
  n_ <- table(p$size_class)
  map_plot(list(geom_point(data = p, aes(lon, lat, fill = size_class), shape = 21, colour = "#52514e", stroke = 0.15, size = 1.3),
                scale_fill_manual(values = setNames(SIZE_COL, CFG$SIZE_NAMES), labels = sprintf("%s cm (n=%s)", names(n_), format(as.numeric(n_), big.mark = ",")),
                                  name = sprintf("Size category (cm FL)\nL50 = %.1f cm FL", L50))),
           title = "Fishing positions of measured yellowfin, by size category (R)")
})
fig("M02_hotspot_records", kind = "map", w = 8, h = 6.5,
    map_plot(cell_tiles(G, "records", scale_fill_distiller(palette = "Blues", direction = 1, name = "Records")),
             title = sprintf("Yellowfin catch records per %g-degree cell (R)", GD)))
fig("M02b_hotspot_records_without_uncertain_positions", kind = "map", w = 8, h = 6.5, {
  unc <- if ("flag_pos_uncertain" %in% names(recs)) recs$flag_pos_uncertain else rep(FALSE, nrow(recs))
  G2 <- cells_of(recs[!unc, ], pos)
  map_plot(cell_tiles(G2, "records", scale_fill_distiller(palette = "Blues", direction = 1, name = "Records")),
           title = sprintf("Yellowfin catch records per %g-degree cell, uncertain positions excluded (%d records) (R)", GD, sum(unc)))
})
fig("M03_mean_FL_grid", kind = "map", w = 8, h = 6.5,
    map_plot(cell_tiles(G[G$fish_measured >= 5, ], "mean_FL_weighted", fl_scale),
             title = sprintf("Catch-weighted mean fork length, %g-degree cells (>= 5 fish measured) (R)", GD)))
fig("M04_pct_below_L50_grid", kind = "map", w = 8, h = 6.5,
    map_plot(cell_tiles(G[G$fish_measured >= 5, ], "pct_below_L50", juv_scale),
             title = sprintf("%% juveniles (< L50 = %.0f cm FL), catch-weighted, %g-degree cells (>= 5 fish) (R)", L50, GD)))

qk <- read_tab("QC_02k_position_checks_and_corrections")
fig("M_QC_position_checks_and_corrections", kind = "map", w = 9, h = 7, src = "Python table QC_02k (the GPS corrections are made in Python script 01)", {
  if (is.null(qk)) stop("Python table QC_02k_position_checks_and_corrections not found")
  for (c_ in c("lat_corrected", "lon_corrected")) if (!(c_ %in% names(qk))) qk[[c_]] <- NA_real_
  q <- qk[!duplicated(qk[, intersect(c("Fishing_Date", "Reg_no", "lat_recorded", "lon_recorded"), names(qk))]), ]
  dec <- as.character(q$decision)
  q$type <- ifelse(startsWith(dec, "corrected"), "recorded (typing error)",
            ifelse(grepl("port / landing-site", dec, fixed = TRUE), "set to missing (port / landing-site position)",
            ifelse(startsWith(dec, "position set to missing"), "set to missing (no fix fits the track)",
            ifelse(startsWith(dec, "kept, flagged") | grepl("check sheet", dec, fixed = TRUE), "kept, flagged for checking on the datasheet",
                   "kept as recorded (consistent with the track)"))))
  cor <- q[startsWith(dec, "corrected") & !is.na(q$lat_corrected), ]
  ex <- list(x = range(c(q$lon_recorded, cor$lon_corrected, EXT$x), na.rm = TRUE) + c(-0.5, 0.5),
             y = range(c(q$lat_recorded, cor$lat_corrected, EXT$y), na.rm = TRUE) + c(-0.5, 0.5))
  n_ <- table(q$type); q$type_n <- sprintf("%s, %d", q$type, as.numeric(n_[q$type]))
  map_plot(list(geom_segment(data = cor, aes(x = lon_recorded, y = lat_recorded, xend = lon_corrected, yend = lat_corrected),
                             colour = "#8a8984", linewidth = 0.3, arrow = grid::arrow(length = grid::unit(0.08, "cm"))),
                geom_point(data = q, aes(lon_recorded, lat_recorded, colour = type_n), size = 1),
                geom_point(data = cor, aes(lon_corrected, lat_corrected, colour = sprintf("corrected (vessel track), %d", nrow(cor))), size = 1.2),
                scale_colour_manual(values = c("#d6604d", "#1a9850", "#9ecae1", "#2f5f8f", "#8a8984", "#bdbdbd"), name = NULL)),
           ext = ex, title = "Position checks against the vessel's own track (QC_02k) (R)")
})
fig("M08_landing_ports", kind = "map", w = 8.5, h = 4.6, {
  P <- as.data.frame(CFG$PORTS); P <- P[order(P$lon), ]; P$no <- seq_len(nrow(P))
  allrec <- load_all_species()
  tp <- if ("Port" %in% names(allrec)) tolower(trimws(as.character(allrec$Port[!duplicated(allrec$trip_id)]))) else character(0)
  P$trips <- vapply(P$name, function(nm) as.numeric(sum(grepl(tolower(strsplit(strsplit(nm, " \\(")[[1]][1], " ")[[1]][1]), tp, fixed = TRUE))), 0)
  P$key <- sprintf("%d  %s (%d trips)", P$no, P$name, P$trips)
  ex <- list(x = c(min(P$lon) - 0.6, max(P$lon) + 0.9), y = c(min(P$lat) - 0.9, max(P$lat) + 0.6))
  lays <- list(geom_point(data = P, aes(lon, lat, shape = key), size = 2.6, fill = "#2b2b2b", colour = "white"),
               geom_text(data = P, aes(lon, lat, label = no), vjust = -1, size = 3),
               scale_shape_manual(values = rep(24, nrow(P)), name = "Port (trips by recorded home port)"))
  if (!is.null(qk)) {
    pp <- qk[grepl("port / landing-site", as.character(qk$decision), fixed = TRUE), ]
    if (nrow(pp)) lays <- c(list(geom_point(data = pp, aes(lon_recorded, lat_recorded), shape = 15, colour = "#bdbdbd", size = 1.2)), lays)
  }
  map_plot(lays, ext = ex, title = "Main landing ports of the observed gillnet fleet (R)")
}, src = "R data; port positions from cbop_config.PORTS; port positions in data from QC_02k")

save_figs()
