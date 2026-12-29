# =====================================================================================================
# R06_maps.R  -  checks Python script 06 (spatial tables) and draws R maps of the catch-weighted size composition
#
#   Checks: T10 (0.5-degree hotspot cells: records, fish measured, mean and catch-weighted mean FL, % juveniles),
#   T12 (fork length by maritime zone), T10c (hotspot ranking with and without uncertain GPS positions).
#
#   Per 1-degree cell (the IOTC catch-and-effort grid): fish measured, catch-weighted mean curved fork length,
#   % juveniles (< L50, catch-weighted). Same colour logic as the Python maps: orange = juvenile, blue = mature,
#   white at L50 (mean length) or at 50% (juveniles); mean length scale as MAP_FL_LIMITS in Python (45-130 cm FL).
#   Land from Natural Earth (rnaturalearth, offline data); maritime-zone lines from the Marine Regions folder used
#   by the Python maps (if it can be read). Cells with fewer than MIN_FISH_CELL measured fish are not coloured.
# =====================================================================================================
source("R00_setup.R")
start_script("R06", "Spatial tables and maps (Python script 06)")
for (pk_ in c("sf", "rnaturalearth", "rnaturalearthdata", "scales"))
  if (!requireNamespace(pk_, quietly = TRUE)) stop("package ", pk_, " is not in the R_Analysis library")
obs <- load_observer(); lng <- obs$lng; rec <- obs$rec
MIN_FISH_CELL <- 10
FL_LIMITS <- CFG$MAP_FL_LIMITS
XL <- range(lng$lon, na.rm = TRUE) + c(-1, 1); YL <- range(lng$lat, na.rm = TRUE) + c(-1, 1)   # map area
LAND <- NULL; ZONES <- NULL; CELLS <- NULL

step("T10 hotspot cells (0.5 degree)", {
  GD <- CFG$GRID_DEG
  T10 <- read_py(paste0("T10_grid_", GD, "deg_summary"))
  rs <- rec[!is.na(rec$lat), ]; ps <- lng[!is.na(lng$lat), ]
  rk <- paste(floor(rs$lon / GD) * GD, floor(rs$lat / GD) * GD)
  pk <- paste(floor(ps$lon / GD) * GD, floor(ps$lat / GD) * GD)
  cells <- sort(unique(rk))
  R10 <- data.frame(cell = cells, records = as.numeric(table(rk)[cells]),
                    sets = as.numeric(tapply(rs$set_id, rk, n_distinct)[cells]),
                    fish_counted = as.numeric(tapply(rs$TN_Count, rk, sum, na.rm = TRUE)[cells]),
                    fish_measured = getv(table(pk), cells))
  R10$mean_FL <- vapply(cells, function(k) if (any(pk == k)) mean(ps$FL_cm[pk == k]) else NA_real_, 0)
  R10$mean_FL_weighted <- vapply(cells, function(k) if (any(pk == k)) wmean(ps$FL_cm[pk == k], ps$w_main[pk == k]) else NA_real_, 0)
  R10$pct_below_L50 <- vapply(cells, function(k) if (any(pk == k)) wshare(ps$FL_cm[pk == k] < L50, ps$w_main[pk == k]) else NA_real_, 0)
  save_r_table(R10, paste0("R06_T10_grid_", GD, "deg_summary"))
  if (!is.null(T10)) {
    pyk <- paste(as.numeric(T10$cell_lon), as.numeric(T10$cell_lat))
    i <- match(R10$cell, pyk)
    chk("T10 hotspot cells", "number of cells", nrow(T10), nrow(R10))
    for (nm in c("records", "sets", "fish_counted", "fish_measured", "mean_FL", "mean_FL_weighted", "pct_below_L50"))
      chk("T10 hotspot cells", paste("largest |difference| over cells:", nm), 0,
          max(abs(as.numeric(T10[[nm]][i]) - R10[[nm]]), na.rm = TRUE), tol = 0.051)
  }
})

step("T12 fork length by maritime zone", {
  T12 <- read_py("T12_FL_by_maritime_zone")
  if (!is.null(T12)) for (z in T12[[1]]) {
    x <- lng$FL_cm[lng$maritime_zone %in% z]; w <- lng$w_main[lng$maritime_zone %in% z]
    r <- c(n = length(x), mean = mean(x), median = stats::median(x), pct_below_L50 = wshare(x < L50, w))
    for (nm in names(r)) chk("T12 by maritime zone", paste(z, nm), pyv(T12, nm, row = z), r[[nm]], digits = 1)
  }
})

step("T10c hotspot ranking without uncertain positions", {
  T10c <- read_py("T10c_hotspot_gps_sensitivity_summary")
  GD <- CFG$GRID_DEG
  rs <- rec[!is.na(rec$lat), ]
  rk <- paste(floor(rs$lon / GD) * GD, floor(rs$lat / GD) * GD)
  unc <- if ("flag_pos_uncertain" %in% names(rs)) rs$flag_pos_uncertain else rep(FALSE, nrow(rs))
  a <- table(rk); b <- getv(table(rk[!unc]), names(a))
  rho <- suppressWarnings(stats::cor(as.numeric(a), b, method = "spearman"))
  chk("T10c GPS sensitivity", "cells", pyv(T10c, "value", row = "cells"), length(a))
  chk("T10c GPS sensitivity", "records excluded (uncertain position)", pyv(T10c, "value", row = "records_excluded"), sum(unc))
  chk("T10c GPS sensitivity", "Spearman rho of cell counts", pyv(T10c, "value", row = "spearman_rho_cell_counts"), rho, digits = 3)
})

step("1-degree cell table", {
  d <- lng[is.finite(lng$lat) & is.finite(lng$lon), ]
  d$cell_lat <- floor(d$lat) + 0.5; d$cell_lon <- floor(d$lon) + 0.5
  key <- paste(d$cell_lat, d$cell_lon)
  CELLS <- do.call(rbind, lapply(split(d, key), function(s) data.frame(
    lat = s$cell_lat[1], lon = s$cell_lon[1], fish_measured = nrow(s), vessels = length(unique(s$Reg_no)),
    raised_fish = sum(s$w_catch), mean_FL_catch_weighted = wmean(s$FL_cm, s$w_catch),
    pct_juvenile_catch_weighted = wshare(s$FL_cm < L50, s$w_catch), mean_FL_unweighted = mean(s$FL_cm))))
  CELLS <- CELLS[order(CELLS$lat, CELLS$lon), ]
  save_r_table(CELLS, "R06_size_by_1deg_cell")
  cat(sprintf("  %d fish with a position in %d cells (%d cells with >= %d fish)\n", nrow(d), nrow(CELLS),
              sum(CELLS$fish_measured >= MIN_FISH_CELL), MIN_FISH_CELL))
  chk("1-degree cells", "fish with a position (R) vs all measured fish", nrow(lng), nrow(d), kind = "info",
      note = "fish without a usable position are not mapped")
})

step("base layers (land, maritime zones)", {
  suppressMessages(sf::sf_use_s2(FALSE))
  LAND <- tryCatch(rnaturalearth::ne_countries(scale = "medium", returnclass = "sf"),
                   error = function(e) { message("  no land layer: ", conditionMessage(e)); NULL })
  ZONES <- NULL
  mr <- CFG$MARINE_REGIONS_DIR
  if (!is.null(mr) && dir.exists(mr)) {
    shp <- list.files(mr, pattern = "\\.shp$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
    nm <- tolower(tools::file_path_sans_ext(basename(shp)))
    use <- (grepl("eez", nm) & grepl("boundar", nm)) | grepl("12nm|12_nm|24nm|24_nm", nm) | (grepl("ecs", nm) & grepl("boundar", nm))
    use <- use & !(nm %in% tolower(CFG$SKIP_LAYERS))
    box <- sf::st_as_text(sf::st_as_sfc(sf::st_bbox(c(xmin = XL[1] - 2, ymin = YL[1] - 2, xmax = XL[2] + 2, ymax = YL[2] + 2),
                                                    crs = sf::st_crs(4326))))
    parts <- list()
    for (j in which(use)) {
      z <- tryCatch(sf::st_read(shp[j], wkt_filter = box, quiet = TRUE), error = function(e) NULL)
      if (!is.null(z) && nrow(z)) {
        z <- sf::st_transform(sf::st_zm(z), 4326)
        parts[[length(parts) + 1]] <- sf::st_sf(layer = ifelse(grepl("12nm|12_nm", nm[j]), "12 nm", ifelse(grepl("24nm|24_nm", nm[j]), "24 nm",
                                                       ifelse(grepl("ecs", nm[j]), "ECS boundary", "EEZ boundary"))),
                                                geometry = sf::st_geometry(z))
      }
    }
    if (length(parts)) ZONES <- do.call(rbind, parts)
    cat(sprintf("  maritime-zone layers read: %d\n", length(parts)))
  } else cat("  Marine Regions folder not found: maps drawn without maritime zones\n")
})

base_map <- function(p, title, sub = NULL) {
  if (!is.null(LAND)) p <- p + geom_sf(data = LAND, fill = "#e8e6df", colour = "#9a988f", linewidth = 0.2, inherit.aes = FALSE)
  if (!is.null(ZONES)) p <- p + geom_sf(data = ZONES, aes(linetype = layer), colour = "#0b0b0b", fill = NA, linewidth = 0.35,
                                        inherit.aes = FALSE) +
    scale_linetype_manual(values = c("EEZ boundary" = "dashed", "12 nm" = "solid", "24 nm" = "dotted", "ECS boundary" = "dotdash"),
                          name = NULL)
  p + coord_sf(xlim = XL, ylim = YL, expand = FALSE, crs = sf::st_crs(4326), default_crs = sf::st_crs(4326)) +
    labs(x = NULL, y = NULL, title = title, subtitle = sub) + theme_yft +
    theme(legend.position = "right", panel.background = element_rect(fill = "#f4f8fb"))
}

step("maps", {
  C10 <- CELLS[CELLS$fish_measured >= MIN_FISH_CELL, ]
  sub_ <- sprintf("1-degree cells with >= %d measured fish; %s", MIN_FISH_CELL,
                  if (identical(CFG$WEIGHTING_MAIN, "catch")) "catch-weighted" else "unweighted")
  p <- ggplot() + geom_tile(data = CELLS, aes(lon, lat, fill = fish_measured), width = 1, height = 1, colour = "white", linewidth = 0.2) +
    scale_fill_distiller(palette = "Blues", direction = 1, transform = "log10", name = "Fish\nmeasured")
  save_map(base_map(p, "Size sampling: fish measured per 1-degree cell (R)"), "R06_M01_fish_measured_1deg")

  p <- ggplot() + geom_tile(data = C10, aes(lon, lat, fill = mean_FL_catch_weighted), width = 1, height = 1, colour = "white", linewidth = 0.2) +
    scale_fill_gradient2(low = "#d9772b", mid = "#f7f7f7", high = "#2f5f8f", midpoint = L50, limits = FL_LIMITS,
                         oob = scales::squish, name = "Mean FL\n(cm)")
  save_map(base_map(p, sprintf("Mean fork length per 1-degree cell, white = L50 (%.1f cm FL) (R)", L50), sub_),
           "R06_M02_mean_length_1deg")

  p <- ggplot() + geom_tile(data = C10, aes(lon, lat, fill = pct_juvenile_catch_weighted), width = 1, height = 1, colour = "white", linewidth = 0.2) +
    scale_fill_gradient(low = "#fde9d3", high = "#a0470f", limits = c(70, 100), oob = scales::squish,
                        name = "% juveniles\n(< L50)")    # as Python M04/C_M06: 70-100 %, so cells differ
  save_map(base_map(p, "Juveniles (% of the catch below L50) per 1-degree cell (R)", sub_), "R06_M03_pct_juveniles_1deg")

  pts <- lng[is.finite(lng$lat) & is.finite(lng$lon), ]
  se <- CFG$SIZE_EDGES; se[1] <- -Inf; se[length(se)] <- Inf
  pts$size_class <- factor(cut(pts$FL_cm, se, right = FALSE, labels = CFG$SIZE_NAMES), levels = CFG$SIZE_NAMES)
  p <- ggplot() + geom_point(data = pts[order(pts$FL_cm), ], aes(lon, lat, colour = size_class), size = 0.6, alpha = 0.6) +
    scale_colour_manual(values = c("#fee6c6", "#fdae6b", "#d9600f", "#9ecae1", "#2f5f8f"), name = "FL (cm)",
                        guide = guide_legend(override.aes = list(size = 2.5, alpha = 1)))
  save_map(base_map(p, "Measured fish by size category (R)"), "R06_M04_fish_by_size_category")
})

save_checks()
