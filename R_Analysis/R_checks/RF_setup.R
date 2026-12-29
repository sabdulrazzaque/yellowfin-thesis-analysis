# =====================================================================================================
# RF_setup.R  -  shared settings for the R figure scripts (RF01 ... RF12, RFL)
#
# The R figure scripts redraw every figure and map of the Python pipeline in R (ggplot2 / sf / TropFishR),
# with the SAME FILE NAMES as Python, so the two can be opened side by side:
#     Python: Output_Observers/figures, Output_Observers/maps, Output_Lab/Figures
#     R:      Output_R/figures, Output_R/maps
# Every quantity is recomputed in R from the cleaned data, except where a figure shows a Python-only analysis
# (for example the ELEFAN bootstrap of elefan_py or the GPS corrections of script 01): those are drawn in R from
# the Python table, and the figure index says so ("source" column).
# The figure index Output_R/validation/R_figures_index.xlsx lists every Python figure, the R file and its status.
# =====================================================================================================
source("R00_setup.R")
for (pk_ in c("sf", "rnaturalearth", "rnaturalearthdata", "scales", "patchwork"))
  if (!requireNamespace(pk_, quietly = TRUE)) stop("package ", pk_, " is not in the R_Analysis library")
suppressPackageStartupMessages(library(patchwork))
suppressMessages(sf::sf_use_s2(FALSE))

`%or%` <- function(a, b) if (is.null(a) || (length(a) == 1 && is.na(a))) b else a
C_BAR <- CFG$C_BAR %or% "#5b9bd5"; C_ACC <- CFG$C_ACCENT %or% "#f28e5b"
C_JUV <- CFG$C_JUV %or% "#f4a261"; C_MAT <- CFG$C_MAT %or% "#5b9bd5"
ZONE_COL <- unlist(CFG$ZONE_COL %or% list())
SIZE_COL <- CFG$SIZE_COL %or% c("#fee6c6", "#fdae6b", "#d9600f", "#9ecae1", "#2f5f8f")
WCOL <- unlist(CFG$WEIGHT_COL %or% list(catch = "#5b9bd5", unweighted = "#f28e5b"))
FL_LIM <- CFG$MAP_FL_LIMITS %or% c(45, 130)
PY_FIG <- CFG$FIG_DIR %or% file.path(PROJECT_ROOT, "Output_Observers", "figures")
PY_MAP <- CFG$MAP_DIR %or% file.path(PROJECT_ROOT, "Output_Observers", "maps")
PY_LABFIG <- CFG$LAB$FIG_DIR %or% file.path(PROJECT_ROOT, "Output_Lab", "Figures")
MONTH_ORDER <- c(8:12, 1:5); MONTH_LAB <- month.abb[MONTH_ORDER]
seasons_of <- function(v) sort(unique(v[!is.na(v)]), method = "radix")
L50_SFL <- CFG$L50                 # L50 is fork length (FL); old name kept

# ---------------------------------------------------------------- figure log (index of every figure)
.FIG <- new.env(); .FIG$rows <- list(); .FIG$id <- "RF"
start_figs <- function(id, title) {
  .FIG$id <- id; .FIG$rows <- list()
  cat("\n", strrep("=", 90), "\n", id, "  ", title, "\n", strrep("=", 90), "\n", sep = "")
}
# fig(): build and save one figure or map under the Python file name.
#   expr  = code that returns a ggplot / patchwork object, or a function() that draws with base graphics
#   kind  = "figure" or "map" (lab figures: "lab");  src = "R data" or "Python table: <name>"
fig <- function(name, expr, kind = "figure", w = 7, h = 4.5, src = "R data") {
  folder <- if (kind == "map") R_MAP else R_FIG
  pydir <- switch(kind, map = PY_MAP, lab = PY_LABFIG, PY_FIG)
  f <- file.path(folder, paste0(name, ".png"))
  status <- tryCatch({
    obj <- expr
    if (is.function(obj)) {
      grDevices::png(f, width = w, height = h, units = "in", res = 300)
      tryCatch(obj(), finally = grDevices::dev.off())
    } else if (is.null(obj)) {
      stop("nothing to draw (no data for this figure)")
    } else ggplot2::ggsave(f, obj, width = w, height = h, dpi = 300, bg = "white")
    cat("  saved Output_R/", basename(folder), "/", name, ".png\n", sep = "")
    "saved"
  }, error = function(e) {
    msg <- gsub("[[:cntrl:]]", " ", gsub("\033\\[[0-9;]*m", "", conditionMessage(e)))   # no colour codes in the workbook
    message("  FIGURE NOT MADE ", name, ": ", msg); paste("ERROR:", msg) })
  .FIG$rows[[length(.FIG$rows) + 1]] <- data.frame(
    script = .FIG$id, kind = kind, figure = name, source = src,
    python_file = file.exists(file.path(pydir, paste0(name, ".png"))), R_file = file.exists(f),
    status = if (startsWith(status, "ERROR")) "ERROR" else "SAVED", note = if (startsWith(status, "ERROR")) status else "")
  invisible(status)
}
save_figs <- function() {
  if (!length(.FIG$rows)) return(invisible())
  tab <- do.call(rbind, .FIG$rows)
  utils::write.csv(tab, file.path(R_VAL, paste0("figures_", .FIG$id, ".csv")), row.names = FALSE)
  cat(sprintf("\n%s: %d figures/maps saved, %d not made\n", .FIG$id, sum(tab$status == "SAVED"), sum(tab$status != "SAVED")))
  if (any(tab$status != "SAVED")) print(tab[tab$status != "SAVED", c("figure", "note")], row.names = FALSE)
}

# ---------------------------------------------------------------- common pieces
juv_fill <- scale_fill_manual(values = c(juvenile = C_JUV, mature = C_MAT), name = NULL,
                              labels = c(juvenile = "juvenile (< L50)", mature = "mature (>= L50)"))
lf_pct <- function(x, w = NULL, edges) { h <- hist_counts(x, edges, w); 100 * h / max(sum(h), 1e-12) }
lab_season <- function() labs(x = "Fishing season (Aug-May)")
pct_juv <- function(x, w) wshare(x < L50, w)
read_tab <- function(name) read_py(name)               # Python table (CSV in Output_Observers/tables)

# ---------------------------------------------------------------- map layers (as load_map_layers in cbop_config.py)
classify_layer <- function(name) {
  n <- tolower(name); t <- strsplit(n, "[^a-z0-9]+")[[1]]
  st <- function(w) any(startsWith(t, w))
  if (any(vapply(c("land", "coast", "countr", "admin", "adm", "gadm", "provinc", "district", "continent"), st, TRUE))) return("land")
  if (grepl("internal", n)) return("internal_waters")
  if (grepl("12nm|12_nm", n)) return("ts_12nm")
  if (grepl("24nm|24_nm", n)) return("cz_24nm")
  if ("ecs" %in% t && grepl("boundar", n)) return("ecs_boundaries")
  if ("ecs" %in% t) return("ecs")
  if (grepl("eez", n) && grepl("boundar", n)) return("eez_boundaries")
  if ("high" %in% t && grepl("seas", n)) return("high_seas")
  if (grepl("eez", n)) return("eez")
  "other"
}
LAYER_LABEL <- c(land = "Land", internal_waters = "Internal waters", ts_12nm = "Territorial sea (12 nm)",
                 cz_24nm = "Contiguous zone (24 nm)", ecs_boundaries = "ECS boundary", ecs = "Extended continental shelf",
                 eez_boundaries = "EEZ boundary", high_seas = "High seas", eez = "EEZ (200 nm)", other = "other layer")
LINE_TYPE <- c("EEZ (200 nm)" = "dashed", "EEZ boundary" = "dashed", "Territorial sea (12 nm)" = "solid",
               "Contiguous zone (24 nm)" = "dotted", "Extended continental shelf" = "dotdash", "ECS boundary" = "dotdash",
               "Internal waters" = "solid", "other layer" = "solid")
LINE_COL <- c("EEZ (200 nm)" = "#0b0b0b", "EEZ boundary" = "#0b0b0b", "Territorial sea (12 nm)" = "#52514e",
              "Contiguous zone (24 nm)" = "#52514e", "Extended continental shelf" = "#6250d6", "ECS boundary" = "#6250d6",
              "Internal waters" = "#5b9bd5", "other layer" = "#8a8984")

load_layers <- function() {
  bb <- CFG$LAYER_BBOX %or% c(48, -2, 78, 30)
  box <- sf::st_as_sfc(sf::st_bbox(c(xmin = bb[1], ymin = bb[2], xmax = bb[3], ymax = bb[4]), crs = sf::st_crs(4326)))
  files <- character(0)
  mr <- CFG$MARINE_REGIONS_DIR
  if (!is.null(mr) && nzchar(mr) && dir.exists(mr)) files <- list.files(mr, "\\.shp$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  land_shp <- CFG$LAND_SHP
  if (!is.null(land_shp) && length(land_shp) && !is.na(land_shp) && nzchar(land_shp) && file.exists(land_shp)) files <- c(files, land_shp)
  out <- list()
  for (f in files) {
    nm <- tools::file_path_sans_ext(basename(f))
    if (nm %in% (CFG$SKIP_LAYERS %or% character(0))) next
    kind <- if (!is.null(land_shp) && identical(normalizePath(f, mustWork = FALSE), normalizePath(land_shp, mustWork = FALSE))) "land" else classify_layer(nm)
    g <- tryCatch({
      x <- sf::st_read(f, wkt_filter = sf::st_as_text(box), quiet = TRUE)
      if (is.na(sf::st_crs(x))) sf::st_crs(x) <- 4326 else x <- sf::st_transform(x, 4326)
      x <- sf::st_zm(x); x[!sf::st_is_empty(x), ]
    }, error = function(e) NULL)
    if (is.null(g) || !nrow(g)) next
    gt <- if (any(grepl("POLYGON", sf::st_geometry_type(g)))) "poly" else if (any(grepl("LINE", sf::st_geometry_type(g)))) "line" else "point"
    pak <- g; oth <- g[0, ]; matched <- FALSE
    if (!(kind %in% c("land", "high_seas", "other"))) {
      txt <- apply(sf::st_drop_geometry(g), 1, function(r) paste(r, collapse = " "))
      hit <- grepl(CFG$PAK_PATTERN %or% "(?i:pakistan)|\\bPAK\\b", txt, perl = TRUE)
      if (any(hit)) { pak <- g[hit, ]; oth <- g[!hit, ]; matched <- TRUE }
    }
    out[[length(out) + 1]] <- list(name = nm, kind = kind, label = LAYER_LABEL[[kind]], geom = gt, pak = pak, oth = oth, matched = matched)
  }
  if (!any(vapply(out, function(L) L$kind == "land", TRUE))) {
    land <- tryCatch(rnaturalearth::ne_countries(scale = "medium", returnclass = "sf"), error = function(e) NULL)
    if (!is.null(land)) out[[length(out) + 1]] <- list(name = "Natural Earth countries", kind = "land", label = "Land", geom = "poly",
                                                       pak = land, oth = land[0, ], matched = FALSE)
  }
  cat(sprintf("  map layers: %d (%s)\n", length(out), paste(unique(vapply(out, function(L) L$label, "")), collapse = ", ")))
  out
}
map_extent <- function(lat, lon, layers = LAYERS, pad = 0.3) {
  ok <- is.finite(lat) & is.finite(lon)
  x0 <- min(lon[ok]); x1 <- max(lon[ok]); y0 <- min(lat[ok]); y1 <- max(lat[ok])
  for (L in layers) if (L$kind %in% c("eez", "eez_boundaries", "ecs", "ecs_boundaries", "cz_24nm", "ts_12nm", "internal_waters") && L$matched) {
    b <- sf::st_bbox(L$pak); x0 <- min(x0, b[["xmin"]]); y0 <- min(y0, b[["ymin"]]); x1 <- max(x1, b[["xmax"]]); y1 <- max(y1, b[["ymax"]])
  }
  bb <- CFG$LAYER_BBOX %or% c(48, -2, 78, 30)
  x0 <- max(x0, bb[1]); y0 <- max(y0, bb[2]); x1 <- min(x1, bb[3]); y1 <- min(y1, bb[4])
  list(x = c(floor(x0 - pad), ceiling(x1 + pad)), y = c(floor(y0 - pad), max(ceiling(y1 + pad), 25.8)))
}
# map_plot(): background fills, then the data layers, then zone limits on top, as draw_layers() in Python
map_plot <- function(data_layers = list(), ext = EXT, title = NULL, subtitle = NULL, layers = LAYERS, zone_legend = TRUE) {
  p <- ggplot()
  for (L in layers) {
    if (L$geom != "poly") next
    if (L$kind == "high_seas") p <- p + geom_sf(data = L$pak, fill = "#f2f2f0", colour = NA)
    if (L$kind == "ecs") p <- p + geom_sf(data = L$pak, fill = "#efeaff", colour = NA)
    if (L$kind == "internal_waters") p <- p + geom_sf(data = L$pak, fill = "#e3eefa", colour = NA)
  }
  for (dl in data_layers) p <- p + dl
  for (L in layers) if (L$kind == "land") p <- p + geom_sf(data = L$pak, fill = "#e8e6df", colour = "#9a988f", linewidth = 0.2)
  for (L in layers) {
    if (L$kind %in% c("land", "high_seas")) next
    if (nrow(L$oth)) p <- p + geom_sf(data = L$oth, fill = NA, colour = "#c9c8c2", linewidth = 0.3)
    p <- p + geom_sf(data = L$pak, aes(linetype = !!L$label), colour = LINE_COL[[L$label]], fill = NA, linewidth = 0.4,
                     show.legend = if (zone_legend) "line" else FALSE)
  }
  p + scale_linetype_manual(values = LINE_TYPE, name = "Maritime limits") +
    coord_sf(xlim = ext$x, ylim = ext$y, expand = FALSE, crs = sf::st_crs(4326), default_crs = sf::st_crs(4326)) +
    labs(x = NULL, y = NULL, title = title, subtitle = subtitle) + theme_yft +
    theme(legend.position = "right", panel.background = element_rect(fill = "#f7fafc"), panel.grid = element_line(colour = "#e6e6e6"))
}
grid_cells <- function(lat, lon, deg) data.frame(clat = floor(lat / deg) * deg + deg / 2, clon = floor(lon / deg) * deg + deg / 2)

# ---------------------------------------------------------------- data (loaded once per R session)
if (!exists("OBS") || is.null(OBS)) OBS <- load_observer()
lng <- OBS$lng; rec <- OBS$rec
if (!exists("LAYERS") || is.null(LAYERS)) LAYERS <- load_layers()
EXT <- map_extent(c(rec$lat, lng$lat), c(rec$lon, lng$lon))
