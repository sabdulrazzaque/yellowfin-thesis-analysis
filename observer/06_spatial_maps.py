"""
06_spatial_maps.py  -  Section 3.6.2 spatial patterns
  M01 fishing positions coloured by size class
  M02 record count per 0.5° grid cell (hotspots)
  M03 mean FL per 0.5° grid cell
  M04 share of fish below L50 per grid cell
  GPS sensitivity: T12b zones, T10b/T10c hotspot cells, M02b hotspot map without uncertain positions
Marine Regions layers (MARINE_REGIONS_DIR in cbop_config.py) drawn on every map: internal waters,
12 nm, 24 nm, EEZ / EEZ boundaries, ECS / ECS boundaries (needs geopandas).
  T12 fork length by maritime zone (internal waters, 12 nm, 24 nm, EEZ, high seas)
"""
import numpy as np
import pandas as pd
from scipy import stats
import importlib, cbop_config
importlib.reload(cbop_config)          # always use the latest cbop_config.py (Jupyter caches modules)
from cbop_config import *

rec, lng = load_clean()
pos = lng[lng["lat"].notna()].copy()
print(f"measured fish with valid position: {len(pos)} of {len(lng)}")

# Same map area for all maps: from all observed positions (all species)
allrec = load_all()
print("Map layers:")
layers = load_map_layers()
xlim, ylim = map_extent(allrec["lat"], allrec["lon"], layers)

def new_map(title):
    return base_map(layers, xlim, ylim, title)

# ---------------------------------------------------------------- M01 points by size class (ordinal -> one-hue ramp)
pos["size_class"] = pd.cut(pos["FL_cm"], SIZE_CLASSES, labels=SIZE_LABELS, right=False)
ramp = plt.get_cmap("Blues")(np.linspace(0.35, 1.0, len(SIZE_LABELS)))
fig, ax = new_map("Fishing positions of measured yellowfin, by size class")
jit = np.random.default_rng(2).normal(0, 0.015, (len(pos), 2))     # small jitter: many fish share a position
for lab, col in zip(SIZE_LABELS, ramp):
    s = pos["size_class"] == lab
    if s.any():
        ax.scatter(pos.loc[s, "lon"] + jit[s.values, 0], pos.loc[s, "lat"] + jit[s.values, 1], s=14, color=col,
                   edgecolor="white", linewidth=0.4, label=f"{lab} cm (n={s.sum()})", zorder=3)
layer_legend(ax)
ax.legend(title="Fork length", frameon=False, fontsize=8, loc="lower left")
savefig(fig, "M01_positions_by_size_class", MAP_DIR)

# ---------------------------------------------------------------- grid summaries
pos["cell_lon"] = np.floor(pos["lon"] / GRID_DEG) * GRID_DEG
pos["cell_lat"] = np.floor(pos["lat"] / GRID_DEG) * GRID_DEG
recs = rec[rec["lat"].notna()].copy()
recs["cell_lon"] = np.floor(recs["lon"] / GRID_DEG) * GRID_DEG
recs["cell_lat"] = np.floor(recs["lat"] / GRID_DEG) * GRID_DEG
grid = recs.groupby(["cell_lon", "cell_lat"]).agg(records=("row_id", "size"), sets=("set_id", "nunique"),
                                                  fish_counted=("TN_Count", "sum"))
grid = grid.join(pos.groupby(["cell_lon", "cell_lat"]).agg(
    fish_measured=("FL_cm", "size"), mean_FL=("FL_cm", "mean"), median_FL=("FL_cm", "median"),
    pct_below_L50=("FL_cm", lambda v: 100 * (v < L50).mean())))
save_table(grid.round(1), f"T10_grid_{GRID_DEG}deg_summary")

def grid_map(col, title, label, fname, min_fish=None, cmap="Blues"):
    g = grid.reset_index()
    if min_fish:
        g = g[g["fish_measured"] >= min_fish]
    lons = np.arange(xlim[0], xlim[1] + GRID_DEG, GRID_DEG)
    lats = np.arange(ylim[0], ylim[1] + GRID_DEG, GRID_DEG)
    Z = np.full((len(lats), len(lons)), np.nan)
    for _, r in g.iterrows():
        i = int(round((r.cell_lat - lats[0]) / GRID_DEG)); j = int(round((r.cell_lon - lons[0]) / GRID_DEG))
        if 0 <= i < len(lats) and 0 <= j < len(lons):
            Z[i, j] = r[col]
    fig, ax = new_map(title)
    m = ax.pcolormesh(np.append(lons, lons[-1] + GRID_DEG), np.append(lats, lats[-1] + GRID_DEG), Z,
                      cmap=cmap, edgecolor="white", linewidth=0.5, zorder=2)
    draw_layers(ax, layers, top=True)  # redraw land above the grid cells so cells never cover the coast
    layer_legend(ax)
    cb = fig.colorbar(m, ax=ax, shrink=0.75); cb.set_label(label); cb.outline.set_visible(False)
    savefig(fig, fname, MAP_DIR)

grid_map("records", f"Yellowfin catch records per {GRID_DEG}° cell", "Records", "M02_hotspot_records")
grid_map("mean_FL", f"Mean fork length per {GRID_DEG}° cell (cells with ≥5 fish)", "Mean FL (cm)",
         "M03_mean_FL_grid", min_fish=5)
grid_map("pct_below_L50", f"Share of fish below L50 = {L50:.0f} cm (cells with ≥5 fish)", "% fish < L50",
         "M04_pct_below_L50_grid", min_fish=5)

# Positions for QGIS (CSV with decimal degrees, EPSG:4326)
pos.drop(columns=["size_class"]).assign(size_class=pos["size_class"].astype(str)).to_csv(
    DAT_DIR / "cbop_yft_positions_for_QGIS.csv", index=False, encoding="utf-8-sig")
print("  saved", DAT_DIR / "cbop_yft_positions_for_QGIS.csv")

# ---------------------------------------------------------------- length by maritime zone
if lng["maritime_zone"].notna().any():
    t = lng.groupby("maritime_zone")["FL_cm"].apply(describe_fl).unstack()
    t = t.reindex([z for z in ZONE_ORDER + ["On land"] if z in t.index])
    t["pct_below_L50"] = lng.groupby("maritime_zone")["FL_cm"].apply(lambda v: 100 * (v < L50).mean())
    save_table(t.round(1), "T12_FL_by_maritime_zone")

# ---------------------------------------------------------------- GPS sensitivity (spatial summaries)
# Fish by maritime zone and 0.5° hotspot cells with all positions vs without records whose position
# contains an unresolved one-dot GPS value (flag_pos_uncertain, script 01).
unc = lng["flag_pos_uncertain"].astype(bool)
print(f"GPS sensitivity: {int(unc.sum())} of {len(lng)} measured fish have an uncertain position")
if lng["maritime_zone"].notna().any():
    rows = []
    for lab_, d_ in [("all positions", lng), ("without uncertain positions", lng[~unc])]:
        g_ = d_.groupby("maritime_zone")["FL_cm"]
        t_ = pd.DataFrame({"fish": g_.size(), "pct_of_fish": 100 * g_.size() / len(d_), "median_FL": g_.median(),
                           "mean_FL": g_.mean(), "pct_below_L50": g_.apply(lambda v: 100 * (v < L50).mean())})
        t_ = t_.reindex([z for z in ZONE_ORDER + ["On land"] if z in t_.index])
        t_.columns = pd.MultiIndex.from_product([[lab_], t_.columns])
        rows.append(t_)
    zs = pd.concat(rows, axis=1)
    zs.columns = [f"{a} | {b}" for a, b in zs.columns]
    zs["uncertain_fish_in_zone"] = lng[unc].groupby("maritime_zone").size().reindex(zs.index).fillna(0).astype(int)
    save_table(zs.round(1), "T12b_maritime_zone_gps_sensitivity")

r_ok = recs[~recs["flag_pos_uncertain"].astype(bool)] if "flag_pos_uncertain" in recs else recs
g_all = recs.groupby(["cell_lon", "cell_lat"]).size().rename("records_all")
g_ok = r_ok.groupby(["cell_lon", "cell_lat"]).size().rename("records_without_uncertain")
gc = pd.concat([g_all, g_ok], axis=1).fillna(0).astype(int)
gc["rank_all"] = gc["records_all"].rank(ascending=False, method="min").astype(int)
gc["rank_without_uncertain"] = gc["records_without_uncertain"].rank(ascending=False, method="min").astype(int)
gc = gc.sort_values("records_all", ascending=False)
save_table(gc, f"T10b_grid_{GRID_DEG}deg_gps_sensitivity")
top = 10
if len(gc) >= 2:
    overlap = len(set(gc.nlargest(top, "records_all").index) & set(gc.nlargest(top, "records_without_uncertain").index))
    rho = stats.spearmanr(gc["records_all"], gc["records_without_uncertain"]).correlation
    print(f"   top-{top} hotspot cells shared: {overlap} of {top}; Spearman rho of cell counts = {rho:.3f}")
    pd.Series({"cells": len(gc), f"top_{top}_cells_shared": overlap, "spearman_rho_cell_counts": round(rho, 3),
               "records_excluded": int(len(recs) - len(r_ok))}).to_frame("value").to_csv(
        TAB_DIR / "T10c_hotspot_gps_sensitivity_summary.csv", encoding="utf-8-sig")
    print("  saved", TAB_DIR / "T10c_hotspot_gps_sensitivity_summary.csv")

_grid_backup = grid
grid = r_ok.groupby(["cell_lon", "cell_lat"]).agg(records=("row_id", "size")).reset_index()
grid_map("records", f"Yellowfin catch records per {GRID_DEG}° cell, without uncertain positions (sensitivity)",
         "Records", "M02b_hotspot_records_without_uncertain_positions")
grid = _grid_backup
