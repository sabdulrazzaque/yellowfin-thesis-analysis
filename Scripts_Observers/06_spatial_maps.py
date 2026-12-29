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

# ---------------------------------------------------------------- M01 points by size category (standard categories:
# juveniles warm colours, mature blues; the same colours as C_F03, C_F06, C_M08 and C_M09)
pos["size_class"] = pd.cut(pos["FL_cm"], SIZE_EDGES, labels=SIZE_NAMES, right=False)
ramp = SIZE_COL
fig, ax = new_map("Fishing positions of measured yellowfin, by size category")
jit = np.random.default_rng(2).normal(0, 0.015, (len(pos), 2))     # small jitter: many fish share a position
# 5 Dec 2026 review: drawing the large classes last put them on top, so the map looked dominated by >= 130 cm fish
# (a few hundred of ~21,000). All fish are now drawn in one random order, so each colour shows in proportion.
_col = dict(zip(SIZE_NAMES, ramp))
_ord = np.random.default_rng(3).permutation(len(pos))
_c = pos["size_class"].astype(str).map(_col).to_numpy()[_ord]
_ok = pd.notna(_c)
ax.scatter((pos["lon"].to_numpy() + jit[:, 0])[_ord][_ok], (pos["lat"].to_numpy() + jit[:, 1])[_ord][_ok], s=14,
           c=list(_c[_ok]), edgecolor="#52514e", linewidth=0.25, zorder=3)
for lab, col in zip(SIZE_NAMES, ramp):     # legend entries (with the number of fish)
    n_ = int((pos["size_class"] == lab).sum())
    if n_:
        ax.scatter([], [], s=14, color=col, edgecolor="#52514e", linewidth=0.25, label=f"{lab} cm (n={n_:,})")
layer_legend(ax)
ax.legend(title=f"Size category (cm FL)\nL50 = {L50:.1f} cm FL", frameon=True, facecolor="white", edgecolor="none", framealpha=0.9, fontsize=7,
          title_fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1), borderaxespad=0)
savefig(fig, "M01_positions_by_size_class", MAP_DIR)

# ---------------------------------------------------------------- M00c study area (thesis Chapter 3): every observed
# fishing position with yellowfin, maritime zones, place names, and a locator inset of the western Indian Ocean
fig, ax = new_map("Study area and fishing positions with yellowfin, 2012/13 to 2017/18")
ax.scatter(rec["lon"], rec["lat"], s=4, color=C_BAR, alpha=0.35, edgecolor="none", zorder=3)
ax.scatter([], [], s=12, color=C_BAR, label=f"fishing position with yellowfin (n = {rec['lat'].notna().sum():,})")
layer_legend(ax)
ax.legend(frameon=True, facecolor="white", edgecolor="none", fontsize=7.5, loc="upper left", bbox_to_anchor=(1.01, 1))
add_locator_inset(ax, xlim, ylim)
savefig(fig, "M00c_study_area", MAP_DIR)

# ---------------------------------------------------------------- grid summaries
pos["cell_lon"] = np.floor(pos["lon"] / GRID_DEG) * GRID_DEG
pos["cell_lat"] = np.floor(pos["lat"] / GRID_DEG) * GRID_DEG
recs = rec[rec["lat"].notna()].copy()
recs["cell_lon"] = np.floor(recs["lon"] / GRID_DEG) * GRID_DEG
recs["cell_lat"] = np.floor(recs["lat"] / GRID_DEG) * GRID_DEG
grid = recs.groupby(["cell_lon", "cell_lat"]).agg(records=("row_id", "size"), sets=("set_id", "nunique"),
                                                  fish_counted=("TN_Count", "sum"), vessels=("Reg_no", "nunique"))
grid = grid.join(pos.groupby(["cell_lon", "cell_lat"]).agg(
    fish_measured=("FL_cm", "size"), mean_FL=("FL_cm", "mean"), median_FL=("FL_cm", "median"),
    pct_below_L50_unweighted=("FL_cm", lambda v: 100 * (v < L50).mean())))
grid["pct_below_L50"] = pct_below_by(pos, ["cell_lon", "cell_lat"])          # main weighting (WEIGHTING_MAIN)
grid["mean_FL_weighted"] = pos.groupby(["cell_lon", "cell_lat"])[["FL_cm", "w_main"]].apply(lambda g: wmean(g["FL_cm"], g["w_main"]))
save_table(grid.round(1), f"T10_grid_{GRID_DEG}deg_summary")

MIN_VESSELS_CELL = 3        # size maps: cells fished by fewer vessels are not shown (as the 1° maps of script 12)


def grid_map(col, title, label, fname, min_fish=None, cmap=light_cmap(MAP_CMAP["effort"]), lims=None, norm=None,
             min_vessels=None):
    g = grid.reset_index()
    if min_fish:
        g = g[g["fish_measured"] >= min_fish]
    n_hidden = 0
    if min_vessels and "vessels" in g:
        n_hidden = int((g["vessels"] < min_vessels).sum()); g = g[g["vessels"] >= min_vessels]
    lons = np.arange(xlim[0], xlim[1] + GRID_DEG, GRID_DEG)
    lats = np.arange(ylim[0], ylim[1] + GRID_DEG, GRID_DEG)
    Z = np.full((len(lats), len(lons)), np.nan)
    for _, r in g.iterrows():
        i = int(round((r.cell_lat - lats[0]) / GRID_DEG)); j = int(round((r.cell_lon - lons[0]) / GRID_DEG))
        if 0 <= i < len(lats) and 0 <= j < len(lons):
            Z[i, j] = r[col]
    fig, ax = new_map(title)
    is_count = isinstance(norm, str) and norm == "count"
    if is_count:
        norm = count_norm(Z)
    m = grid_mesh(ax, lons, lats, Z, GRID_DEG, cmap=cmap, norm=norm,
                  vmin=lims[0] if lims else None, vmax=lims[1] if lims else None)
    draw_layers(ax, layers, top=True)  # redraw land above the grid cells so cells never cover the coast
    layer_legend(ax)
    if min_vessels:
        ax.text(0.01, 0.01, f"cells fished by < {min_vessels} vessels not shown ({n_hidden} cell{'' if n_hidden == 1 else 's'})",
                transform=ax.transAxes, fontsize=7, color=C_TEXT2, ha="left", va="bottom", zorder=7)
    ext_ = "both" if (lims or (norm is not None and not is_count)) else "neither"
    if norm is not None and not is_count and getattr(norm, "vmax", None) is not None and norm.vmax >= 100:
        ext_ = "min"                                   # a percentage cannot exceed 100: no arrow at the top
    cb = fig.colorbar(m, ax=ax, shrink=0.75, extend=ext_)
    cb.set_label(label); cb.outline.set_visible(False)
    if is_count:
        format_count_colorbar(cb)
    if norm is not None and getattr(norm, "vcenter", None) is not None and abs(norm.vcenter - L50) < 1e-6:          # mark L50 on mean-length colour bars
        tk_ = [t_ for t_ in cb.get_ticks() if norm.vmin <= t_ <= norm.vmax and abs(t_ - L50) > 0.08 * (norm.vmax - norm.vmin)]
        cb.set_ticks(sorted(tk_ + [L50]))
        cb.set_ticklabels([f"L50 {t_:g}" if abs(t_ - L50) < 1e-6 else f"{t_:.0f}" for t_ in sorted(tk_ + [L50])])
        cb.ax.axhline(L50, color="#0b0b0b", lw=0.8)
    savefig(fig, fname, MAP_DIR)

grid_map("records", f"Yellowfin catch records per {GRID_DEG}° cell", "Catch records (log scale)", "M02_hotspot_records", norm="count")
grid_map("mean_FL_weighted", f"Catch-weighted mean fork length, {GRID_DEG}° cells (≥ 5 fish measured)",
         "Mean FL (cm)", "M03_mean_FL_grid", min_fish=5, cmap=juv_mat_cmap(), norm=size_norm(),
         min_vessels=MIN_VESSELS_CELL)
grid_map("pct_below_L50", f"% juveniles (< L50 = {L50:.1f} cm FL), catch-weighted, {GRID_DEG}° cells (≥ 5 fish)",
         "% juveniles", "M04_pct_below_L50_grid", min_fish=5, cmap=juv_seq_cmap(), norm=juv_norm(),
         min_vessels=MIN_VESSELS_CELL)

# Positions for QGIS (CSV with decimal degrees, EPSG:4326)
pos.drop(columns=["size_class"]).assign(size_class=pos["size_class"].astype(str)).to_csv(
    DAT_DIR / "cbop_yft_positions_for_QGIS.csv", index=False, encoding="utf-8-sig")
print("  saved", DAT_DIR / "cbop_yft_positions_for_QGIS.csv")

# ---------------------------------------------------------------- length by maritime zone
if lng["maritime_zone"].notna().any():
    t = lng.groupby("maritime_zone")["FL_cm"].apply(describe_fl).unstack()
    t = t.reindex([z for z in ZONE_ORDER + ["On land"] if z in t.index])
    t["pct_below_L50"] = pct_below_by(lng, "maritime_zone")   # main weighting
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
                           "mean_FL": g_.mean(), "pct_below_L50": pct_below_by(d_, "maritime_zone")})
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
grid_map("records", f"Catch records per {GRID_DEG}° cell excluding uncertain positions (sensitivity)",
         "Catch records (log scale)", "M02b_hotspot_records_without_uncertain_positions", norm="count")
grid = _grid_backup

# ---------------------------------------------------------------- M_QC position checks (QC_02k): where each corrected
# position was recorded and where it was moved to, and track outliers kept for checking. Wider extent so the
# recorded (wrong) positions are visible. Appendix figure supporting the position-correction rule.
_qk_path = TAB_DIR / "QC_02k_position_checks_and_corrections.csv"
if _qk_path.exists():
    qk = pd.read_csv(_qk_path, encoding="utf-8-sig")
    _nrec = qk["decision"].astype(str).value_counts()            # records per decision (several species per position)
    qk = qk.drop_duplicates(subset=["Fishing_Date", "Reg_no", "lat_recorded", "lon_recorded"])
    for c_ in ("lat_corrected", "lon_corrected"):
        if c_ not in qk:
            qk[c_] = np.nan
    cor = qk[qk["decision"].astype(str).str.startswith("corrected")]
    dec_ = qk["decision"].astype(str)
    flag_ = qk[dec_.str.startswith("kept, flagged") | dec_.str.contains("check sheet", regex=False)]
    kept = qk[dec_.str.startswith("kept") & ~qk.index.isin(flag_.index)]
    portp = qk[dec_.str.contains("port / landing-site", regex=False)]
    gone = qk[dec_.str.startswith("position set to missing") & ~qk.index.isin(portp.index)]
    allx = pd.concat([qk["lon_recorded"], qk.get("lon_corrected", pd.Series(dtype=float)), pd.Series(xlim)]).dropna()
    ally = pd.concat([qk["lat_recorded"], qk.get("lat_corrected", pd.Series(dtype=float)), pd.Series(ylim)]).dropna()
    qx, qy = (allx.min() - 0.5, allx.max() + 0.5), (ally.min() - 0.5, ally.max() + 0.5)
    fig, ax = base_map(layers, qx, qy, "Position checks against each vessel's own track")
    for _, r_ in cor.iterrows():
        ax.annotate("", xy=(r_["lon_corrected"], r_["lat_corrected"]), xytext=(r_["lon_recorded"], r_["lat_recorded"]),
                    arrowprops=dict(arrowstyle="->", color="#8a8984", lw=0.7), zorder=3)
    ax.scatter(cor["lon_recorded"], cor["lat_recorded"], marker="x", s=28, color="#d6604d", zorder=4,
               label=f"recorded (typing error), {len(cor)} positions")
    ax.scatter(cor["lon_corrected"], cor["lat_corrected"], s=22, color="#1a9850", edgecolor="white", lw=0.4, zorder=5,
               label=f"corrected (vessel track), {len(cor)} positions = {int(_nrec[_nrec.index.str.startswith('corrected')].sum()):,} records")
    if len(kept):
        ax.scatter(kept["lon_recorded"], kept["lat_recorded"], s=10, color="#9ecae1", edgecolor="white", lw=0.3, zorder=3.5,
                   label=f"kept as recorded (consistent with the track), {len(kept)} positions")
    if len(flag_):
        ax.scatter(flag_["lon_recorded"], flag_["lat_recorded"], s=16, color="#2f5f8f", edgecolor="white", lw=0.3, zorder=4,
                   label=f"kept, flagged for checking on the datasheet, {len(flag_)} positions")
    if len(gone):
        ax.scatter(gone["lon_recorded"], gone["lat_recorded"], marker="s", s=16, color="#8a8984", zorder=4,
                   label=f"set to missing (no fix fits the track), {len(gone)} positions")
    if len(portp):
        ax.scatter(portp["lon_recorded"], portp["lat_recorded"], marker="s", s=12, color="#d9d9d9", edgecolor="#8a8984",
                   lw=0.3, zorder=4, label=f"set to missing (port / landing-site position), {len(portp)} positions")
    lgl_ = layer_legend(ax)
    if lgl_ is not None:
        lgl_._keep_outside = True                     # under the map
    lgp_ = ax.legend(frameon=True, facecolor="white", edgecolor="none", fontsize=7.5, loc="upper left",
                     bbox_to_anchor=(1.01, 1))
    lgp_._keep_outside = True                         # beside the map: inside it covered the corrected positions
    savefig(fig, "M_QC_position_checks_and_corrections", MAP_DIR)

def _km(a1, o1, a2, o2):
    return float(haversine_km(pd.Series([a1]), pd.Series([o1]), pd.Series([a2]), pd.Series([o2])).iloc[0])


# ---------------------------------------------------------------- M08 landing ports: the main ports of the fleet
# (approximate positions, PORTS in cbop_config), trips by recorded home port (Port column), and the recorded
# positions that were port / landing-site positions (QC_02k: set to missing, not fishing positions).
px = [v[1] for v in PORTS.values()]; py_ = [v[0] for v in PORTS.values()]
pxl, pyl = (min(px) - 0.6, max(px) + 0.9), (min(py_) - 0.9, max(py_) + 0.6)
fig, ax = base_map(layers, pxl, pyl, "Main landing ports of the observed gillnet fleet", figsize=(8.5, 4.6))
trips_by_port = {}
if "Port" in allrec:
    pk_ = allrec.drop_duplicates("trip_id")["Port"].astype(str).str.strip().str.lower()
    for name_ in PORTS:
        key_ = name_.split(" (")[0].split()[0].lower()            # e.g. "karachi", "gwadar", "damb"
        trips_by_port[name_] = int(pk_.str.contains(key_, regex=False).sum())
qk_p = TAB_DIR / "QC_02k_position_checks_and_corrections.csv"
port_pos = pd.DataFrame()
if qk_p.exists():
    qk_ = pd.read_csv(qk_p, encoding="utf-8-sig")
    if "decision" in qk_:
        port_pos = qk_[qk_["decision"].astype(str).str.contains("port / landing-site")].drop_duplicates(
            subset=["Fishing_Date", "Reg_no", "lat_recorded", "lon_recorded"])
if len(port_pos):
    ax.scatter(port_pos["lon_recorded"], port_pos["lat_recorded"], marker="s", s=14, color="#bdbdbd", edgecolor="#8a8984",
               lw=0.3, zorder=4, label=f"recorded position at a port (set to missing), n = {len(port_pos)}")
ax.scatter(px, py_, marker="^", s=46, color="#2b2b2b", edgecolor="white", lw=0.6, zorder=6)
# ports are numbered on the map (west to east) and named in a key: no label can overlap a neighbouring port
_order = sorted(PORTS, key=lambda k_: PORTS[k_][1])
_key = []
for n_, name_ in enumerate(_order, 1):
    la_, lo_ = PORTS[name_]
    nb_ = [o_ for o_ in _order if o_ != name_ and _km(la_, lo_, *PORTS[o_]) < 40]      # crowded: alternate sides
    if nb_:                                         # crowded: western port labelled upper-left, eastern lower-right
        dx_, dy_ = (-8, 4) if any(PORTS[o_][1] > lo_ for o_ in nb_) else (8, -13)
    else:
        dx_, dy_ = (0, 6)
    import matplotlib.patheffects as _pe
    ax.annotate(str(n_), (lo_, la_), xytext=(dx_, dy_), textcoords="offset points", ha="center", va="bottom",
                fontsize=7.5, fontweight="bold", color="#2b2b2b", zorder=7,
                bbox=dict(boxstyle="circle,pad=0.18", fc="white", ec="#8a8984", lw=0.5))   # readable over the grey squares
    _key.append(f"{n_}  {name_}" + (f" ({trips_by_port[name_]:,} trips)" if trips_by_port.get(name_) else ""))
_n_trips = int(allrec["trip_id"].nunique()) if "trip_id" in allrec else 0
_n_port = sum(trips_by_port.values())
if _n_trips:
    _key.append(f"home port recorded for {_n_port:,} of {_n_trips:,} trips")
ax.text(0.01, 0.02, "Landing ports\n" + "\n".join(_key), transform=ax.transAxes, ha="left", va="bottom", fontsize=6.5,
        color="#2b2b2b", linespacing=1.35, bbox=dict(boxstyle="round,pad=0.4", fc="white", ec="#d9d9d9", alpha=0.92), zorder=8)
layer_legend(ax)
if len(port_pos):
    ax.legend(frameon=True, facecolor="white", edgecolor="none", fontsize=7, loc="lower right")
ax.text(0.99, 0.99, "port positions approximate", transform=ax.transAxes, ha="right", va="top", fontsize=6,
        color="#8a8984", bbox=TXT_BOX)
savefig(fig, "M08_landing_ports", MAP_DIR)
save_table(pd.DataFrame({"port": list(PORTS), "lat": py_, "lon": px,
                         "trips_recorded_home_port": [trips_by_port.get(k_, np.nan) for k_ in PORTS],
                         "port_positions_set_to_missing": [int(sum(1 for a_, b_ in zip(port_pos.get("lat_recorded", []),
                                                                                         port_pos.get("lon_recorded", []))
                                                                   if haversine_km(pd.Series([a_]), pd.Series([b_]),
                                                                                   pd.Series([v_[0]]), pd.Series([v_[1]])).iloc[0] <= PORT_MATCH_KM))
                                                           for v_ in PORTS.values()]}),
           "T10d_landing_ports", index=False)
