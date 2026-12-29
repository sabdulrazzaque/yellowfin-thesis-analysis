"""
02_observer_coverage.py  -  Observer programme coverage: years, vessels, trips, fishing days (Section 3.2 / 4.1)
Run after 01. Uses ALL species records (every observed fishing operation), plus yellowfin records.

Definitions
  vessel       = unique Reg_no
  trip         = vessel + estimated departure date (Fishing_Date - Fishing_Day + 1), see script 01
  fishing day  = unique vessel x date with a record whose Vessel_Activity is fishing (or blank)
  set          = unique trip x date x net-setting position
  sea days     = days from estimated departure to last observed fishing date of the trip

Tables (tables/)
  E01 by fishing season (Aug-May)       E02 by calendar year           E03 fishing days season x month
  E04 per vessel                        E05 per trip                   E06 vessel x season fishing days
  E07 by maritime zone (E07b inside / outside the ECS)  E08 by province   E09 fishing days per grid cell
                E10 net size and trip length by season
  E11 nominal yellowfin CPUE by fishing season (kg and fish per fishing day and per set; vessel-season means with
      95% CI; all vessels and core vessels). NOMINAL only: not standardised, so it is NOT an abundance index
      (the fleet changed and there are no standardisation variables). Abundance indices are outside the thesis scope.
Figures / maps
  F11 vessels, trips and fishing days per season (three panels)   F12 fishing days season x month (heat table)
  F13 trip timeline per vessel                                     M05 fishing days per 0.5° cell
  F17 nominal CPUE by fishing season (optional appendix figure)
  M06 fishing positions, one panel per fishing season              M07 fishing positions by maritime zone
"""
import numpy as np
import pandas as pd
import importlib, cbop_config
importlib.reload(cbop_config)          # always use the latest cbop_config.py (Jupyter caches modules)
from cbop_config import *

allrec = load_all()
yft, lng = load_clean()
for c_ in ["Length_Net_km_New", "No_Panel"]:
    allrec[c_] = pd.to_numeric(allrec[c_], errors="coerce") if c_ in allrec else np.nan
fish = allrec[allrec["is_fishing_activity"]].copy()
print(f"all-species records: {len(allrec)} | fishing-activity records: {len(fish)} | yellowfin records: {len(yft)}")

from matplotlib.ticker import MaxNLocator
# every fishing season in the study period, including any with no observed trips
_y0, _y1 = pd.Timestamp(START_DATE).year, pd.Timestamp(END_DATE).year
SEASONS = [f"{y}/{str(y + 1)[-2:]}" for y in range(_y0, _y1)]
MONTHS = [8, 9, 10, 11, 12, 1, 2, 3, 4, 5]
MONTH_LAB = ["Aug", "Sep", "Oct", "Nov", "Dec", "Jan", "Feb", "Mar", "Apr", "May"]

# ---------------------------------------------------------------- trip table
trip = allrec.groupby("trip_id").agg(
    vessel=("Reg_no", "first"), boat_name=("Boat_Name", "first"), departure_est=("trip_start_est", "min"),
    first_fishing_date=("Fishing_Date", "min"), last_fishing_date=("Fishing_Date", "max"),
    max_fishing_day_recorded=("Fishing_Day", "max"), fishing_season=("fishing_season", "first"),
    records=("row_id", "size"), species_groups=("Taxon_Group", "nunique"),
    net_length_km=("Length_Net_km_New", "median"), net_panels=("No_Panel", "median"),
    fishing_method=("Fishing_Method", lambda x: ", ".join(sorted(set(map(str, x.dropna())))) if x.notna().any() else ""))
trip["fishing_days"] = fish.groupby("trip_id")["fishing_day_id"].nunique()
trip["sets"] = fish.groupby("trip_id")["set_id"].nunique()
trip["sea_days_est"] = (trip["last_fishing_date"] - trip["departure_est"]).dt.days + 1
trip["yft_records"] = yft.groupby("trip_id").size()
trip["yft_fish_counted"] = yft.groupby("trip_id")["TN_Count"].sum()
trip["yft_kg"] = yft.groupby("trip_id")["TW_kg"].sum()
trip["yft_fish_measured"] = lng.groupby("trip_id").size()
trip = trip.fillna({"fishing_days": 0, "sets": 0, "yft_records": 0, "yft_fish_counted": 0, "yft_kg": 0,
                    "yft_fish_measured": 0})
trip = trip.sort_values(["vessel", "departure_est"])
save_table(trip, "E05_trips")
# Net size per fishing season (median per trip) - describes the gear observed
net = trip.groupby("fishing_season").agg(trips=("vessel", "size"), net_km_median=("net_length_km", "median"),
                                         net_km_min=("net_length_km", "min"), net_km_max=("net_length_km", "max"),
                                         panels_median=("net_panels", "median"),
                                         sea_days_median=("sea_days_est", "median"), fishing_days_median=("fishing_days", "median"))
save_table(net.round(2), "E10_net_size_and_trip_length_by_season")

# ---------------------------------------------------------------- summary by period
def summarise(by):
    g = allrec.groupby(by)
    t = pd.DataFrame({
        "vessels": g["Reg_no"].nunique(),
        "trips": g["trip_id"].nunique(),
        "fishing_days": fish.groupby(by)["fishing_day_id"].nunique(),
        "sets": fish.groupby(by)["set_id"].nunique(),
        "records_all_species": g.size(),
        "first_date": g["Fishing_Date"].min().dt.date, "last_date": g["Fishing_Date"].max().dt.date,
        "yft_fishing_days": yft.groupby(by)["fishing_day_id"].nunique(),
        "yft_records": yft.groupby(by).size(),
        "yft_fish_counted": yft.groupby(by)["TN_Count"].sum(),
        "yft_catch_kg": yft.groupby(by)["TW_kg"].sum(),
        "yft_fish_measured": lng.groupby(by).size(),
    })
    num = t.columns.difference(["first_date", "last_date"])
    t[num] = t[num].fillna(0)
    t["pct_fishing_days_with_yft"] = 100 * t["yft_fishing_days"] / t["fishing_days"]
    t["fishing_days_per_trip"] = t["fishing_days"] / t["trips"]
    t["yft_fish_per_fishing_day"] = t["yft_fish_counted"] / t["fishing_days"]
    tot = {"vessels": allrec["Reg_no"].nunique(), "trips": allrec["trip_id"].nunique(),
           "fishing_days": fish["fishing_day_id"].nunique(), "sets": fish["set_id"].nunique(),
           "records_all_species": len(allrec), "first_date": allrec["Fishing_Date"].min().date(),
           "last_date": allrec["Fishing_Date"].max().date(), "yft_fishing_days": yft["fishing_day_id"].nunique(),
           "yft_records": len(yft), "yft_fish_counted": yft["TN_Count"].sum(), "yft_catch_kg": yft["TW_kg"].sum(),
           "yft_fish_measured": len(lng)}
    tot["pct_fishing_days_with_yft"] = 100 * tot["yft_fishing_days"] / tot["fishing_days"]
    tot["fishing_days_per_trip"] = tot["fishing_days"] / tot["trips"]
    tot["yft_fish_per_fishing_day"] = tot["yft_fish_counted"] / tot["fishing_days"]
    t.loc["Total"] = pd.Series(tot)
    return t

E01 = summarise("fishing_season")
E01 = E01.reindex(SEASONS + ["Total"])
_num = E01.columns.difference(["first_date", "last_date"])
E01[_num] = E01[_num].fillna(0)
save_table(E01.round(2), "E01_effort_by_fishing_season")
save_table(summarise("year").round(2), "E02_effort_by_calendar_year")

# ---------------------------------------------------------------- E11 nominal CPUE (not standardised)
CORE_MIN_SEASONS = 4      # core = fishing in >= 4 fishing seasons (script 05 also needs >= 30 measured fish per season)
vs_ = pd.DataFrame({
    "fishing_days": fish.groupby(["Reg_no", "fishing_season"])["fishing_day_id"].nunique(),
    "sets": fish.groupby(["Reg_no", "fishing_season"])["set_id"].nunique(),
    "yft_kg": yft.groupby(["Reg_no", "fishing_season"])["TW_kg"].sum(),
    "yft_fish": yft.groupby(["Reg_no", "fishing_season"])["TN_Count"].sum()}).fillna(0)
vs_ = vs_[vs_["fishing_days"] > 0]
vs_["kg_per_fday"] = vs_["yft_kg"] / vs_["fishing_days"]
vs_["fish_per_fday"] = vs_["yft_fish"] / vs_["fishing_days"]
vs_["kg_per_set"] = vs_["yft_kg"] / vs_["sets"].where(vs_["sets"] > 0)
act_ = vs_.reset_index().groupby("Reg_no")["fishing_season"].nunique()
core_v = act_.index[act_ >= CORE_MIN_SEASONS]

def cpue_table(v):
    rows_ = []
    for s_, g_ in v.reset_index().groupby("fishing_season"):
        r_ = {"fishing_season": s_, "vessels": g_["Reg_no"].nunique(), "fishing_days": int(g_["fishing_days"].sum()),
              "sets": int(g_["sets"].sum()), "yft_kg": g_["yft_kg"].sum(), "yft_fish": g_["yft_fish"].sum(),
              "pooled_kg_per_fishing_day": g_["yft_kg"].sum() / g_["fishing_days"].sum(),
              "pooled_fish_per_fishing_day": g_["yft_fish"].sum() / g_["fishing_days"].sum(),
              "pooled_kg_per_set": g_["yft_kg"].sum() / max(g_["sets"].sum(), 1)}
        x_ = g_["kg_per_fday"].to_numpy(float)
        r_["vessel_mean_kg_per_fishing_day"] = x_.mean()
        if len(x_) > 1:
            h_ = stats.t.ppf(0.975, len(x_) - 1) * x_.std(ddof=1) / np.sqrt(len(x_))
            r_["vessel_mean_95CI"] = f"{x_.mean() - h_:.1f}-{x_.mean() + h_:.1f}"
        rows_.append(r_)
    return pd.DataFrame(rows_)

from scipy import stats
e11a = cpue_table(vs_); e11a.insert(0, "vessels_used", "all vessels")
e11b = cpue_table(vs_[vs_.index.get_level_values(0).isin(core_v)]); e11b.insert(0, "vessels_used", f"core vessels (n = {len(core_v)})")
E11 = pd.concat([e11a, e11b], ignore_index=True)
E11["note"] = "nominal CPUE, not standardised: not an index of abundance"
save_table(E11.round(2), "E11_nominal_cpue_by_fishing_season", index=False)
if len(e11a) > 1:
    fig, ax = plt.subplots(figsize=(6.5, 3.6))
    for t_, col_, mk_, ls_, mfc_ in [(e11a, C_BAR, "o", "-", None), (e11b, "#f28e5b", "s", "--", "white")]:
        if len(t_):      # core vessels: open markers and dashed line so an identical "all vessels" line stays visible
            ax.plot(t_["fishing_season"], t_["pooled_kg_per_fishing_day"], marker=mk_, color=col_, lw=1.6, ls=ls_,
                    mfc=mfc_, ms=7 if mfc_ else 5, label=t_["vessels_used"].iloc[0], zorder=3 if mfc_ else 4)
    ax.set_ylabel("Yellowfin kg per fishing day"); ax.set_ylim(bottom=0)
    ax.set_title("Nominal yellowfin CPUE by fishing season (not standardised)", fontsize=10)
    legend_outside(ax, "below", ncol=2, y=-0.14)
    savefig(fig, "F17_nominal_cpue_by_fishing_season")
print(E01[["vessels", "trips", "fishing_days", "sets", "yft_fishing_days", "yft_fish_measured"]].to_string())

fd_sm = pd.crosstab(fish["fishing_season"], fish["month"], values=fish["fishing_day_id"],
                    aggfunc="nunique").reindex(index=SEASONS, columns=MONTHS).fillna(0).astype(int)
fd_sm.columns = MONTH_LAB
save_table(fd_sm, "E03_fishing_days_season_by_month")

# ---------------------------------------------------------------- per vessel
ves = allrec.groupby("Reg_no").agg(boat_name=("Boat_Name", "first"), boat_type=("Boat_Type", "first"),
                                   first_date=("Fishing_Date", "min"), last_date=("Fishing_Date", "max"),
                                   seasons_active=("fishing_season", "nunique"), trips=("trip_id", "nunique"),
                                   records=("row_id", "size"))
ves["fishing_days"] = fish.groupby("Reg_no")["fishing_day_id"].nunique()
ves["yft_fishing_days"] = yft.groupby("Reg_no")["fishing_day_id"].nunique()
ves["yft_fish_counted"] = yft.groupby("Reg_no")["TN_Count"].sum()
ves["yft_fish_measured"] = lng.groupby("Reg_no").size()
ves = ves.fillna(0).sort_values("fishing_days", ascending=False)
save_table(ves, "E04_effort_by_vessel")
vxs = pd.crosstab(fish["Reg_no"], fish["fishing_season"], values=fish["fishing_day_id"], aggfunc="nunique").fillna(0).astype(int)
save_table(vxs, "E06_fishing_days_vessel_by_season")

# ---------------------------------------------------------------- by maritime zone and province
def by_cat(col, order=None):
    t = pd.DataFrame({
        "fishing_days": fish.groupby(col)["fishing_day_id"].nunique(),
        "sets": fish.groupby(col)["set_id"].nunique(),
        "records_all_species": allrec.groupby(col).size(),
        "yft_records": yft.groupby(col).size(),
        "yft_fish_counted": yft.groupby(col)["TN_Count"].sum(),
        "yft_fish_measured": lng.groupby(col).size(),
        "yft_mean_FL": lng.groupby(col)["FL_cm"].mean().round(1),
        "yft_pct_below_L50": pct_below_by(lng, col).round(1)})
    if order:
        t = t.reindex([o for o in order if o in t.index] + [i for i in t.index if i not in order])
    t["pct_of_fishing_days"] = (100 * t["fishing_days"] / t["fishing_days"].sum()).round(1)
    return t.fillna(0)

if allrec["maritime_zone"].notna().any():
    save_table(by_cat("maritime_zone", ZONE_ORDER + ["On land"]), "E07_effort_by_maritime_zone")
    if allrec["over_pak_ecs"].notna().any():
        z = fish.groupby(["maritime_zone", "over_pak_ecs"])["fishing_day_id"].nunique().unstack(fill_value=0)
        save_table(z, "E07b_fishing_days_zone_by_over_ECS")
else:
    print("maritime zones not available (install geopandas, check MARINE_REGIONS_DIR) -> E07 skipped")
save_table(by_cat("province", ["Sindh", "Balochistan", "Unknown"]), "E08_effort_by_province")
allrec["Fishing_Method"] = allrec["Fishing_Method"].astype(str).str.strip()
fish["Fishing_Method"] = fish["Fishing_Method"].astype(str).str.strip()
yft["Fishing_Method"] = yft["Fishing_Method"].astype(str).str.strip()
lng["Fishing_Method"] = lng["Fishing_Method"].astype(str).str.strip()
save_table(by_cat("Fishing_Method"), "E11_effort_by_fishing_method")
save_table(pd.crosstab(fish["Fishing_Method"], fish["fishing_season"], values=fish["fishing_day_id"],
                       aggfunc="nunique").fillna(0).astype(int), "E11b_fishing_days_method_by_season")

# ---------------------------------------------------------------- F11 effort per season: one panel (fishing days),
# number of vessels and trips written under each bar (all three are in table E01)
E = E01.drop(index="Total")
fig, ax = plt.subplots(figsize=(7, 4))
xs_ = np.arange(len(E))
ax.bar(xs_, E["fishing_days"], color=C_BAR, width=0.6)
for x, v in zip(xs_, E["fishing_days"]):
    ax.text(x, v, f"{int(v):,}", ha="center", va="bottom", fontsize=8)
ax.set_xticks(xs_, [f"{s_}\n{int(v_)} vessels\n{int(t_)} trips" for s_, v_, t_ in zip(E.index, E["vessels"], E["trips"])],
              fontsize=8)
ax.set_ylim(0, 1.12 * E["fishing_days"].max())
ax.set_ylabel("Observed fishing days"); ax.grid(axis="x", visible=False)
ax.set_title("Observer coverage by fishing season (Aug-May)")
savefig(fig, "F11_effort_by_fishing_season")

# ---------------------------------------------------------------- F12 heat table season x month
fig, ax = plt.subplots(figsize=(7.5, 0.5 * len(SEASONS) + 1.4))
im = ax.imshow(fd_sm.values, cmap=light_cmap("Blues"), aspect="auto")
ax.set_xticks(range(len(MONTH_LAB)), MONTH_LAB); ax.set_yticks(range(len(SEASONS)), SEASONS)
vmin_, vmax = (fd_sm.values.min(), fd_sm.values.max()) if fd_sm.values.size else (0, 1)
for i in range(fd_sm.shape[0]):
    for j in range(fd_sm.shape[1]):
        v = fd_sm.values[i, j]
        dark_ = (v - vmin_) / max(vmax - vmin_, 1) > 0.85          # white text only on dark cells (as imshow scales)
        ax.text(j, i, str(v) if v else "–", ha="center", va="center", fontsize=8,
                color="white" if dark_ else "#0b0b0b")
ax.grid(False); ax.set_title("Fishing days observed, by fishing season and month (Jun-Jul closed)")
for sp_ in ax.spines.values():
    sp_.set_visible(False)
savefig(fig, "F12_fishing_days_season_month")

# ---------------------------------------------------------------- F13 trip timeline per vessel
# a trip is drawn from its estimated departure (or, if that is unknown, its first fishing day) to its last fishing day;
# vessels with no dated trip are left out (listed in the console) instead of showing an empty row
_t_start = trip["departure_est"].fillna(trip["first_fishing_date"])
_drawable = set(trip.loc[_t_start.notna() & trip["last_fishing_date"].notna(), "vessel"])
vessels = sorted([v for v in ves.index.tolist() if v in _drawable],          # rows in vessel-code order (V01, V02 ...)
                 key=lambda v: (vessel_code(v) == "V?", vessel_code(v), str(v)))   # as in every vessel table
_nodate = [vessel_code(v) for v in ves.index if v not in _drawable]
if _nodate:
    print(f"   F13: vessels without a dated trip (not drawn): {', '.join(_nodate)}")
import matplotlib.dates as _mdates
_dnum = lambda t: float(_mdates.date2num(pd.Timestamp(t).to_pydatetime()))   # dates as plain numbers: no numpy timedelta
fig, ax = plt.subplots(figsize=(10, max(2.5, 0.28 * len(vessels) + 1.2)))
for y in range(pd.Timestamp(START_DATE).year, pd.Timestamp(END_DATE).year + 1):     # closed seasons shaded
    ax.axvspan(_dnum(pd.Timestamp(y, 6, 1)), _dnum(pd.Timestamp(y, 7, 31)), color="#f1f0ec", zorder=0, lw=0)
for i, v in enumerate(vessels):
    tv = trip[trip["vessel"] == v]
    for _, r in tv.iterrows():
        st_ = r.departure_est if pd.notna(r.departure_est) else r.first_fishing_date
        if pd.isna(st_) or pd.isna(r.last_fishing_date):
            continue
        ax.plot([_dnum(st_), _dnum(r.last_fishing_date) + 1], [i, i],
                color=C_BAR if (pd.notna(r.yft_records) and r.yft_records > 0) else "#bcd7f0", lw=4, solid_capstyle="butt")
ax.set_yticks(range(len(vessels)), [vessel_code(v) for v in vessels], fontsize=7)   # no registration numbers
ax.set_xlim(_dnum(START_DATE), _dnum(END_DATE)); ax.xaxis_date()
ax.set_ylim(len(vessels) - 0.5, -1.6)          # inverted; one empty row on top holds the legend
ax.grid(axis="y", visible=False)
ax.set_xlabel(""); ax.set_title("Observed trips per vessel (grey bands = June-July closed season)")
ax.legend(handles=[plt.Line2D([], [], color=C_BAR, lw=4, label="trip with yellowfin"),
                   plt.Line2D([], [], color="#bcd7f0", lw=4, label="trip without yellowfin")],
          frameon=True, facecolor="white", edgecolor="#cccccc", fontsize=8, loc="upper right", ncol=2)
savefig(fig, "F13_trip_timeline_by_vessel")

# ---------------------------------------------------------------- maps
layers = load_map_layers(verbose=False)
xlim, ylim = map_extent(allrec["lat"], allrec["lon"], layers)
fpos = fish[fish["lat"].notna()].drop_duplicates("fishing_day_id")       # one point per fishing day
print(f"fishing days with a valid position: {len(fpos)} of {fish['fishing_day_id'].nunique()}")

def add_layer_legend(ax):
    layer_legend(ax)

# M05 fishing days per grid cell
fpos = fpos.assign(cell_lon=np.floor(fpos["lon"] / GRID_DEG) * GRID_DEG,
                   cell_lat=np.floor(fpos["lat"] / GRID_DEG) * GRID_DEG)
cells = fpos.groupby(["cell_lon", "cell_lat"])["fishing_day_id"].nunique()
save_table(cells.rename("fishing_days").to_frame(), f"E09_fishing_days_grid_{GRID_DEG}deg")
lons = np.arange(xlim[0], xlim[1] + GRID_DEG, GRID_DEG); lats = np.arange(ylim[0], ylim[1] + GRID_DEG, GRID_DEG)
Z = np.full((len(lats), len(lons)), np.nan)
for (clon, clat), v in cells.items():
    i = int(round((clat - lats[0]) / GRID_DEG)); j = int(round((clon - lons[0]) / GRID_DEG))
    if 0 <= i < len(lats) and 0 <= j < len(lons):
        Z[i, j] = v
fig, ax = base_map(layers, xlim, ylim, f"Observed fishing days per {GRID_DEG}° cell, {SEASONS[0]} to {SEASONS[-1]}")
m = grid_mesh(ax, lons, lats, Z, GRID_DEG, cmap=light_cmap("Blues"), norm=count_norm(Z))
draw_layers(ax, layers, top=True)
cb = fig.colorbar(m, ax=ax, shrink=0.75); cb.set_label("Fishing days (log scale)"); cb.outline.set_visible(False)
format_count_colorbar(cb)
add_layer_legend(ax)
savefig(fig, "M05_fishing_days_grid", MAP_DIR)

# M06 positions per fishing season (small multiples)
ncol = 3; nrow = int(np.ceil(len(SEASONS) / ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(11, 3.9 * nrow), squeeze=False)
for a, sname in zip(axes.flat, SEASONS):
    base_map(layers, xlim, ylim, "", ax=a)
    d = fpos[fpos["fishing_season"] == sname]
    yd = set(yft["fishing_day_id"])
    has_y = d["fishing_day_id"].isin(yd)
    a.scatter(d.loc[~has_y, "lon"], d.loc[~has_y, "lat"], s=9, color="#bcd7f0", edgecolor="white", lw=0.3, zorder=3)
    a.scatter(d.loc[has_y, "lon"], d.loc[has_y, "lat"], s=11, color=C_BAR, edgecolor="white", lw=0.3, zorder=3)
    nv = allrec.loc[allrec["fishing_season"] == sname, "Reg_no"].nunique()
    nt = allrec.loc[allrec["fishing_season"] == sname, "trip_id"].nunique()
    nfd = fish.loc[fish["fishing_season"] == sname, "fishing_day_id"].nunique()    # as F11 / E01 (all fishing days)
    a.set_title(f"{sname}: {nv} vessels, {nt} trips, {nfd:,} fishing days", fontsize=9)
    if len(d) == 0:
        a.text(np.mean(xlim), np.mean(ylim), "no observed fishing", ha="center", color=C_TEXT2, fontsize=8)
    a.set_xlabel(""); a.set_ylabel("")
for a in axes.flat[len(SEASONS):]:
    a.set_visible(False)
handles = [plt.Line2D([], [], marker="o", ls="", color=C_BAR, label="fishing day with yellowfin"),
           plt.Line2D([], [], marker="o", ls="", color="#bcd7f0", label="fishing day without yellowfin")]
_has_layers = bool(getattr(axes.flat[0], "layer_handles", []))
fig.tight_layout(rect=(0, 0.08 if _has_layers else 0.0, 1, 1))   # room for the zone legend under all panels
# points legend inside panel a (free corner, chosen by fig_style); map layers in one legend under all panels
axes.flat[0].legend(handles=handles, loc="lower right", frameon=True, facecolor="white", edgecolor="none", fontsize=7.5)
if _has_layers:
    layer_legend(axes.flat[0], fig=fig)
savefig(fig, "M06_fishing_days_by_season", MAP_DIR)

# M07 positions by maritime zone (zones are ordered from the coast outwards -> one-hue ramp)
if fpos["maritime_zone"].notna().any():
    zs = [z for z in ZONE_ORDER if z in set(fpos["maritime_zone"])]
    ramp = [ZONE_COL.get(z, "#8a8984") for z in zs]        # same zone colours in every figure
    fig, ax = base_map(layers, xlim, ylim, "Observed fishing days by maritime zone")
    zh = []
    for z, c in zip(zs, ramp):
        d = fpos[fpos["maritime_zone"] == z]
        ax.scatter(d["lon"], d["lat"], s=12, color=c, edgecolor="white", lw=0.3, zorder=3)
        lab_ = z
        if z == ZONE_OTHER_EEZ:                             # name the countries (e.g. India, Oman)
            nm_ = neighbour_eez_names(d["lat"], d["lon"], layers)
            lab_ = f"{z} ({', '.join(nm_)})" if nm_ else z
        zh.append(plt.Line2D([], [], marker="o", ls="", color=c, label=f"{lab_} (n={len(d)})"))
    layer_legend(ax)
    ax.legend(handles=zh, frameon=False, fontsize=7, title="Fishing position in", title_fontsize=7,
              loc="upper left", bbox_to_anchor=(1.02, 1.0), borderaxespad=0)
    savefig(fig, "M07_fishing_days_by_maritime_zone", MAP_DIR)

fpos.drop(columns=["cell_lon", "cell_lat"]).to_csv(DAT_DIR / "cbop_fishing_days_positions_for_QGIS.csv",
                                                    index=False, encoding="utf-8-sig")
print("Done.")
