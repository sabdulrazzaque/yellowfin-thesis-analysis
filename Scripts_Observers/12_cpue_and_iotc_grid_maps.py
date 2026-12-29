"""
12_cpue_and_iotc_grid_maps.py  -  nominal and standardised catch per unit effort (CPUE) and IOTC-style grid maps

Nominal CPUE (C01-C10) plus a STANDARDISED catch rate (C13): a delta-lognormal model with fishing season, month, area,
vessel and (if recorded) net length, which removes the effect of which vessels fished where and when. Neither is an
index of stock abundance: they describe the observed fleet only (6 fishing seasons, changing fleet, crew-recorded).

Effort: every fishing set and fishing day of the observed vessels, from ALL species records (so sets with no
yellowfin count as zero catch). Net length (Length_Net_km_New) gives a third effort unit where recorded.
Catch: yellowfin numbers (TN_Count) and weight (TW_kg). Size: catch-at-length (w_catch from script 01: each measured
fish raised to its record's catch and scaled to the stratum catch), split into size classes.

Indices (per group):
  yellowfin per 1,000 sets and per 100 fishing days (numbers and kg); kg per 1,000 km of net;
  % of sets with yellowfin; numbers per 1,000 sets by size class (incl. juveniles < L50 and mature >= L50);
  catch-weighted mean and median fork length of the catch in the same group.
Groups: fishing season (with bootstrap 95% CI, trips resampled within season), calendar year, month, monsoon season,
  year-quarter, province, maritime zone, vessel, 1° cell, 5° cell.

IOTC formats (Resolutions 15/02 and 26/06): catch and effort of surface fisheries (gillnet) by 1° cell and month; size data by
  5° cell and month, with the number of fish measured.

Outputs
  tables: C01 CPUE by fishing season (+ CI)  C02 by calendar year  C03 by month  C04 by monsoon season
          C05 by year-quarter  C06 by province  C07 by maritime zone  C08 by vessel  C09 by 1° cell  C10 by 5° cell
          C11 catch and effort, IOTC format (1° x month)   C12 size frequency, IOTC format (5° x month, 2-cm FL)
          C13 standardised CPUE by fishing season (kg, length-based kg and numbers per 1,000 sets; bootstrap CI over vessels)
  kg CPUE is given with the crew-reported weight (main) and the length-based weight TW_calc_kg from script 01
  (TN_Count x lab-predicted mean weight; columns *_kg_calc_*, sensitivity); numbers CPUE uses TN_Count only
  figures: C_F01 kg per set by fishing season   C_F02 by month   C_F03 size-class numbers per
          set by season   C_F04 juveniles and mature fish per set (tables keep per 1,000 sets; t per 1,000 sets = kg per set)
          C_F05 nominal vs standardised CPUE (fish numbers, relative, mean = 1); kg in tables C01, C11, C13
  maps (1°): C_M01 sets  C_M02 kg per set  C_M03 fish per set  C_M04 juveniles per set
             C_M05 catch-weighted mean FL  C_M06 % juveniles (catch-weighted)
  map (5°):  C_M07 fish measured per 5° cell, labelled with fish per 1,000 kg (IOTC size-data grid)
  size categories (< 60, 60-75, 75-L50 juveniles; L50-130, >= 130 cm FL mature; catch-weighted):
             C14 / C_F06 by maritime zone, C_M09 map of zone pies, C15 / C_M08 pies per 5° cell (IOTC size grid)
  C_M10 yellowfin caught (numbers) per 1° cell by calendar quarter (IOTC catch grid)
  C16 yellowfin catch by calendar year (part-years flagged; for comparison with IOTC nominal catches), C16b year x 1° cell
  C_F07 fish caught by calendar year (numbers)   C_M11 fish caught per 1° cell, one panel per calendar year
  (weights in kg are kept in C16 only: crew-estimated weights are biased low; numbers are the main unit)
Run after 01 (needs only the cleaned data from 01). Script 13 reads C01 and C13 into Chapter4_summary.xlsx.
"""
import numpy as np
import textwrap
import pandas as pd
import importlib, cbop_config
importlib.reload(cbop_config)          # always use the latest cbop_config.py (Jupyter caches modules)
from cbop_config import *

N_BOOT_CPUE = 1000
MIN_SETS_CELL = 10          # cells with fewer sets are not mapped for CPUE
MIN_FISH_CELL = 10          # cells with fewer measured fish are not mapped for length
MIN_VESSELS_CELL = 3        # rate and size maps: cells fished by fewer vessels are not shown (one or two boats are
                            # not a robust cell value; IOTC confidentiality rule for fine-scale data, Res. 12/02)
# SIZE_EDGES, SIZE_NAMES, SIZE_COL: standard size categories from cbop_config.py
rng = np.random.default_rng(2026)

rec, lng = load_clean()
allrec = load_all()
if "is_fishing_activity" in allrec:
    allrec = allrec[allrec["is_fishing_activity"].astype(bool)]
allrec = allrec[allrec["Fishing_Date"].between(pd.Timestamp(START_DATE), pd.Timestamp(END_DATE))] \
    if "Fishing_Date" in allrec else allrec
rec = rec[rec["set_id"].isin(allrec["set_id"])] if "set_id" in rec else rec
for d_ in (allrec, rec, lng):
    d_["quarter"] = pd.to_datetime(d_["Fishing_Date"]).dt.quarter
    d_["year_quarter"] = d_["year"].astype(str) + "-Q" + d_["quarter"].astype(str)
    for deg in (1, 5):
        clat = np.floor(d_["lat"] / deg) * deg
        clon = np.floor(d_["lon"] / deg) * deg
        d_[f"cell_{deg}"] = np.where(d_["lat"].notna() & d_["lon"].notna(),
                                     clat.map(lambda v: f"{v:.0f}") + "N_" + clon.map(lambda v: f"{v:.0f}") + "E", None)
        d_[f"clat_{deg}"], d_[f"clon_{deg}"] = clat, clon

# ---------------------------------------------------------------- one row per set (effort)
net_col = "Length_Net_km_New" if "Length_Net_km_New" in allrec else None
first = lambda v: v.dropna().iloc[0] if v.notna().any() else np.nan
agg = {"fishing_day_id": "first", "trip_id": "first", "Reg_no": "first", "fishing_season": "first", "year": "first",
       "month": "first", "monsoon_season": "first", "year_quarter": "first", "province": first, "maritime_zone": first,
       "cell_1": first, "cell_5": first, "clat_1": first, "clon_1": first, "clat_5": first, "clon_5": first}
if net_col:
    allrec[net_col] = pd.to_numeric(allrec[net_col], errors="coerce")
    agg[net_col] = "max"
sets = allrec.groupby("set_id").agg(agg)
# yft_kg = crew-reported weight (visual estimate, main); yft_kg_calc = length-based weight from script 01
# (TN_Count x lab-predicted mean weight, TW_calc_kg), used as a sensitivity run for every CPUE in kg.
if "TW_calc_kg" not in rec:
    print("NOTE: clean records have no TW_calc_kg - rerun script 01. Calculating it here (no stratum fallback).")
    rec["TW_calc_kg"] = calc_catch_weight(rec, lng)["TW_calc_kg"].to_numpy()
yc = rec.groupby("set_id").agg(yft_n=("TN_Count", "sum"), yft_kg=("TW_kg", "sum"), yft_kg_calc=("TW_calc_kg", "sum"))
sets = sets.join(yc).fillna({"yft_n": 0, "yft_kg": 0, "yft_kg_calc": 0})
sets["has_yft"] = sets["yft_n"] > 0
print(f"sets: {len(sets)}, fishing days: {sets['fishing_day_id'].nunique()}, sets with yellowfin: {int(sets['has_yft'].sum())}")

# catch-at-length by set and size class (raised numbers), and length summaries
lng["size_class"] = pd.cut(lng["FL_cm"], SIZE_EDGES, right=False, labels=SIZE_NAMES)


def has_groups(by):
    cols = [by] if isinstance(by, str) else by
    return all(c in sets and sets[c].notna().any() for c in cols)


def cpue_table(by):
    if not has_groups(by):
        print(f"   {by}: no values (e.g. map layers not available) - table skipped")
        return pd.DataFrame()
    g = sets.groupby(by, dropna=True)
    t = pd.DataFrame({"vessels": g["Reg_no"].nunique(), "trips": g["trip_id"].nunique(), "sets": g.size(),
                      "fishing_days": g["fishing_day_id"].nunique(), "sets_with_yft": g["has_yft"].sum(),
                      "yft_n": g["yft_n"].sum(), "yft_kg": g["yft_kg"].sum(), "yft_kg_calc": g["yft_kg_calc"].sum()})
    t["pct_sets_with_yft"] = 100 * t["sets_with_yft"] / t["sets"]
    t["yft_n_per_1000_sets"] = 1000 * t["yft_n"] / t["sets"]
    t["yft_kg_per_1000_sets"] = 1000 * t["yft_kg"] / t["sets"]
    t["yft_n_per_100_fishing_days"] = 100 * t["yft_n"] / t["fishing_days"]
    t["yft_kg_per_100_fishing_days"] = 100 * t["yft_kg"] / t["fishing_days"]
    t["yft_kg_calc_per_1000_sets"] = 1000 * t["yft_kg_calc"] / t["sets"]
    t["yft_kg_calc_per_100_fishing_days"] = 100 * t["yft_kg_calc"] / t["fishing_days"]
    t["calc_over_reported_kg"] = t["yft_kg_calc"] / t["yft_kg"]
    if net_col:
        s_ = sets[sets[net_col] > 0]
        gk = s_.groupby(by)
        t["net_km_recorded"] = gk[net_col].sum()
        t["yft_kg_per_1000_km_net"] = 1000 * gk["yft_kg"].sum() / t["net_km_recorded"]
    # size composition of the catch (catch-weighted), as numbers per 1,000 sets
    gl = lng.groupby(by)
    t["fish_measured"] = gl.size()
    cls = lng.pivot_table(index=by, columns="size_class", values="w_catch", aggfunc="sum", observed=False).fillna(0)
    for c in SIZE_NAMES:
        t[f"n_{c}_cm_per_1000_sets"] = 1000 * cls.get(c, 0) / t["sets"]
    juv = lng.assign(_j=lng["w_catch"] * (lng["FL_cm"] < L50)).groupby(by)["_j"].sum()
    tot = gl["w_catch"].sum()
    t["juveniles_per_1000_sets"] = 1000 * t["yft_n"] * (juv / tot).reindex(t.index) / t["sets"]
    t["mature_per_1000_sets"] = 1000 * t["yft_n"] * (1 - juv / tot).reindex(t.index) / t["sets"]
    t["pct_juveniles_catch_weighted"] = 100 * (juv / tot).reindex(t.index)
    t["mean_FL_catch_weighted"] = gl[["FL_cm", "w_catch"]].apply(lambda d: wmean(d["FL_cm"], d["w_catch"]))
    t["median_FL_catch_weighted"] = gl[["FL_cm", "w_catch"]].apply(lambda d: wquantile(d["FL_cm"], d["w_catch"], 0.5))
    t["median_FL_unweighted"] = gl["FL_cm"].median()
    return t


# ---------------------------------------------------------------- C01 by fishing season, with trip bootstrap
C01 = cpue_table("fishing_season")
tripsum = sets.groupby(["fishing_season", "trip_id"]).agg(sets=("yft_n", "size"), fdays=("fishing_day_id", "nunique"),
                                                          n=("yft_n", "sum"), kg=("yft_kg", "sum"),
                                                          kg_calc=("yft_kg_calc", "sum"))
for s_, d_ in tripsum.groupby(level=0):
    a_ = d_.to_numpy(float)
    idx = rng.integers(0, len(a_), size=(N_BOOT_CPUE, len(a_)))
    S = a_[idx].sum(axis=1)                                    # sets, fdays, n, kg, kg_calc
    for j_, nm, scale, den in [(2, "yft_n_per_1000_sets", 1000, 0), (3, "yft_kg_per_1000_sets", 1000, 0),
                               (2, "yft_n_per_100_fishing_days", 100, 1), (3, "yft_kg_per_100_fishing_days", 100, 1),
                               (4, "yft_kg_calc_per_1000_sets", 1000, 0)]:
        v = scale * S[:, j_] / S[:, den]
        C01.loc[s_, f"{nm}_CI95"] = f"{np.percentile(v, 2.5):.0f}-{np.percentile(v, 97.5):.0f}"
C01["note"] = ("nominal (not standardised); CI = bootstrap of trips within season; kg = crew-reported weight, "
               "kg_calc = length-based weight (TN_Count x lab-predicted mean weight; sensitivity)")
save_table(C01.round(2), "C01_cpue_by_fishing_season")
print(C01[["vessels", "sets", "yft_n_per_1000_sets", "yft_n_per_1000_sets_CI95", "yft_kg_per_1000_sets",
           "yft_kg_per_1000_sets_CI95", "pct_juveniles_catch_weighted"]].round(1).to_string())

save_table(cpue_table("year").round(2), "C02_cpue_by_calendar_year")
C03 = cpue_table("month")
C03 = C03.reindex([m for m in [8, 9, 10, 11, 12, 1, 2, 3, 4, 5] if m in C03.index])
save_table(C03.round(2), "C03_cpue_by_month")
C04 = cpue_table("monsoon_season")
save_table(C04.reindex([s_ for s_ in SEASON_ORDER if s_ in C04.index]).round(2), "C04_cpue_by_monsoon_season")
save_table(cpue_table("year_quarter").round(2), "C05_cpue_by_year_quarter")
C06 = cpue_table("province")
if len(C06):
    save_table(C06.round(2), "C06_cpue_by_province")
C07 = cpue_table("maritime_zone")
if len(C07):
    save_table(C07.reindex([z for z in ZONE_ORDER + ["On land"] if z in C07.index]).round(2), "C07_cpue_by_maritime_zone")
save_table(cpue_table("Reg_no").round(2), "C08_cpue_by_vessel")
C09 = cpue_table(["cell_1", "clat_1", "clon_1"]).reset_index()
save_table(C09.round(2), "C09_cpue_by_1deg_cell", index=False)
C10 = cpue_table(["cell_5", "clat_5", "clon_5"]).reset_index()
C10["catch_t"] = C10["yft_kg"] / 1000
C10["fish_measured_per_tonne"] = C10["fish_measured"] / C10["catch_t"]
save_table(C10.round(2), "C10_cpue_by_5deg_cell", index=False)

# ---------------------------------------------------------------- C11 / C12 IOTC formats
ce = sets.dropna(subset=["cell_1"]).groupby(["year", "month", "clat_1", "clon_1"]).agg(
    sets=("yft_n", "size"), fishing_days=("fishing_day_id", "nunique"), yft_number=("yft_n", "sum"),
    yft_kg=("yft_kg", "sum"), yft_kg_length_based=("yft_kg_calc", "sum"),
    **({"net_km": (net_col, "sum")} if net_col else {})).reset_index()
ce.insert(2, "gear", "gillnet")
ce = ce.rename(columns={"clat_1": "lat_1deg_south_edge", "clon_1": "lon_1deg_west_edge"})
save_table(ce.round(2), "C11_catch_effort_IOTC_format_1deg_month", index=False)
lng["SFL_class_2cm"] = iotc_class_sfl(lng["FL_cm"])          # IOTC yellowfin classes: 10, 12, ... 238 cm straight FL
sf = lng.dropna(subset=["cell_5"]).groupby(["year", "month", "clat_5", "clon_5", "SFL_class_2cm"]).agg(
    fish_measured=("FL_cm", "size"), raised_fish=("w_catch", "sum")).reset_index()
sf.insert(2, "gear", "gillnet")
sf = sf.rename(columns={"clat_5": "lat_5deg_south_edge", "clon_5": "lon_5deg_west_edge"})
save_table(sf.round(1), "C12_size_frequency_IOTC_format_5deg_month_SFL", index=False)

# ---------------------------------------------------------------- figures
seas = C01.index.tolist()
# C_F01: one panel, catch rate in weight (the unit IOTC uses for gillnet CPUE); numbers are in table C01
fig, ax = plt.subplots(figsize=(7, 4))
col = "yft_kg_per_1000_sets"
ci = C01[f"{col}_CI95"].str.split("-", expand=True).astype(float)
y = C01[col].to_numpy(float) / 1000
ax.errorbar(range(len(seas)), y, yerr=[y - ci[0].to_numpy() / 1000, ci[1].to_numpy() / 1000 - y], fmt="o-", color=C_BAR,
            capsize=3, lw=1.6, ms=6, label="crew-reported weight")
ci_c = C01["yft_kg_calc_per_1000_sets_CI95"].str.split("-", expand=True).astype(float)
y_c = C01["yft_kg_calc_per_1000_sets"].to_numpy(float) / 1000
ax.errorbar(np.arange(len(seas)) + 0.08, y_c, yerr=[y_c - ci_c[0].to_numpy() / 1000, ci_c[1].to_numpy() / 1000 - y_c],
            fmt="s--", color="#f28e5b", mfc="white", capsize=3, lw=1.2, ms=5, label="length-based weight (sensitivity)")
ax.legend(loc="lower right", fontsize=8.5)
ax.set_xticks(range(len(seas)), seas)
# 5 Dec 2026 review: one CPUE unit in every figure, kg per set and fish per set (t per 1,000 sets = kg per set)
ax.set_xlabel("Fishing season (Aug-May)"); ax.set_ylabel("Yellowfin catch (kg per set)"); ax.set_ylim(bottom=0)
ax.set_title("Nominal yellowfin CPUE by fishing season (95% CI, trips resampled)")
savefig(fig, "C_F01_cpue_by_fishing_season")

# C_F02: one panel, by month
fig, ax = plt.subplots(figsize=(7, 4))
mlab = {8: "Aug", 9: "Sep", 10: "Oct", 11: "Nov", 12: "Dec", 1: "Jan", 2: "Feb", 3: "Mar", 4: "Apr", 5: "May"}
ax.bar([mlab[m] for m in C03.index], C03["yft_kg_per_1000_sets"] / 1000, color=C_BAR, width=0.7)
ax.set_xlabel("Month (all fishing seasons pooled)"); ax.set_ylabel("Yellowfin catch (kg per set)")
ax.set_title("Nominal yellowfin CPUE by month")
savefig(fig, "C_F02_cpue_by_month")

fig, ax = plt.subplots(figsize=(7.5, 4))
bottom = np.zeros(len(seas))
for c, col_ in zip(SIZE_NAMES, SIZE_COL):          # same colours as C_F06, C_M08, C_M09 and M01
    v = C01[f"n_{c}_cm_per_1000_sets"].to_numpy(float) / 1000          # fish per set
    ax.bar(seas, v, bottom=bottom, color=col_, edgecolor="white", lw=0.5, label=f"{c} cm FL")
    bottom += v
ax.set_ylabel("Yellowfin per set (numbers)")
ax.legend(title="Size class (FL)", fontsize=8, ncol=1, loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False)
ax.set_xlabel("Fishing season (Aug-May)")
ax.set_title("Catch per set by size class and fishing season")
fig.tight_layout()
savefig(fig, "C_F03_size_class_cpue_by_fishing_season")

# C_F04: one panel, juvenile and mature catch rates (the size of the catch is in F06 and F20)
fig, ax = plt.subplots(figsize=(7, 4))
ax.plot(seas, C01["juveniles_per_1000_sets"] / 1000, "o-", color=C_JUV, lw=1.8, ms=6, label=f"juveniles (< L50, {L50:.1f} cm FL)")
ax.plot(seas, C01["mature_per_1000_sets"] / 1000, "s-", color=C_MAT, lw=1.8, ms=6, label="mature (≥ L50)")
ax.set_ylim(0, 1.15 * C01["juveniles_per_1000_sets"].max() / 1000)
ax.set_xlabel("Fishing season (Aug-May)"); ax.set_ylabel("Yellowfin per set (numbers)")
ax.legend(loc="center right", fontsize=8.5)
ax.set_title("Catch rate of juvenile and mature yellowfin by fishing season")
savefig(fig, "C_F04_juveniles_and_mature_per_set_by_season")
_old = FIG_DIR / "C_F04_juveniles_mature_and_length_by_season.png"      # name before 5 Dec 2026: renamed, not deleted
if _old.exists():
    _old.replace(FIG_DIR / "_replaced_C_F04_juveniles_mature_and_length_by_season.png")

# ---------------------------------------------------------------- maps
layers = load_map_layers(verbose=False)
xlim, ylim = map_extent(allrec["lat"], allrec["lon"], layers)


def cell_map(t, deg, col, title, label, fname, min_col=None, min_val=0, cmap=light_cmap(MAP_CMAP["effort"]), annotate=None,
             lims=None, norm=None, scale=1.0, min_vessels=None):
    g = t.dropna(subset=[f"clat_{deg}", f"clon_{deg}"])
    if min_col:
        g = g[g[min_col] >= min_val]
    n_hidden = 0
    if min_vessels and "vessels" in g:
        n_hidden = int((g["vessels"] < min_vessels).sum()); g = g[g["vessels"] >= min_vessels]
    x0, y0 = np.floor(xlim[0] / deg) * deg, np.floor(ylim[0] / deg) * deg
    lons = np.arange(x0, xlim[1] + deg, deg)
    lats = np.arange(y0, ylim[1] + deg, deg)
    Z = np.full((len(lats), len(lons)), np.nan)
    for _, r in g.iterrows():
        i = int(round((r[f"clat_{deg}"] - lats[0]) / deg)); j = int(round((r[f"clon_{deg}"] - lons[0]) / deg))
        if 0 <= i < len(lats) and 0 <= j < len(lons):
            Z[i, j] = r[col] * scale
    fig, ax = base_map(layers, xlim, ylim, title)
    is_count = isinstance(norm, str) and norm == "count"
    if is_count:
        norm = count_norm(Z)
    kw_ = dict(norm=norm) if norm is not None else dict(vmin=lims[0] if lims else None, vmax=lims[1] if lims else None)
    m = grid_mesh(ax, lons, lats, Z, deg, cmap=cmap, lw=0.6, **kw_)
    draw_layers(ax, layers, top=True)
    if annotate:                                   # label at the cell centre, pulled inside the map frame
        for _, r in g.iterrows():
            if np.isfinite(r[annotate]):
                cx_ = min(max(r[f"clon_{deg}"] + deg / 2, xlim[0] + 0.4), xlim[1] - 0.4)
                cy_ = min(max(r[f"clat_{deg}"] + deg / 2, ylim[0] + 0.3), ylim[1] - 0.3)
                ax.text(cx_, cy_, f"{r[annotate]:.0f} fish per 1,000 kg", ha="center",
                        va="center", fontsize=8, color="#0b0b0b", zorder=6,
                        bbox=dict(fc="white", ec="none", alpha=0.8, pad=1.5))
    layer_legend(ax)
    if min_vessels:
        ax.text(0.01, 0.01, f"cells fished by < {min_vessels} vessels not shown ({n_hidden} cell{'' if n_hidden == 1 else 's'})", transform=ax.transAxes,
                fontsize=7, color=C_TEXT2, ha="left", va="bottom", zorder=7)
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
    ax.set_xlim(xlim); ax.set_ylim(ylim)
    savefig(fig, fname, MAP_DIR)


cell_map(C09, 1, "sets", "Observed fishing effort: sets per 1° cell (all species)", "Sets (log scale)", "C_M01_effort_sets_1deg",
         norm="count")
cell_map(C09, 1, "yft_kg_per_1000_sets", f"Yellowfin catch per set, 1° cells (≥ {MIN_SETS_CELL} sets; nominal)",
         "Catch per set (kg, crew-reported)", "C_M02_cpue_kg_1deg", "sets", MIN_SETS_CELL, cmap=light_cmap(MAP_CMAP["catch"]), scale=0.001,
         min_vessels=MIN_VESSELS_CELL)
cell_map(C09, 1, "yft_n_per_1000_sets", f"Yellowfin per set, 1° cells (≥ {MIN_SETS_CELL} sets; nominal)",
         "Yellowfin per set (number)", "C_M03_cpue_numbers_1deg", "sets", MIN_SETS_CELL, cmap=light_cmap(MAP_CMAP["catch"]), scale=0.001,
         min_vessels=MIN_VESSELS_CELL)
cell_map(C09, 1, "juveniles_per_1000_sets", f"Juveniles (< {L50:.1f} cm FL) per set, 1° cells (≥ {MIN_SETS_CELL} sets; nominal)",
         "Juveniles per set (number)", "C_M04_juveniles_per_1000_sets_1deg", "sets", MIN_SETS_CELL, cmap=light_cmap(MAP_CMAP["catch"]),
         scale=0.001, min_vessels=MIN_VESSELS_CELL)
cell_map(C09, 1, "mean_FL_catch_weighted", f"Catch-weighted mean fork length, 1° cells (≥ {MIN_FISH_CELL} fish measured)",
         "Mean FL (cm)", "C_M05_mean_FL_1deg", "fish_measured", MIN_FISH_CELL, cmap=juv_mat_cmap(), norm=size_norm(),
         min_vessels=MIN_VESSELS_CELL)
cell_map(C09, 1, "pct_juveniles_catch_weighted", f"% juveniles (< {L50:g} cm FL), catch-weighted, 1° cells (≥ {MIN_FISH_CELL} fish)",
         "% juveniles", "C_M06_pct_juveniles_1deg", "fish_measured", MIN_FISH_CELL, cmap=juv_seq_cmap(), norm=juv_norm(),
         min_vessels=MIN_VESSELS_CELL)
cell_map(C10, 5, "fish_measured", "Fish measured per 5° cell; labels: fish per 1,000 kg of catch",
         "Fish measured (log scale)", "C_M07_size_sampling_5deg", cmap=light_cmap(MAP_CMAP["effort"]),
         annotate="fish_measured_per_tonne", norm="count")

# ---------------------------------------------------------------- size categories by maritime zone and by 5° cell
# Fisheries-management view: where (zone, grid cell) is the catch made, and of which sizes? Size categories as in
# C03: < 60, 60-75, 75-L50 (juveniles) and L50-130, >= 130 cm FL (mature). Shares are catch-weighted (raised
# numbers, as the catch-at-length), so they are shares of the CATCH; unweighted shares are given for comparison.
from matplotlib.patches import Wedge, Patch
from matplotlib.transforms import Affine2D


def size_comp(d):
    w = d["w_catch"].to_numpy(float)
    out = {"fish_measured": len(d), "vessels": d["Reg_no"].nunique(),
           "catch_t_recorded": d.drop_duplicates("row_id")["TW_kg"].sum() / 1000 if "TW_kg" in d else np.nan,
           "fish_in_catch_raised": w.sum()}
    for c_ in SIZE_NAMES:
        m_ = (d["size_class"] == c_).to_numpy()
        out[f"% {c_} cm (catch-weighted)"] = 100 * w[m_].sum() / w.sum() if w.sum() > 0 else np.nan
    for c_ in SIZE_NAMES:
        out[f"% {c_} cm (unweighted)"] = 100 * (d["size_class"] == c_).mean()
    out["% juveniles (< L50, catch-weighted)"] = 100 * w[(d["FL_cm"] < L50).to_numpy()].sum() / w.sum()
    out["mean FL (catch-weighted)"] = wmean(d["FL_cm"], w)
    out["median FL (catch-weighted)"] = wquantile(d["FL_cm"], w, 0.5)
    out["lat (catch-weighted centre)"] = wmean(d["lat"], w) if d["lat"].notna().any() else np.nan
    out["lon (catch-weighted centre)"] = wmean(d["lon"], w) if d["lon"].notna().any() else np.nan
    ok_ = d["lat"].notna() & d["lon"].notna()
    if ok_.any() and np.isfinite(out["lat (catch-weighted centre)"]):     # marker: real position nearest the centre
        dd_ = (d.loc[ok_, "lat"] - out["lat (catch-weighted centre)"]) ** 2 + \
              ((d.loc[ok_, "lon"] - out["lon (catch-weighted centre)"]) * np.cos(np.radians(out["lat (catch-weighted centre)"]))) ** 2
        i_ = dd_.idxmin()
        out["lat (marker)"], out["lon (marker)"] = d.at[i_, "lat"], d.at[i_, "lon"]
    else:
        out["lat (marker)"], out["lon (marker)"] = np.nan, np.nan
    return pd.Series(out)


def draw_pie(ax, x, y, r, shares, cos_lat):
    """Pie of size categories at (x, y); r in degrees of longitude; drawn round on the latitude-corrected map."""
    tr = Affine2D().scale(1.0, cos_lat).translate(x, y) + ax.transData
    a0 = 90.0
    for sh_, col_ in zip(shares, SIZE_COL):
        if sh_ > 0:
            ax.add_patch(Wedge((0, 0), r, a0 - 360 * sh_ / 100, a0, facecolor=col_, edgecolor="white", lw=0.4,
                               transform=tr, zorder=6))
            a0 -= 360 * sh_ / 100


size_handles = [Patch(facecolor=c_, label=f"{n_} cm") for n_, c_ in zip(SIZE_NAMES, SIZE_COL)]
cw_cols = [f"% {c_} cm (catch-weighted)" for c_ in SIZE_NAMES]
cos_lat = np.cos(np.radians(np.mean(ylim)))

# C14 / C_F06 / C_M09 by maritime zone
zl_ = lng.dropna(subset=["maritime_zone"]) if "maritime_zone" in lng else lng.iloc[0:0]
if len(zl_):
    C14 = zl_.groupby("maritime_zone", observed=True).apply(size_comp, include_groups=False)
    C14 = C14.reindex([z for z in ZONE_ORDER + ["On land"] if z in C14.index])
    save_table(C14.round(2), "C14_size_categories_by_maritime_zone")
    # stacked bars, coast -> offshore
    fig, ax = plt.subplots(figsize=(9, 0.6 * len(C14) + 1.6))
    left = np.zeros(len(C14))
    for c_, col_, n_ in zip(cw_cols, SIZE_COL, SIZE_NAMES):
        v = C14[c_].to_numpy(float)
        ax.barh(range(len(C14)), v, left=left, color=col_, edgecolor="white", lw=0.6, label=f"{n_} cm")
        for i_, (l_, v_) in enumerate(zip(left, v)):
            if v_ >= 7:
                ax.text(l_ + v_ / 2, i_, f"{v_:.0f}", ha="center", va="center", fontsize=7,
                        color="white" if col_ in (SIZE_COL[2], SIZE_COL[4]) else "#0b0b0b")
        left += v
    ax.set_yticks(range(len(C14)), [f"{z}\n(n = {int(r_['fish_measured'])}, {int(r_['vessels'])} vessels)"
                                    for z, r_ in C14.iterrows()], fontsize=7)
    ax.invert_yaxis(); ax.set_xlim(0, 100); ax.set_xlabel("% of catch (catch-weighted)")
    for i_, (z, r_) in enumerate(C14.iterrows()):
        ax.text(101, i_, f"{r_['% juveniles (< L50, catch-weighted)']:.0f}% juv.\nmean {r_['mean FL (catch-weighted)']:.0f} cm",
                va="center", fontsize=7, color=C_TEXT2)
    ax.legend(frameon=False, fontsize=7, ncol=5, loc="upper center", bbox_to_anchor=(0.5, -0.14 - 0.02 * (6 - len(C14))))
    ax.set_title(f"Size categories of the yellowfin catch by maritime zone (juveniles < L50 = {L50:g} cm FL)", fontsize=10)
    fig.tight_layout(); savefig(fig, "C_F06_size_categories_by_maritime_zone")
    # map + pie strip: zones are nested bands whose centres lie close together, so the map marks each zone's
    # catch-weighted centre with its number, and the pies (area ~ catch) are drawn in a strip below, coast -> offshore
    z_ = C14.dropna(subset=["lat (catch-weighted centre)"])
    if len(z_):
        nz = len(z_)
        fig = plt.figure(figsize=(8.5, 9.2))
        gs = fig.add_gridspec(2, 1, height_ratios=[3.2, 1.25], hspace=0.28)
        ax = fig.add_subplot(gs[0])
        base_map(layers, xlim, ylim, "Size categories of the catch by maritime zone (catch-weighted)", ax=ax)
        draw_layers(ax, layers, top=True)
        for k_, (z, r_) in enumerate(z_.iterrows(), 1):
            ax.scatter([r_["lon (marker)"]], [r_["lat (marker)"]], s=150, color="white",
                       edgecolor="#0b0b0b", lw=0.8, zorder=7)
            ax.text(r_["lon (marker)"], r_["lat (marker)"], str(k_), ha="center",
                    va="center", fontsize=7, zorder=8)
        layer_legend(ax, where="right"); ax.set_xlim(xlim); ax.set_ylim(ylim)
        ax2 = fig.add_subplot(gs[1]); ax2.set_xlim(0, nz); ax2.set_ylim(-1.15, 0.62); ax2.set_aspect("equal"); ax2.axis("off")
        tot_ = z_["fish_in_catch_raised"].max()
        for k_, (z, r_) in enumerate(z_.iterrows()):
            rr = max(0.45 * np.sqrt(r_["fish_in_catch_raised"] / tot_), 0.12)
            a0 = 90.0
            for sh_, col_ in zip(r_[cw_cols].to_numpy(float), SIZE_COL):
                if sh_ > 0:
                    ax2.add_patch(Wedge((k_ + 0.5, 0.1), rr, a0 - 3.6 * sh_, a0, facecolor=col_, edgecolor="white", lw=0.5))
                    a0 -= 3.6 * sh_
            ax2.text(k_ + 0.5, -0.42, f"{k_ + 1}. {textwrap.fill(z, 16)}\n{r_['% juveniles (< L50, catch-weighted)']:.0f}% "
                     f"juveniles\nn = {int(r_['fish_measured'])}", ha="center", va="top", fontsize=6.3)
        ax2.legend(handles=size_handles, title=f"Size category (FL); pie area proportional to catch (largest pie = {tot_:,.0f} fish in the catch)",
                   fontsize=7, title_fontsize=7,
                   frameon=False, ncol=5, loc="lower center", bbox_to_anchor=(0.5, 0.92))
        savefig(fig, "C_M09_size_categories_by_maritime_zone", MAP_DIR)

# C15 / C_M08 by 5° cell (IOTC size-data grid): pies, area ~ catch
cl_ = lng.dropna(subset=["cell_5"])
if len(cl_):
    C15 = cl_.groupby(["clat_5", "clon_5"]).apply(size_comp, include_groups=False).reset_index()
    save_table(C15.round(2), "C15_size_categories_by_5deg_cell", index=False)
    fig, ax = base_map(layers, xlim, ylim, "Size categories of the catch per 5° cell (catch-weighted)")
    draw_layers(ax, layers, top=True)
    for v_ in np.arange(np.floor(xlim[0] / 5) * 5, xlim[1] + 5, 5):
        ax.axvline(v_, color="#8a8984", lw=0.5, ls="--", zorder=1)
    for h_ in np.arange(np.floor(ylim[0] / 5) * 5, ylim[1] + 5, 5):
        ax.axhline(h_, color="#8a8984", lw=0.5, ls="--", zorder=1)
    tot_ = C15["fish_in_catch_raised"].max()
    for _, r_ in C15[C15["fish_measured"] >= MIN_FISH_CELL].iterrows():
        rr = max(1.2 * np.sqrt(r_["fish_in_catch_raised"] / tot_), 0.25)   # largest pie fits inside its 5° cell
        cx, cy = r_["clon_5"] + 2.5, r_["clat_5"] + 2.5
        # keep the whole pie and its label (below it) inside the map frame
        cx = min(max(cx, xlim[0] + rr + 0.1), xlim[1] - rr - 0.1)
        cy = min(max(cy, ylim[0] + rr * cos_lat + 0.55), ylim[1] - rr * cos_lat - 0.1)
        draw_pie(ax, cx, cy, rr, r_[cw_cols].to_numpy(float), cos_lat)
        ax.text(cx, cy - rr * cos_lat - 0.15, f"{int(r_['fish_measured']):,} measured, "
                f"{r_['% juveniles (< L50, catch-weighted)']:.0f}% juv.", ha="center", va="top", fontsize=6.5, zorder=7,
                bbox=dict(fc="white", ec="none", alpha=0.85, pad=1))
    lg_sz_ = ax.add_artist(ax.legend(handles=size_handles, title=f"Size category (cm FL)\npie area = catch in numbers\n(largest pie = {tot_:,.0f} fish)", fontsize=7,
                            title_fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.02, 1.0)))
    lg_sz_._keep_outside = True                     # size key beside the map: inside it would cover the coastline
    lg_ly_ = layer_legend(ax, where="right"); ax.set_xlim(xlim); ax.set_ylim(ylim)
    if lg_ly_ is not None:
        lg_ly_._keep_outside = True
    savefig(fig, "C_M08_size_categories_5deg", MAP_DIR)

# C_M10 yellowfin caught (numbers) per 1° cell by calendar quarter (IOTC catch-effort grid, summarised by quarter);
# numbers, not tonnes: crew-estimated weights are biased low
q_ = rec.dropna(subset=["cell_1"]).groupby(["quarter", "clat_1", "clon_1"])["TN_Count"].sum().reset_index()
q_ = q_[q_["TN_Count"] > 0]
if len(q_):
    fig, axes = plt.subplots(2, 2, figsize=(11, 9), squeeze=False)
    norm_q = count_norm(q_["TN_Count"].to_numpy(float))
    lons = np.arange(np.floor(xlim[0]), xlim[1] + 1, 1.0); lats = np.arange(np.floor(ylim[0]), ylim[1] + 1, 1.0)
    for k_, qq in enumerate([1, 2, 3, 4]):
        ax = axes[k_ // 2][k_ % 2]
        Z = np.full((len(lats), len(lons)), np.nan)
        for _, r_ in q_[q_["quarter"] == qq].iterrows():
            i, j = int(r_["clat_1"] - lats[0]), int(r_["clon_1"] - lons[0])
            if 0 <= i < len(lats) and 0 <= j < len(lons):
                Z[i, j] = r_["TN_Count"]
        base_map(layers, xlim, ylim, f"Q{qq} ({['Jan-Mar', 'Apr-Jun; fished Apr-May', 'Jul-Sep; fished Aug-Sep', 'Oct-Dec'][qq - 1]})", ax=ax)
        m = grid_mesh(ax, lons, lats, Z, 1.0, cmap=light_cmap(MAP_CMAP["catch"]), norm=norm_q)
        draw_layers(ax, layers, top=True); ax.set_xlim(xlim); ax.set_ylim(ylim)
    layer_legend(axes[1][0], fig=fig)                   # one legend under all four panels
    fig.subplots_adjust(bottom=0.12)
    cb = fig.colorbar(m, ax=axes, shrink=0.6); cb.set_label("Yellowfin caught (number, log scale)"); cb.outline.set_visible(False)
    format_count_colorbar(cb)
    fig.suptitle("Yellowfin caught per 1° cell by calendar quarter (observed vessels)", fontsize=11)
    savefig(fig, "C_M10_catch_by_quarter_1deg", MAP_DIR)

# ---------------------------------------------------------------- C16 / C_F07 / C_M11 yearly catch (calendar year)
# IOTC reports catches by CALENDAR year, while this thesis analyses Aug-May fishing seasons. These outputs give the
# observed yellowfin catch per calendar year for comparison with IOTC nominal catches. The first and last years are
# part-years (only the months observed), so they are flagged and drawn lighter. Observed vessels only: not raised to
# the fleet, so this is NOT Pakistan's total yellowfin catch.
_MON = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
_open = sorted(set(range(1, 13)) - set(CLOSED_MONTHS)) if EXCLUDE_CLOSED_MONTHS else list(range(1, 13))
yr_ = cpue_table("year")
if len(yr_):
    yr_ = yr_[["vessels", "trips", "sets", "fishing_days", "yft_n", "yft_kg", "yft_kg_calc", "fish_measured"]].copy()
    yr_.index = yr_.index.astype(int)
    _m = sets.groupby("year")["month"].agg(lambda v: sorted(set(v.dropna().astype(int))))
    yr_["months_observed"] = [len(_m.get(y, [])) for y in yr_.index]
    yr_["first_last_month"] = [f"{_MON[_m[y][0] - 1]}-{_MON[_m[y][-1] - 1]}" if len(_m.get(y, [])) else "" for y in yr_.index]
    yr_["part_year"] = [set(_open) - set(_m.get(y, [])) != set() for y in yr_.index]
    yr_["yft_kg_reported"] = yr_["yft_kg"]
    yr_["yft_kg_length_based"] = yr_["yft_kg_calc"]
    _jw = lng.assign(_j=lng["w_catch"] * (lng["FL_cm"] < L50)).groupby("year")[["_j", "w_catch"]].sum()
    yr_["pct_juveniles_catch_weighted"] = (100 * _jw["_j"] / _jw["w_catch"]).reindex(yr_.index)
    yr_["mean_kg_per_fish_reported"] = yr_["yft_kg"] / yr_["yft_n"]
    yr_ = yr_.drop(columns=["yft_kg", "yft_kg_calc"]).rename(columns={"yft_n": "yft_fish"})
    tot_ = yr_[["vessels", "trips", "sets", "fishing_days", "yft_fish", "fish_measured", "yft_kg_reported", "yft_kg_length_based"]].sum()
    tot_["vessels"] = sets["Reg_no"].nunique(); tot_["trips"] = sets["trip_id"].nunique()
    yr_.loc["Total"] = tot_
    yr_.index.name = "calendar_year"
    _c16 = yr_.copy()
    _c16["part_year"] = _c16["part_year"].map({True: "yes", False: "no", 1: "yes", 0: "no"}).fillna("")
    save_table(_c16.round(2), "C16_yellowfin_catch_by_calendar_year")
    # IOTC-style yearly grid: catch per year x 1° cell (long table, for QGIS and for C_M11)
    yc_ = (rec.dropna(subset=["cell_1"]).groupby(["year", "clat_1", "clon_1"])
           .agg(yft_fish=("TN_Count", "sum"), yft_kg_reported=("TW_kg", "sum"),
                yft_kg_length_based=("TW_calc_kg", "sum")).reset_index())
    yc_ = yc_.merge(sets.dropna(subset=["cell_1"]).groupby(["year", "clat_1", "clon_1"]).size().rename("sets").reset_index(),
                    on=["year", "clat_1", "clon_1"], how="outer").fillna({"yft_fish": 0, "yft_kg_reported": 0, "yft_kg_length_based": 0})
    save_table(yc_.round(3), "C16b_yellowfin_catch_by_calendar_year_1deg", index=False)

    # C_F07 yearly catch in NUMBERS (crew counts are more reliable than crew-estimated weights; tonnes stay in C16 only)
    yy = yr_.drop(index="Total"); years_ = yy.index.astype(int).tolist(); x_ = np.arange(len(years_))
    part_ = yy["part_year"].astype(bool).to_numpy()
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    b_ = ax.bar(x_, yy["yft_fish"], 0.6, color=C_BAR, edgecolor="white", lw=0.5)
    for bb, p_ in zip(b_, part_):
        if p_:
            bb.set_alpha(0.45); bb.set_hatch("///")
    for k_ in range(len(years_)):
        ax.text(x_[k_], yy["yft_fish"].iloc[k_], f"{yy['yft_fish'].iloc[k_]:,.0f}\n{int(yy['vessels'].iloc[k_])} vessels",
                ha="center", va="bottom", fontsize=7, color=C_TEXT2)
    ax.set_xticks(x_, [f"{y}\n({m})" if p else str(y) for y, m, p in zip(years_, yy["first_last_month"], part_)], fontsize=8)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
    ax.set_ylabel("Yellowfin caught (number)")
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(facecolor="white", edgecolor=C_TEXT2, hatch="///", label="part-year (months observed)")],
              loc="upper left", fontsize=8, frameon=False)
    ax.set_title("Yellowfin caught by observed vessels, by calendar year")
    fig.tight_layout()
    savefig(fig, "C_F07_catch_by_calendar_year")

    # C_M11 yellowfin caught (numbers) per 1° cell, one panel per calendar year, one shared log colour scale
    yc_p = yc_[yc_["yft_fish"] > 0]
    if len(yc_p):
        ncol_ = 4 if len(years_) > 6 else 3; nrow_ = int(np.ceil(len(years_) / ncol_))
        fig, axes = plt.subplots(nrow_, ncol_, figsize=(3.1 * ncol_, 2.7 * nrow_ + 0.6), squeeze=False)
        norm_ = count_norm(yc_p["yft_fish"].to_numpy(float))
        lons = np.arange(np.floor(xlim[0]), xlim[1] + 1, 1.0); lats = np.arange(np.floor(ylim[0]), ylim[1] + 1, 1.0)
        m = None
        for a, y_, p_, ml_ in zip(axes.flat, years_, part_, yy["first_last_month"]):
            Z = np.full((len(lats), len(lons)), np.nan)
            for _, r_ in yc_p[yc_p["year"] == y_].iterrows():
                i, j = int(r_["clat_1"] - lats[0]), int(r_["clon_1"] - lons[0])
                if 0 <= i < len(lats) and 0 <= j < len(lons):
                    Z[i, j] = r_["yft_fish"]
            n_ = yy.loc[y_, "yft_fish"]
            base_map(layers, xlim, ylim, f"{y_}{' (' + ml_ + ')' if p_ else ''}: {n_:,.0f} fish", ax=a)
            m = grid_mesh(a, lons, lats, Z, 1.0, cmap=light_cmap(MAP_CMAP["catch"]), norm=norm_)
            draw_layers(a, layers, top=True); a.set_xlim(xlim); a.set_ylim(ylim)
            a.set_xlabel(""); a.set_ylabel(""); a.title.set_fontsize(9)
            a.set_xticks(np.arange(np.ceil(xlim[0] / 4) * 4, xlim[1] + 0.01, 4))      # fewer ticks: no overlap between panels
            a.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.0f}°E"))
            if list(axes.flat).index(a) % ncol_:
                a.set_yticklabels([])                                             # latitude labels in the first column only
            a.tick_params(labelsize=7)
        for a in axes.flat[len(years_):]:
            a.set_visible(False)
        layer_legend(axes.flat[0], fig=fig)
        fig.subplots_adjust(bottom=0.1, top=0.9, wspace=0.12, hspace=0.22)
        cb = fig.colorbar(m, ax=axes, shrink=0.6); cb.set_label("Yellowfin caught (number, log scale)")
        cb.outline.set_visible(False); format_count_colorbar(cb)
        fig.suptitle("Yellowfin caught by observed vessels per 1° cell, by calendar year", fontsize=11)
        savefig(fig, "C_M11_catch_by_calendar_year_1deg", MAP_DIR)
print("done: C01-C16, C_F01-C_F07, C_M01-C_M11")

# ---------------------------------------------------------------- standardised CPUE (delta-lognormal model)
# Answers "is the change in nominal catch rate due to which vessels fished, where and when?". Two parts per set:
#   (1) probability that a set caught yellowfin: logistic regression (IRLS, small ridge penalty);
#   (2) catch of positive sets: log(catch) by least squares.
# Both: ~ fishing season + month + area + vessel (+ log net length when recorded for >= 70% of sets).
# Index for season s = mean over all sets of P(s) x exp(mu(s) + sigma^2 / 2), i.e. every set predicted as if fished
# in season s (other variables as observed). 95% CI: bootstrap of VESSELS (vessels resampled with replacement and
# the model refitted), as clustered intervals elsewhere. It is the standardised catch rate of the OBSERVED FLEET,
# not an index of stock abundance.
N_BOOT_GLM = 200
MONTH_NAME = {8: "Aug", 9: "Sep", 10: "Oct", 11: "Nov", 12: "Dec", 1: "Jan", 2: "Feb", 3: "Mar", 4: "Apr", 5: "May"}
sd = sets.reset_index().copy()
use_zone = sd["maritime_zone"].notna().mean() > 0.5 and sd["maritime_zone"].nunique() > 1
sd["area"] = (sd["maritime_zone"] if use_zone else sd["province"]).astype(object).where(lambda v: v.notna(), "unknown")
sd["month_cat"] = sd["month"].map(MONTH_NAME)
numeric_ = []
if net_col and (sd[net_col] > 0).mean() >= 0.7:
    sd = sd[sd[net_col] > 0].copy()
    sd["log_net_km"] = np.log(sd[net_col])
    numeric_ = ["log_net_km"]
FACT_C = ["fishing_season", "month_cat", "area", "Reg_no"]
SEAS = sorted(sd["fishing_season"].unique())


def delta_index(d, resp):
    """Season index (catch per 1,000 sets) from the delta-lognormal model fitted to d."""
    X, _, _ = glm_design(d, FACT_C, numeric_)
    pos = d[resp] > 0
    bl = logit_irls(X, pos.to_numpy(float))
    Xp = X[pos.to_numpy()]
    yl = np.log(d.loc[pos, resp].to_numpy(float))
    bp, *_ = np.linalg.lstsq(Xp, yl, rcond=None)
    dfree = max(len(yl) - np.linalg.matrix_rank(Xp), 1)
    s2 = float(((yl - Xp @ bp) ** 2).sum() / dfree)
    out = {}
    for s_ in SEAS:
        d2 = d.copy(); d2["fishing_season"] = s_
        X2, _, _ = glm_design_like(d2, d, FACT_C, numeric_)
        p_ = 1 / (1 + np.exp(-np.clip(X2 @ bl, -30, 30)))
        out[s_] = 1000 * float(np.mean(p_ * np.exp(X2 @ bp + s2 / 2)))
    return out, s2, float(pos.mean())


rows13 = []
for resp, lab in [("yft_kg", "kg"), ("yft_kg_calc", "kg (length-based)"), ("yft_n", "number")]:
    est, s2, ppos = delta_index(sd, resp)
    boots = {s_: [] for s_ in SEAS}
    ves = sd["Reg_no"].unique()
    for b_ in range(N_BOOT_GLM):
        pick = rng.choice(ves, size=len(ves), replace=True)
        db = pd.concat([sd[sd["Reg_no"] == v].assign(Reg_no=f"{v}#{i}") for i, v in enumerate(pick)], ignore_index=True)
        if db["fishing_season"].nunique() < 2:
            continue
        try:
            eb, _, _ = delta_index(db, resp)
        except Exception:
            continue
        for s_ in SEAS:
            if (db["fishing_season"] == s_).any():
                boots[s_].append(eb[s_])
    nom = 1000 * sd.groupby("fishing_season")[resp].mean()
    for s_ in SEAS:
        bb = np.array(boots[s_])
        rows13.append({"catch_unit": lab, "fishing_season": s_, "sets": int((sd["fishing_season"] == s_).sum()),
                       "vessels": int(sd.loc[sd["fishing_season"] == s_, "Reg_no"].nunique()),
                       "nominal_per_1000_sets": nom.get(s_, np.nan), "standardised_per_1000_sets": est[s_],
                       "std_CI95_low": np.percentile(bb, 2.5) if len(bb) > 10 else np.nan,
                       "std_CI95_high": np.percentile(bb, 97.5) if len(bb) > 10 else np.nan,
                       "bootstrap_runs": len(bb),
                       "share_positive_sets_season": float((sd.loc[sd["fishing_season"] == s_, resp] > 0).mean()),
                       "share_positive_sets_all_seasons": ppos, "lognormal_sigma2_all_seasons": s2,
                       "reliability": ("poorly determined (< 6 vessels or wide CI); report with caution"
                                       if (sd.loc[sd["fishing_season"] == s_, "Reg_no"].nunique() < 6 or len(bb) <= 10 or
                                           (np.percentile(bb, 97.5) - np.percentile(bb, 2.5)) > 1.5 * est[s_]) else "adequate")})
C13 = pd.DataFrame(rows13)
for u_ in C13["catch_unit"].unique():
    m_ = C13["catch_unit"] == u_
    C13.loc[m_, "nominal_relative"] = C13.loc[m_, "nominal_per_1000_sets"] / C13.loc[m_, "nominal_per_1000_sets"].mean()
    sc_ = C13.loc[m_, "standardised_per_1000_sets"].mean()
    for c_ in ["standardised_per_1000_sets", "std_CI95_low", "std_CI95_high"]:
        C13.loc[m_, c_.replace("_per_1000_sets", "").replace("std_", "standardised_") + "_relative"] = C13.loc[m_, c_] / sc_
C13["model"] = (f"delta-lognormal: P(yellowfin) logistic + log(catch) of positive sets; ~ season + month + "
                f"{'maritime zone' if use_zone else 'province'} + vessel" + (" + log net length" if numeric_ else "") +
                f"; CI = bootstrap of vessels ({N_BOOT_GLM} runs); standardised catch rate of the observed fleet, "
                "not an abundance index" + ("; sets without net length left out, so nominal_per_1000_sets here is for the "
                "modelled sets and can differ slightly from C01" if numeric_ else ""))
save_table(C13.round(3), "C13_standardised_cpue_by_fishing_season", index=False)
print(C13[["catch_unit", "fishing_season", "nominal_per_1000_sets", "standardised_per_1000_sets", "std_CI95_low",
           "std_CI95_high"]].round(1).to_string(index=False))

# C_F05: one panel, CPUE in NUMBERS (crew counts; crew-estimated weights are biased low; kg in table C13)
fig, ax = plt.subplots(figsize=(7, 4))
d_ = C13[C13["catch_unit"] == "number"]
xs = np.arange(len(d_))
poor_ = d_["reliability"].astype(str).str.startswith("poorly").to_numpy()   # < 6 vessels: CI not meaningful
ax.plot(xs, d_["nominal_relative"], "s--", color=C_TEXT2, mfc="white", ms=6, label="nominal")
ax.plot(xs, d_["standardised_relative"], "-", color=C_BAR, lw=1.5, zorder=3)
ok_ = ~poor_
ax.errorbar(xs[ok_], d_["standardised_relative"].to_numpy()[ok_],
            yerr=[(d_["standardised_relative"] - d_["standardised_CI95_low_relative"]).to_numpy()[ok_],
                  (d_["standardised_CI95_high_relative"] - d_["standardised_relative"]).to_numpy()[ok_]],
            fmt="o", color=C_BAR, ms=6, capsize=3, zorder=4, label="standardised, 95% CI")
if poor_.any():
    ax.plot(xs[poor_], d_["standardised_relative"].to_numpy()[poor_], "o", color="white", mec=C_BAR, mew=1.5, ms=6,
            zorder=4, label="standardised, < 6 vessels (no CI)")
ax.axhline(1, color=C_TEXT2, lw=0.6, ls=":")
ax.set_xticks(xs, d_["fishing_season"])
ax.set_xlabel("Fishing season (Aug-May)"); ax.set_ylabel("Relative CPUE (fish per set; mean = 1)")
ax.set_ylim(0, max(1.6, 1.15 * d_.loc[~poor_, "standardised_CI95_high_relative"].max()))
ax.legend(loc="lower right", fontsize=8.5)
ax.set_title("Nominal and standardised yellowfin CPUE (delta-lognormal model)")
savefig(fig, "C_F05_nominal_vs_standardised_cpue")
print("done: C13, C_F05")
