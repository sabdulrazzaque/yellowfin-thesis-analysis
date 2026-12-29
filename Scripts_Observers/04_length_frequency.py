"""
04_length_frequency.py  -  Section 3.6.1 descriptive statistics, length-frequency histograms,
Bhattacharya modal decomposition, and an optional export of the monthly length-frequency table
(for checks in TropFishR or other software; the thesis growth analysis is script 07)

Weighting (cbop_config.py WEIGHTING_MAIN): MAIN = catch-weighted (fish raised to the record catch (RAISE_UNIT) and scaled to
the stratum catch: catch-at-length); unweighted (each measured fish once) is the comparison. Tables with "_w" give
catch-weighted values; T02/T05 without "_w" are unweighted counts (sample sizes).
  T01  length resolution (rounding)   T02/T02w descriptive statistics   T04 fork length by length slot (1st-3rd fish)
  T05/T05w length-frequency tables (BIN_WIDTH = recorded 5 cm classes = 4.66 cm FL)   T05i in the IOTC standard classes (FL, 10-239 cm, 2 cm)
  T06 monthly length-frequency export   T13 descriptives by vessel
  F01  length-frequency histogram (bars = main weighting, outline = the other)   F02-F04 by year, month, province
  F05  Bhattacharya modal decomposition   F14 length frequency by month, all years
  T03  unweighted vs catch-weighted mean, median and % < L50 by fishing season
  T15  sampling intensity: fish measured per tonne of observed catch by fishing season and quarter (IOTC: >= 1 fish/t)
  T16  size frequency in IOTC format: year, quarter, 5° cell, 2-cm straight-FL classes, fish measured and raised
  F18  sampling intensity vs IOTC minimum;  F19 juvenile share by weighting, and catch-at-weight check
  T17  catch-at-length converted to weight (lab LWR on FL up to 96.5 cm, Kaymaram et al. 2014 above), vs recorded,
       for the main weighting, the other raising unit and capped raising factors
"""
import numpy as np
import textwrap
import pandas as pd
import importlib, cbop_config
importlib.reload(cbop_config)          # always use the latest cbop_config.py (Jupyter caches modules)
from cbop_config import *

rec, lng = load_clean()
print(f"measured fish: {len(lng)}")

# ---------------------------------------------------------------- resolution check (justifies class width)
res = pd.Series({
    "share_integer_cm_%": 100 * (lng["CFL_recorded_cm"] % 1 == 0).mean() if "CFL_recorded_cm" in lng else np.nan,
    "share_even_cm_%": 100 * (lng["CFL_recorded_cm"] % 2 == 0).mean() if "CFL_recorded_cm" in lng else np.nan,
    "n_distinct_values": lng["FL_cm"].nunique(),
    "min": lng["FL_cm"].min(), "max": lng["FL_cm"].max()})
save_table(res.round(2).to_frame("value"), "T01_length_resolution")

# ---------------------------------------------------------------- descriptive tables
groups = {"overall": None, "fishing_season": "fishing_season", "calendar_year": "year",
          "monsoon_season": "monsoon_season", "province": "province", "month": "month"}
for name, g in groups.items():
    if g is None:
        t = describe_fl(lng["FL_cm"]).to_frame("overall").T
    else:
        t = lng.groupby(g)["FL_cm"].apply(describe_fl).unstack()
        if g == "monsoon_season":
            t = t.reindex([s for s in SEASON_ORDER if s in t.index])
        if g == "month":
            t = t.reindex([m for m in [8, 9, 10, 11, 12, 1, 2, 3, 4, 5] if m in t.index])
    save_table(t.round(1), f"T02_descriptives_{name}")
print(describe_fl(lng["FL_cm"]).round(1))

# ---------------------------------------------------------------- catch-weighted descriptives (MAIN when WEIGHTING_MAIN = "catch")
def describe_w(d, wcol="w_catch"):
    x, w = d["FL_cm"].to_numpy(float), d[wcol].to_numpy(float)
    q = wquantile(x, w, [0.05, 0.25, 0.5, 0.75, 0.95])
    return pd.Series({"fish_measured": len(x), "raised_fish": w.sum(), "mean": wmean(x, w),
                      "SD": np.sqrt(wmean((x - wmean(x, w)) ** 2, w)), "P5": q[0], "P25": q[1], "median": q[2],
                      "P75": q[3], "P95": q[4], "pct_below_L50": wshare(x < L50, w),
                      f"pct_below_L50_sens_{L50_SENS:.0f}": wshare(x < L50_SENS, w)})
for name, g in groups.items():
    if g is None:
        t = describe_w(lng).to_frame("overall").T
    else:
        t = lng.groupby(g).apply(describe_w, include_groups=False).astype(float)
        if g == "monsoon_season":
            t = t.reindex([s_ for s_ in SEASON_ORDER if s_ in t.index])
        if g == "month":
            t = t.reindex([m for m in [8, 9, 10, 11, 12, 1, 2, 3, 4, 5] if m in t.index])
    if g is not None:
        ves_ = lng.groupby(g)["Reg_no"].nunique().reindex(t.index)
        t["vessels"] = ves_
        t["reliability"] = np.where((t["fish_measured"] < MIN_FISH_GROUP_RELIABLE) | (ves_ < 3),
                                    f"low (< {MIN_FISH_GROUP_RELIABLE} fish or < 3 vessels): report with caution", "")
    save_table(t.round(1), f"T02w_descriptives_{name}_catch_weighted")

# T03: unweighted vs catch-weighted (and capped) by fishing season
def cmp_row(d):
    x = d["FL_cm"].to_numpy(float)
    return pd.Series({"fish_measured": len(x),
                      "unweighted_mean": x.mean(), "catch_weighted_mean": wmean(x, d["w_catch"]),
                      "capped_weights_mean": wmean(x, d["w_catch_capped"]),
                      f"raised_to_{ALT_UNIT}_mean": wmean(x, d["w_catch_alt"]),
                      "unweighted_median": np.median(x), "catch_weighted_median": wquantile(x, d["w_catch"], 0.5),
                      "unweighted_pct_below_L50": 100 * (x < L50).mean(),
                      "catch_weighted_pct_below_L50": wshare(x < L50, d["w_catch"]),
                      "capped_weights_pct_below_L50": wshare(x < L50, d["w_catch_capped"]),
                      f"raised_to_{ALT_UNIT}_pct_below_L50": wshare(x < L50, d["w_catch_alt"])})
cmp_ = lng.groupby("fishing_season").apply(cmp_row, include_groups=False).astype(float)
cmp_.loc["overall"] = cmp_row(lng)
save_table(cmp_.round(1), "T03_unweighted_vs_catch_weighted")
print(cmp_.round(1).to_string())

# T15: sampling intensity (fish measured per tonne of observed yellowfin catch)
rec["quarter"] = pd.to_datetime(rec["Fishing_Date"]).dt.quarter
lng["quarter"] = pd.to_datetime(lng["Fishing_Date"]).dt.quarter
t15 = pd.DataFrame({"catch_t": rec.groupby(["fishing_season", "quarter"])["TW_kg"].sum() / 1000,
                    "catch_fish": rec.groupby(["fishing_season", "quarter"])["TN_Count"].sum(),
                    "vessel_days": rec.groupby(["fishing_season", "quarter"])["fishing_day_id"].nunique(),
                    "fish_measured": lng.groupby(["fishing_season", "quarter"]).size()}).fillna(0)
t15["fish_per_tonne"] = t15["fish_measured"] / t15["catch_t"]
t15["pct_of_fish_measured"] = 100 * t15["fish_measured"] / t15["catch_fish"]
t15["meets_IOTC_1_fish_per_t"] = t15["fish_per_tonne"] >= 1
tot15 = pd.DataFrame({"catch_t": [rec["TW_kg"].sum() / 1000], "catch_fish": [rec["TN_Count"].sum()],
                      "vessel_days": [rec["fishing_day_id"].nunique()], "fish_measured": [len(lng)]},
                     index=pd.MultiIndex.from_tuples([("all", "all")]))
tot15["fish_per_tonne"] = tot15["fish_measured"] / tot15["catch_t"]
tot15["pct_of_fish_measured"] = 100 * tot15["fish_measured"] / tot15["catch_fish"]
tot15["meets_IOTC_1_fish_per_t"] = tot15["fish_per_tonne"] >= 1
save_table(pd.concat([t15, tot15]).round(2), "T15_sampling_intensity_fish_per_tonne")

# T16: IOTC-format size frequency (straight FL, 2-cm classes; year, quarter, 5° cell)
lng["SFL_cm"] = lng["FL_cm"]
lng["SFL_class_2cm"] = (np.floor(lng["SFL_cm"] / 2) * 2).astype(int)
cellq = lng["stratum"].str.split(" | ", regex=False).str[-1]
t16 = (lng.assign(cell_5deg=cellq).groupby(["year", "quarter", "cell_5deg", "SFL_class_2cm"])
       .agg(fish_measured=("FL_cm", "size"), raised_fish=("w_catch", "sum")).reset_index())
t16.insert(3, "gear", "gillnet")
save_table(t16.round(1), "T16_size_frequency_IOTC_format_SFL", index=False)

# T17: catch-at-length converted to weight (checks the raising against recorded catch weight)
wpred = np.where(lng["FL_cm"] <= LWR_MAIN["range_cm"][1], LWR_MAIN["a_kg"] * lng["FL_cm"] ** LWR_MAIN["b"],
                 KAYMARAM_LWR_SFL["a_kg"] * lng["FL_cm"] ** KAYMARAM_LWR_SFL["b"])
lng["pred_w_kg"] = wpred
t17s = []
for wlab_, wc_ in [(WEIGHT_LABEL + " - MAIN", "w_catch"), (ALT_LABEL, "w_catch_alt"), ("capped raising factors", "w_catch_capped")]:
    t_ = pd.DataFrame({"raised_fish": lng.groupby("fishing_season")[wc_].sum(),
                       "predicted_catch_t": (lng["pred_w_kg"] * lng[wc_]).groupby(lng["fishing_season"]).sum() / 1000,
                       "recorded_catch_t": rec.groupby("fishing_season")["TW_kg"].sum() / 1000})
    t_.loc["all"] = t_.sum()
    t_["predicted_mean_weight_kg"] = 1000 * t_["predicted_catch_t"] / t_["raised_fish"]
    t_["recorded_mean_weight_kg"] = 1000 * t_["recorded_catch_t"] / rec.groupby("fishing_season")["TN_Count"].sum().reindex(t_.index).fillna(rec["TN_Count"].sum())
    t_["recorded_over_predicted"] = t_["recorded_catch_t"] / t_["predicted_catch_t"]
    t_.insert(0, "weighting", wlab_)
    t17s.append(t_)
t17 = pd.concat(t17s)
save_table(t17.round(2), "T17_catch_at_length_to_weight")

# F18: sampling intensity vs IOTC minimum;  F19: weighting comparison
fig, ax = plt.subplots(figsize=(9, 4))
# 5 Dec 2026 review: quarters in fishing-season order (the season runs Aug-May: Q3, Q4, Q1, Q2), not Q1-Q4
_qo = {3: 0, 4: 1, 1: 2, 2: 3}
t15 = t15.loc[sorted(t15.index, key=lambda ab: (str(ab[0]), _qo.get(int(ab[1]), 9)))]
seas18 = [a_ for a_, b_ in t15.index]
xs18 = np.arange(len(t15)) + np.array([sorted(set(seas18)).index(a_) for a_ in seas18]) * 0.6   # gap between seasons
ax.bar(xs18, t15["fish_per_tonne"], color=C_BAR, width=0.8)
ax.axhline(1, color=C_NOTMET, ls="--", lw=1.2, label="IOTC minimum: 1 fish measured per 1,000 kg")
ax.set_xticks(xs18, [f"Q{b_}" for a_, b_ in t15.index], fontsize=7.5)
for s_ in sorted(set(seas18)):                        # season name centred under its four quarters
    m_ = np.array([a_ == s_ for a_ in seas18])
    ax.text(xs18[m_].mean(), -0.12, s_, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=8.5)
ax.set_ylabel("Fish measured per 1,000 kg of catch"); ax.grid(axis="x", visible=False)
ax.set_ylim(0, 1.15 * t15["fish_per_tonne"].max())
ax.legend(loc="upper right", fontsize=8.5)
ax.set_title(f"Size-sampling intensity by fishing season and quarter (overall {tot15['fish_per_tonne'].iloc[0]:.1f} fish per 1,000 kg)")
savefig(fig, "F18_sampling_intensity_fish_per_1000kg")
_old18 = FIG_DIR / "F18_sampling_intensity_fish_per_tonne.png"   # renamed 7 Dec 2026 (kg, not tonnes)
if _old18.exists():
    _old18.unlink()

c19 = cmp_.drop(index="overall", errors="ignore")
# F19: one panel; the conversion of catch-at-length to weight (recorded / predicted) is in table T17
fig, ax = plt.subplots(figsize=(7, 4))
xs = np.arange(len(c19))
for k_, (col_, lab_, mk_, wc_) in enumerate([
        ("catch_weighted_pct_below_L50", "catch-weighted (main)", "s", "catch"),
        ("unweighted_pct_below_L50", "unweighted", "o", "unweighted"),
        (f"raised_to_{ALT_UNIT}_pct_below_L50", f"raised to {ALT_UNIT.replace('_', '-')}", "^", "vessel_day")]):
    ax.plot(xs, c19[col_], marker=mk_, ms=6, lw=2.0 if wc_ == "catch" else 1.2, color=WEIGHT_COL[wc_], label=lab_,
            ls="-" if wc_ == "catch" else ":")
ax.set_xticks(xs, c19.index)
ax.set_ylim(0, 100); ax.set_xlabel("Fishing season (Aug-May)")
ax.set_ylabel(f"Juveniles (% of fish < L50, {L50:.1f} cm FL)")
ax.legend(loc="lower right", fontsize=8.5)
ax.set_title("Juvenile share of the catch under three weightings")
savefig(fig, "F19_weighting_comparison")
print(t17.round(2).to_string())

# Mean FL by length slot (1/2/3): shows whether slots are largest/middle/smallest fish
save_table(lng.groupby("length_slot")["FL_cm"].describe().round(1), "T04_FL_by_length_slot")

# ---------------------------------------------------------------- length-frequency histograms
edges = class_edges(lng["FL_cm"].min(), lng["FL_cm"].max())

def lf_table(d, by):
    cls = pd.cut(d["FL_cm"], edges, right=False)
    t = pd.crosstab(cls, d[by]) if by else cls.value_counts().sort_index().to_frame("n")
    t.index = [f"{int(i.left)}-{int(i.right)}" for i in t.index]
    return t
def lf_table_w(d, by, wcol="w_catch"):
    cls = pd.cut(d["FL_cm"], edges, right=False)
    t = (d.assign(_c=cls).pivot_table(index="_c", columns=by, values=wcol, aggfunc="sum", observed=False)
         if by else d.assign(_c=cls).groupby("_c", observed=False)[wcol].sum().to_frame("raised_fish"))
    t = 100 * t / t.sum()
    t.index = [f"{int(i.left)}-{int(i.right)}" for i in t.index]
    return t.fillna(0)
save_table(lf_table_w(lng, None).round(2), f"T05w_LF_overall_{BIN_LABEL}_catch_weighted_pct")
save_table(lf_table_w(lng, "fishing_season").round(2), f"T05w_LF_by_fishing_season_{BIN_LABEL}_catch_weighted_pct")
save_table(lf_table_w(lng, "monsoon_season").round(2), f"T05w_LF_by_monsoon_season_{BIN_LABEL}_catch_weighted_pct")
save_table(lf_table(lng, None), f"T05_LF_overall_{BIN_LABEL}")
save_table(lf_table(lng, "fishing_season"), f"T05_LF_by_fishing_season_{BIN_LABEL}")
save_table(lf_table(lng, "monsoon_season"), f"T05_LF_by_monsoon_season_{BIN_LABEL}")
save_table(lf_table(lng, "province"), f"T05_LF_by_province_{BIN_LABEL}")

# Length frequency in the IOTC standard classes for yellowfin (straight FL, first class 10 cm, 2 cm interval; each
# fish's FL; lengths below 10 cm go to the first class). Number measured and
# catch-weighted %, overall and by fishing season / calendar year - the form in which size data are reported to IOTC.
if LENGTH_FILTER == "IOTC":
    ic_ = lng.assign(iotc_class_SFL=iotc_class_sfl(lng["FL_cm"]))
    cls_ = np.arange(IOTC_YFT_SFL_MIN, IOTC_YFT_SFL_MAX, IOTC_YFT_CLASS)
    def iotc_lf(by):
        n_ = (ic_.groupby([by, "iotc_class_SFL"]).size().unstack(0) if by else
              ic_.groupby("iotc_class_SFL").size().to_frame("all"))
        w_ = (ic_.groupby([by, "iotc_class_SFL"])["w_catch"].sum().unstack(0) if by else
              ic_.groupby("iotc_class_SFL")["w_catch"].sum().to_frame("all"))
        n_ = n_.reindex(cls_).fillna(0).astype(int); w_ = (100 * w_ / w_.sum()).reindex(cls_).fillna(0).round(3)
        out_ = pd.concat({"fish_measured": n_, "catch_weighted_%": w_}, axis=1)
        out_.index = [f"{c_}-{c_ + IOTC_YFT_CLASS}" for c_ in cls_]
        out_.index.name = "IOTC class (cm straight FL)"
        lo_, hi_ = np.nonzero(n_.sum(axis=1).to_numpy())[0][[0, -1]] if n_.to_numpy().sum() else (0, 0)
        return out_.iloc[max(lo_ - 2, 0):hi_ + 3]                   # empty classes outside the data dropped
    save_table(iotc_lf(None), "T05i_LF_IOTC_classes_overall")
    save_table(iotc_lf("fishing_season"), "T05i_LF_IOTC_classes_by_fishing_season")
    save_table(iotc_lf("year"), "T05i_LF_IOTC_classes_by_calendar_year")

Y_LF = "Catch (%)" if WEIGHTING_MAIN == "catch" else "Fish (%)"   # bars = catch-weighted share of the catch

def hist(ax, x, title=None, pct=True, w=None, other=None):
    """Bars = main weighting (percent of fish); outline = the other weighting, for comparison."""
    x = np.asarray(x, float)
    w = np.ones(len(x)) if w is None else np.asarray(w, float)
    h_, _ = np.histogram(x, bins=edges, weights=100 * w / w.sum() if pct else w)
    m_ = edges[:-1] + BIN_WIDTH / 2
    ax.bar(m_, h_, width=0.92 * BIN_WIDTH, color=np.where(m_ < L50, C_JUV, C_MAT))   # juvenile orange, mature blue
    if other is not None and pct:
        o = np.asarray(other, float)
        ax.hist(x, bins=edges, weights=100 * o / o.sum(), histtype="step", color="#333333", lw=0.9)
    ax.axvline(L50, color="black", lw=1)
    if title:
        pj_ = 100 * w[x < L50].sum() / w.sum()
        ax.set_title(f"{title} (n = {len(x):,}; {pj_:.0f}% juveniles)", fontsize=9)

def _w_other(d):
    return (d["w_main"].to_numpy(float),
            np.ones(len(d)) if WEIGHTING_MAIN == "catch" else d["w_catch"].to_numpy(float))

fig, ax = plt.subplots(figsize=(7.5, 4.2))
wm_, wo_ = _w_other(lng)
h_, e_ = np.histogram(lng["FL_cm"], bins=edges, weights=100 * wm_ / wm_.sum()); m_ = e_[:-1] + BIN_WIDTH / 2
ax.bar(m_, h_, width=0.92 * BIN_WIDTH, color=np.where(m_ < L50, C_JUV, C_MAT))      # juvenile orange, mature blue
ax.hist(lng["FL_cm"], bins=edges, weights=100 * wo_ / wo_.sum(), histtype="step", color="#333333", lw=1.0)
ax.axvline(L50, color="black", lw=1.1)
ax.axvline(L50_SENS, color="black", ls=":", lw=1.1)
ax.set_xlabel("Fork length (cm)")
ax.set_xlim(edges[0], LF_PLOT_XMAX)
_n_big = int((lng["FL_cm"] > LF_PLOT_XMAX).sum())
if _n_big:
    ax.text(0.99, 0.30, f"{_n_big} fish > {LF_PLOT_XMAX} cm FL not shown", transform=ax.transAxes, ha="right",
            va="top", fontsize=6.5, color=C_TEXT2)

pj_ = 100 * wm_[lng["FL_cm"].to_numpy() < L50].sum() / wm_.sum()
ax.set_title(f"Length frequency of the yellowfin catch, {sorted(lng['fishing_season'].unique())[0]} to "
             f"{sorted(lng['fishing_season'].unique())[-1]}")
from matplotlib.patches import Patch
ax.set_ylabel(Y_LF)
ax.legend(handles=[Patch(color=C_JUV, label=f"juvenile (< L50): {pj_:.0f}% of catch"),
                   Patch(color=C_MAT, label=f"mature (≥ L50): {100 - pj_:.0f}%"),
                   Patch(facecolor="none", edgecolor="#333333", label=OTHER_LABEL),
                   plt.Line2D([], [], color="black", lw=1.1, label=L50_LABEL),
                   plt.Line2D([], [], color="black", ls=":", lw=1.1, label=L50_SENS_LABEL)],
          loc="center right", fontsize=7.5, frameon=True, facecolor="white", edgecolor="#dddddd")   # inside the plot
savefig(fig, "F01_LF_overall")

def panels(by, order, fname, ncol=2):
    order = [o for o in order if o in set(lng[by])]
    nrow = int(np.ceil(len(order) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(7.5, 2.3 * nrow), sharex=True, sharey=True, squeeze=False)
    for a, key in zip(axes.flat, order):
        d_ = lng[lng[by] == key]
        wm_, wo_ = _w_other(d_)
        hist(a, d_["FL_cm"], str(key), w=wm_, other=wo_)
    for a in axes.flat[len(order):]:
        a.set_visible(False)
    for a in axes[-1]:
        a.set_xlabel("Fork length (cm)")
    axes.flat[0].set_xlim(edges[0], LF_PLOT_XMAX)        # shared x: all panels
    for a in axes[:, 0]:
        a.set_ylabel(Y_LF)
    fig.tight_layout(rect=(0, min(0.25, 0.55 / fig.get_figheight()), 1, 1))   # room for the 2-row key, also 1-row figures
    from matplotlib.patches import Patch
    lg_ = fig.legend(handles=[Patch(color=C_JUV, label="juvenile (< L50)"), Patch(color=C_MAT, label="mature (≥ L50)"),
                              Patch(facecolor="none", edgecolor="#333333", label=OTHER_LABEL),
                              plt.Line2D([], [], color="black", label=L50_LABEL)],
                     loc="lower center", ncol=2, frameon=False, fontsize=8, bbox_to_anchor=(0.5, 0.0))
    lg_._keep_outside = True                          # under the panels: inside it covered the histogram of panel a
    savefig(fig, fname)

panels("fishing_season", sorted(lng["fishing_season"].unique()), "F02_LF_by_fishing_season")

# F02b catch-at-length by fishing season, stacked (ridge) plot split at L50: the standard way to show changes in the
# size of the catch over time in IOTC size-data reviews
seas_ = sorted(lng["fishing_season"].unique())
fig, ax = plt.subplots(figsize=(7, 0.75 * len(seas_) + 1.4))
mid_ = edges[:-1] + BIN_WIDTH / 2
for k_, s_ in enumerate(seas_):
    d_ = lng[lng["fishing_season"] == s_]
    hh_, _ = np.histogram(d_["FL_cm"], bins=edges, weights=d_["w_main"]); hh_ = 0.9 * hh_ / hh_.max()
    b_ = len(seas_) - 1 - k_
    ax.fill_between(mid_, b_, b_ + hh_, step="mid", color=C_JUV, alpha=0.9, lw=0, where=mid_ <= L50 + BIN_WIDTH / 2)
    ax.fill_between(mid_, b_, b_ + hh_, step="mid", color=C_MAT, alpha=0.9, lw=0, where=mid_ >= L50 - BIN_WIDTH / 2)
    ax.plot(mid_, b_ + hh_, drawstyle="steps-mid", color="#333333", lw=0.5)
    pj_s = 100 * d_.loc[d_["FL_cm"] < L50, "w_main"].sum() / d_["w_main"].sum()
    ax.text(LF_PLOT_XMAX, b_ + 0.3, f"{pj_s:.0f}% juv.  n = {len(d_):,}", ha="right", fontsize=7.5, color=C_TEXT2)
ax.axvline(L50, color="black", lw=1.1)
ax.set_yticks(np.arange(len(seas_))[::-1], seas_); ax.grid(axis="y", visible=False); ax.set_xlim(edges[0], LF_PLOT_XMAX)
ax.text(L50 + 1, len(seas_) - 0.05, f"L50 = {L50:g} cm", fontsize=7, color=C_TEXT2, va="top")
ax.set_xlabel("Fork length (cm)")
ax.set_title("Catch-at-length by fishing season (catch-weighted; orange = juvenile, blue = mature)")
savefig(fig, "F02b_catch_at_length_by_fishing_season")
panels("monsoon_season", SEASON_ORDER, "F03_LF_by_monsoon_season")
panels("province", ["Sindh", "Balochistan"], "F04_LF_by_province", ncol=2)
print(f"   F04: {int((lng['province'] == 'Unknown').sum())} fish without a usable position (province unknown) not drawn")
# Month (all years pooled, in fishing-season order Aug -> May): shows modal progression used by ELEFAN
MONTH_NAME = {8: "Aug", 9: "Sep", 10: "Oct", 11: "Nov", 12: "Dec", 1: "Jan", 2: "Feb", 3: "Mar", 4: "Apr", 5: "May"}
lng["month_name"] = lng["month"].map(MONTH_NAME)
panels("month_name", list(MONTH_NAME.values()), "F14_LF_by_month_all_years", ncol=2)
save_table(lf_table(lng, "month_name")[[m for m in MONTH_NAME.values() if m in set(lng["month_name"])]],
           f"T05_LF_by_month_{BIN_LABEL}")
t = lng.groupby("month")["FL_cm"].apply(describe_fl).unstack()
save_table(t.reindex([m for m in MONTH_NAME if m in t.index]).rename(index=MONTH_NAME).round(1), "T02_descriptives_month_named")

# Gear method and fate: do they catch / keep different sizes?
for col_ in ["Fishing_Method", "Status"]:
    if col_ in lng and lng[col_].notna().any():
        t = lng.groupby(lng[col_].fillna("(blank)"))["FL_cm"].apply(describe_fl).unstack()
        save_table(t.round(1), f"T02_descriptives_{col_}")

# Vessel: sample sizes and length range per vessel (shows which vessels supply the length data)
tv = lng.groupby("Reg_no")["FL_cm"].apply(describe_fl).unstack()
tv["months_sampled"] = lng.groupby("Reg_no")["Fishing_Date"].apply(lambda d: d.dt.to_period("M").nunique())
tv["seasons_sampled"] = lng.groupby("Reg_no")["fishing_season"].nunique()
save_table(tv.sort_values("n", ascending=False).round(1), "T13_descriptives_by_vessel")

# ---------------------------------------------------------------- Bhattacharya modal decomposition
def bhattacharya(x, bw=BIN_WIDTH, min_pts=3, r2_min=0.80, w=None):   # recorded 5 cm classes in FL: 2 cm is too noisy
    """
    Bhattacharya (1967): fit straight lines to descending runs of Δln(N) vs class midpoint.
    For each run with slope b<0: mean = -a/b, SD = sqrt(-bw/b - bw^2/12), plus share of fish.
    Automatic run detection; check against the plot and adjust if needed.
    """
    cnt, e = np.histogram(x, bins=class_edges(x.min(), x.max(), bw), weights=w)
    if w is not None:                              # weighted: rescale to the number of fish measured
        cnt = cnt * len(x) / cnt.sum()
    mid = e[:-1] + bw / 2
    ok = (cnt[:-1] > 0) & (cnt[1:] > 0)
    dln = np.full(len(cnt) - 1, np.nan)
    dln[ok] = np.log(cnt[1:][ok]) - np.log(cnt[:-1][ok])
    xm = e[1:-1]                                   # plotted at upper boundary of first class
    # Descending runs are detected twice: on the raw differences and on a 3-point running mean of them (a single
    # noisy class, e.g. from digit heaping at 0/5 cm, can break a run on the raw series and hide the main mode).
    # Lines are always fitted to the raw differences; modes found twice (means within one class) are kept once.
    sm = pd.Series(dln).rolling(3, center=True, min_periods=2).mean().to_numpy().copy()
    sm[~np.isfinite(dln)] = np.nan
    comps = []
    for ser in (dln, sm):
        i = 0
        while i < len(ser):
            j = i
            while j + 1 < len(ser) and np.isfinite(ser[j]) and np.isfinite(ser[j + 1]) and ser[j + 1] < ser[j]:
                j += 1
            if j - i + 1 >= min_pts:
                sl = slice(i, j + 1)
                b, a = np.polyfit(xm[sl], dln[sl], 1)
                r2 = np.corrcoef(xm[sl], dln[sl])[0, 1] ** 2
                if b < 0 and r2 >= r2_min:
                    mu = -a / b
                    sd2 = -bw / b - bw ** 2 / 12
                    comps.append({"from_cm": xm[i], "to_cm": xm[j], "points": j - i + 1, "slope": b, "r2": r2,
                                  "mean_cm": mu, "SD_cm": np.sqrt(sd2) if sd2 > 0 else np.nan})
            i = j + 1
    if comps:                                      # drop duplicates (same mode found on both series) and absurd means
        cdf = pd.DataFrame(comps)
        cdf = cdf[cdf["mean_cm"].between(xm.min() - bw, xm.max() + bw) & cdf["SD_cm"].notna()]
        cdf = cdf.sort_values("r2", ascending=False)
        keep = []
        for _, r_ in cdf.iterrows():
            if all(abs(r_["mean_cm"] - k_["mean_cm"]) >= bw for k_ in keep):
                keep.append(r_)
        comps = [k_.to_dict() for k_ in keep]
    out_ = pd.DataFrame(comps)
    if len(out_):                                  # separation index with the previous mode (Sparre & Venema 1998): SI < 2 = poorly separated
        out_ = out_.sort_values("mean_cm").reset_index(drop=True)
        d_ = out_["mean_cm"].diff(); sdm_ = (out_["SD_cm"] + out_["SD_cm"].shift()) / 2
        out_["separation_index"] = d_ / sdm_
        out_["reliable"] = np.where(out_.index == 0, "yes", np.where(out_["separation_index"] >= 2, "yes", "no (SI < 2)"))
    return out_, xm, dln

bh, xm, dln = bhattacharya(lng["FL_cm"].values, w=lng["w_main"].to_numpy(float) if WEIGHTING_MAIN == "catch" else None)
bh.insert(0, "weighting", WEIGHT_LABEL)
bh_o, _, _ = bhattacharya(lng["FL_cm"].values, w=None if WEIGHTING_MAIN == "catch" else lng["w_catch"].to_numpy(float))
bh_o.insert(0, "weighting", OTHER_LABEL)
save_table(pd.concat([bh, bh_o], ignore_index=True).round(2), "T06_bhattacharya_overall", index=False)
print("\nBhattacharya components:\n", bh.round(1))
fig, ax = plt.subplots(figsize=(7, 3.4))
ax.plot(xm, dln, "o-", color=C_BAR, lw=1.5, ms=4)
ax.axhline(0, color=C_TEXT2, lw=0.8)
# 5 Dec 2026 review: the label pointed at the start of the fitted segment, not at the mode. The fitted line
# (dln = a + b x, a = -b x mean) crosses zero at the mode: it is extended there (dashed) and the mode is marked on
# the zero line at its own x position, with the label directly above it.
for k, r in bh.iterrows():
    sel = (xm >= r.from_cm) & (xm <= r.to_cm)
    ax.plot(xm[sel], dln[sel], color="#f28e5b", lw=2.5)
    a_ = -r.slope * r.mean_cm
    x_ln = np.array([r.from_cm, max(r.to_cm, r.mean_cm)])
    ax.plot(x_ln, a_ + r.slope * x_ln, color="#f28e5b", lw=0.9, ls="--")
    ax.plot([r.mean_cm], [0], marker="v", color="#c0504d", ms=7, zorder=5)
    ax.annotate(f"mode {r.mean_cm:.0f} cm" + ("" if str(r.get("reliable", "yes")) == "yes" else "\n(SI < 2)"),
                (r.mean_cm, 0), textcoords=ax.get_xaxis_transform(), xytext=(r.mean_cm, 0.93 - 0.16 * (k % 3)),
                ha="center", fontsize=8, color=C_TEXT2, bbox=TXT_BOX,
                arrowprops=dict(arrowstyle="-", color=C_TEXT2, lw=0.5))
ax.set_xlabel("Fork length (cm)"); ax.set_ylabel("Δ ln N")
ax.set_xlim(right=160)            # beyond ~150 cm the classes hold a few fish each: Δ ln N is noise there
ax.set_title(f"Bhattacharya plot, all years, {WEIGHT_LABEL} (fitted segments highlighted)", fontsize=9)
savefig(fig, "F05_bhattacharya_overall")

# ---------------------------------------------------------------- optional export (TropFishR format); not used by scripts 07-13
# One row per measured fish: date + length (+ raising weight). Read in R with lfqCreate().
tfr = lng[["Fishing_Date", "FL_cm", "raise_w", "Reg_no", "trip_id", "year", "month", "fishing_season",
           "monsoon_season", "province"]].copy()
tfr["Fishing_Date"] = tfr["Fishing_Date"].dt.strftime("%Y-%m-%d")
tfr.to_csv(DAT_DIR / "tropfishr_lfq_input.csv", index=False)
print("  saved", DAT_DIR / "tropfishr_lfq_input.csv")
