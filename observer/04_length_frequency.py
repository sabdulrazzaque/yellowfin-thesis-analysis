"""
04_length_frequency.py  -  Section 3.6.1 descriptive statistics, length-frequency histograms,
                          Bhattacharya modal decomposition, export of the monthly length-frequency table (optional, for checks in TropFishR or other software; the thesis uses script 07)
"""
import numpy as np
import pandas as pd
import importlib, cbop_config
importlib.reload(cbop_config)          # always use the latest cbop_config.py (Jupyter caches modules)
from cbop_config import *

rec, lng = load_clean()
print(f"measured fish: {len(lng)}")

# ---------------------------------------------------------------- resolution check (justifies class width)
res = pd.Series({
    "share_integer_cm_%": 100 * (lng["FL_cm"] % 1 == 0).mean(),
    "share_even_cm_%": 100 * (lng["FL_cm"] % 2 == 0).mean(),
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

# Raised (TN_Count-weighted) mean - sensitivity, because only <=3 fish are measured per record
def wmean(d):
    return np.average(d["FL_cm"], weights=d["raise_w"])
_w = lng.assign(_fw=lng["FL_cm"] * lng["raise_w"])                     # works on every pandas version
raised = (_w.groupby("fishing_season")["_fw"].sum() / _w.groupby("fishing_season")["raise_w"].sum()).rename("raised_mean_FL")
cmp_ = pd.concat([lng.groupby("fishing_season")["FL_cm"].mean().rename("unweighted_mean_FL"), raised], axis=1)
cmp_.loc["overall"] = [lng["FL_cm"].mean(), wmean(lng)]
save_table(cmp_.round(1), "T03_unweighted_vs_raised_mean")

# Mean FL by length slot (1/2/3): shows whether slots are largest/middle/smallest fish
save_table(lng.groupby("length_slot")["FL_cm"].describe().round(1), "T04_FL_by_length_slot")

# ---------------------------------------------------------------- length-frequency histograms
edges = np.arange(np.floor(lng["FL_cm"].min() / BIN_WIDTH) * BIN_WIDTH,
                  lng["FL_cm"].max() + BIN_WIDTH, BIN_WIDTH)

def lf_table(d, by):
    cls = pd.cut(d["FL_cm"], edges, right=False)
    t = pd.crosstab(cls, d[by]) if by else cls.value_counts().sort_index().to_frame("n")
    t.index = [f"{int(i.left)}-{int(i.right)}" for i in t.index]
    return t
save_table(lf_table(lng, None), f"T05_LF_overall_{BIN_WIDTH}cm")
save_table(lf_table(lng, "fishing_season"), f"T05_LF_by_fishing_season_{BIN_WIDTH}cm")
save_table(lf_table(lng, "monsoon_season"), f"T05_LF_by_monsoon_season_{BIN_WIDTH}cm")
save_table(lf_table(lng, "province"), f"T05_LF_by_province_{BIN_WIDTH}cm")

def hist(ax, x, title=None, pct=True):
    w = np.ones(len(x)) * 100 / len(x) if pct else None
    ax.hist(x, bins=edges, weights=w, color=C_BAR, edgecolor="white", linewidth=0.8)
    ax.axvline(L50, color=C_TEXT2, ls="--", lw=1)
    if title:
        ax.set_title(f"{title} (n = {len(x)})", fontsize=9)

fig, ax = plt.subplots(figsize=(7, 3.8))
hist(ax, lng["FL_cm"], "All years", pct=False)
ax.set_xlabel("Curved fork length (cm)"); ax.set_ylabel("Number of fish")
ax.text(L50 + 1, ax.get_ylim()[1] * 0.92, f"L50 = {L50:.0f} cm CFL ({L50_SFL:.0f} SFL)", color=C_TEXT2, fontsize=8)
savefig(fig, "F01_LF_overall")

def panels(by, order, fname, ncol=2):
    order = [o for o in order if o in set(lng[by])]
    nrow = int(np.ceil(len(order) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(7.5, 2.3 * nrow), sharex=True, sharey=True, squeeze=False)
    for a, key in zip(axes.flat, order):
        hist(a, lng.loc[lng[by] == key, "FL_cm"], str(key))
    for a in axes.flat[len(order):]:
        a.set_visible(False)
    for a in axes[-1]:
        a.set_xlabel("Curved fork length (cm)")
    for a in axes[:, 0]:
        a.set_ylabel("Fish (%)")
    fig.tight_layout()
    savefig(fig, fname)

panels("fishing_season", sorted(lng["fishing_season"].unique()), "F02_LF_by_fishing_season")
panels("monsoon_season", SEASON_ORDER, "F03_LF_by_monsoon_season")
panels("province", ["Sindh", "Balochistan", "Unknown"], "F04_LF_by_province", ncol=3)
# Month (all years pooled, in fishing-season order Aug -> May): shows modal progression used by ELEFAN
MONTH_NAME = {8: "Aug", 9: "Sep", 10: "Oct", 11: "Nov", 12: "Dec", 1: "Jan", 2: "Feb", 3: "Mar", 4: "Apr", 5: "May"}
lng["month_name"] = lng["month"].map(MONTH_NAME)
panels("month_name", list(MONTH_NAME.values()), "F14_LF_by_month_all_years", ncol=2)
save_table(lf_table(lng, "month_name")[[m for m in MONTH_NAME.values() if m in set(lng["month_name"])]],
           f"T05_LF_by_month_{BIN_WIDTH}cm")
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
def bhattacharya(x, bw=BIN_WIDTH, min_pts=3, r2_min=0.85):
    """
    Bhattacharya (1967): fit straight lines to descending runs of Δln(N) vs class midpoint.
    For each run with slope b<0: mean = -a/b, SD = sqrt(-bw/b - bw^2/12), plus share of fish.
    Automatic run detection; check against the plot and adjust if needed.
    """
    cnt, e = np.histogram(x, bins=np.arange(np.floor(x.min() / bw) * bw, x.max() + bw, bw))
    mid = e[:-1] + bw / 2
    ok = (cnt[:-1] > 0) & (cnt[1:] > 0)
    dln = np.full(len(cnt) - 1, np.nan)
    dln[ok] = np.log(cnt[1:][ok]) - np.log(cnt[:-1][ok])
    xm = e[1:-1]                                   # plotted at upper boundary of first class
    comps, i = [], 0
    while i < len(dln):
        j = i
        while j + 1 < len(dln) and np.isfinite(dln[j]) and np.isfinite(dln[j + 1]) and dln[j + 1] < dln[j]:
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
    return pd.DataFrame(comps), xm, dln

bh, xm, dln = bhattacharya(lng["FL_cm"].values)
save_table(bh.round(2), "T06_bhattacharya_overall", index=False)
print("\nBhattacharya components:\n", bh.round(1))
fig, ax = plt.subplots(figsize=(7, 3.4))
ax.plot(xm, dln, "o-", color=C_BAR, lw=1.5, ms=4)
ax.axhline(0, color=C_TEXT2, lw=0.8)
for k, r in bh.iterrows():
    sel = (xm >= r.from_cm) & (xm <= r.to_cm)
    ax.plot(xm[sel], dln[sel], color="#eb6834", lw=2.5)
    ax.annotate(f"{r.mean_cm:.0f} cm", (r.to_cm, dln[sel][-1]), textcoords="offset points",
                xytext=(4, -10), fontsize=8, color=C_TEXT2)
ax.set_xlabel("Curved fork length (cm)"); ax.set_ylabel("Δ ln N")
ax.set_title("Bhattacharya plot, all years (fitted descending segments highlighted)")
savefig(fig, "F05_bhattacharya_overall")

# ---------------------------------------------------------------- optional export (TropFishR format); not used by scripts 07-12
# One row per measured fish: date + length (+ raising weight). Read in R with lfqCreate().
tfr = lng[["Fishing_Date", "FL_cm", "raise_w", "Reg_no", "trip_id", "year", "month", "fishing_season",
           "monsoon_season", "province"]].copy()
tfr["Fishing_Date"] = tfr["Fishing_Date"].dt.strftime("%Y-%m-%d")
tfr.to_csv(DAT_DIR / "tropfishr_lfq_input.csv", index=False)
print("  saved", DAT_DIR / "tropfishr_lfq_input.csv")
