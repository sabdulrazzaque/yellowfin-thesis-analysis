"""
05_temporal_spatial_tests.py  -  Section 3.6.2 statistical comparisons of fork length
Shapiro-Wilk; Kruskal-Wallis + Dunn (Bonferroni) for fishing seasons and monsoon seasons;
Mann-Whitney U and two-sample KS for Sindh vs Balochistan.
Robustness: the same tests on SET means (fish from one net set are not independent).
GPS sensitivity: spatial tests repeated without uncertain positions (T07b).
"""
import itertools
import numpy as np
import pandas as pd
from scipy import stats
import importlib, cbop_config
importlib.reload(cbop_config)          # always use the latest cbop_config.py (Jupyter caches modules)
from cbop_config import *

rec, lng = load_clean()

def dunn_bonferroni(d, val, grp):
    """Dunn (1964) post-hoc test with tie correction, Bonferroni-adjusted p."""
    d = d[[val, grp]].dropna()
    d["rank"] = d[val].rank()
    N = len(d)
    ties = d[val].value_counts()
    tie_corr = (ties ** 3 - ties).sum() / (12 * (N - 1))
    g = d.groupby(grp)["rank"].agg(["mean", "size"])
    pairs = list(itertools.combinations(g.index, 2))
    rows = []
    if not pairs:
        return pd.DataFrame(columns=["group_1", "group_2", "z", "p_raw", "p_bonferroni", "significant"])
    for a, b in pairs:
        se = np.sqrt((N * (N + 1) / 12 - tie_corr) * (1 / g.loc[a, "size"] + 1 / g.loc[b, "size"]))
        z = (g.loc[a, "mean"] - g.loc[b, "mean"]) / se
        p = 2 * stats.norm.sf(abs(z))
        rows.append({"group_1": a, "group_2": b, "z": z, "p_raw": p, "p_bonferroni": min(1, p * len(pairs))})
    out = pd.DataFrame(rows)
    out["significant"] = out["p_bonferroni"] < ALPHA
    return out

def kw(d, val, grp, label):
    d = d[[val, grp]].dropna()
    samples = [s[val].values for _, s in d.groupby(grp) if len(s) >= 3]
    if len(samples) < 2:
        print(f"  skipped '{label}': fewer than 2 groups with >= 3 values")
        return {"comparison": label, "test": "Kruskal-Wallis (skipped: < 2 groups)"}
    H, p = stats.kruskal(*samples)
    k, n = len(samples), sum(len(s) for s in samples)
    eps2 = (H - k + 1) / (n - k)                           # epsilon-squared effect size
    return {"comparison": label, "test": "Kruskal-Wallis", "groups": k, "n": n, "statistic": H,
            "df": k - 1, "p": p, "effect_size": eps2, "effect_type": "epsilon^2"}

results = []

# ---------------------------------------------------------------- normality
x = lng["FL_cm"].values
rng = np.random.default_rng(1)
xs = rng.choice(x, 5000, replace=False) if len(x) > 5000 else x     # Shapiro is unreliable for n > 5000
W, p = stats.shapiro(xs)
results.append({"comparison": "All fish", "test": "Shapiro-Wilk" + (" (random 5000)" if len(x) > 5000 else ""),
                "n": len(xs), "statistic": W, "p": p})
for g, s in lng.groupby("fishing_season"):
    if len(s) >= 3:
        v = s["FL_cm"].values
        v = rng.choice(v, 5000, replace=False) if len(v) > 5000 else v
        W, p = stats.shapiro(v)
        results.append({"comparison": f"Season {g}", "test": "Shapiro-Wilk", "n": len(v), "statistic": W, "p": p})

# ---------------------------------------------------------------- fish-level tests
results.append(kw(lng, "FL_cm", "fishing_season", "FL among fishing seasons (fish)"))
results.append(kw(lng, "FL_cm", "monsoon_season", "FL among monsoon seasons (fish)"))
save_table(dunn_bonferroni(lng, "FL_cm", "fishing_season").round(4), "T08_dunn_fishing_seasons", index=False)
save_table(dunn_bonferroni(lng, "FL_cm", "monsoon_season").round(4), "T08_dunn_monsoon_seasons", index=False)
results.append(kw(lng, "FL_cm", "month", "FL among months (fish)"))
save_table(dunn_bonferroni(lng, "FL_cm", "month").round(4), "T08_dunn_months", index=False)
results.append(kw(lng, "FL_cm", "year", "FL among calendar years (fish)"))
if lng["maritime_zone"].notna().any():
    zl = lng[lng["maritime_zone"].isin(ZONE_ORDER[:-1])]
    results.append(kw(zl, "FL_cm", "maritime_zone", "FL among maritime zones (fish)"))
    save_table(dunn_bonferroni(zl, "FL_cm", "maritime_zone").round(4), "T08_dunn_maritime_zones", index=False)

s_ = lng.loc[lng["province"] == "Sindh", "FL_cm"]
b_ = lng.loc[lng["province"] == "Balochistan", "FL_cm"]
if len(s_) >= 3 and len(b_) >= 3:
    U, p = stats.mannwhitneyu(s_, b_, alternative="two-sided")
    z = stats.norm.isf(p / 2)
    results.append({"comparison": "Sindh vs Balochistan (fish)", "test": "Mann-Whitney U", "n": len(s_) + len(b_),
                    "statistic": U, "p": p, "effect_size": z / np.sqrt(len(s_) + len(b_)), "effect_type": "r = Z/sqrt(N)",
                    "median_1": s_.median(), "median_2": b_.median()})
    D, p = stats.ks_2samp(s_, b_)
    results.append({"comparison": "Sindh vs Balochistan (fish)", "test": "Kolmogorov-Smirnov", "n": len(s_) + len(b_),
                    "statistic": D, "p": p})
else:
    print("Too few fish with a province for Sindh vs Balochistan tests.")

if "Fishing_Method" in lng and lng["Fishing_Method"].nunique() >= 2:
    lm = lng.assign(method=lng["Fishing_Method"].astype(str).str.strip())
    big = lm["method"].value_counts(); lm = lm[lm["method"].isin(big[big >= 30].index)]
    if lm["method"].nunique() >= 2:
        results.append(kw(lm, "FL_cm", "method", "FL among fishing methods (fish)"))
        save_table(dunn_bonferroni(lm, "FL_cm", "method").round(4), "T08_dunn_fishing_methods", index=False)

# Trend over fishing seasons (2012/13 -> 2017/18): is fish size getting smaller / juveniles more common?
seas_order = sorted(lng["fishing_season"].unique())
idx = lng["fishing_season"].map({s_: i for i, s_ in enumerate(seas_order)})
if len(seas_order) >= 3:
    rho, p = stats.spearmanr(idx, lng["FL_cm"])
    results.append({"comparison": "Trend in FL over fishing seasons (fish)", "test": "Spearman rank correlation",
                    "n": len(lng), "statistic": rho, "p": p, "effect_size": rho, "effect_type": "rho"})
    juv = (lng["FL_cm"] < L50).astype(int)
    rho, p = stats.spearmanr(idx, juv)
    results.append({"comparison": f"Trend in share of fish < L50 ({L50:.0f} cm) over fishing seasons",
                    "test": "Spearman (Cochran-Armitage type)", "n": len(lng), "statistic": rho, "p": p})
    sm = lng.groupby("set_id").agg(FL=("FL_cm", "mean"), s_=("fishing_season", "first"))
    rho, p = stats.spearmanr(sm["s_"].map({s_: i for i, s_ in enumerate(seas_order)}), sm["FL"])
    results.append({"comparison": "Trend in set-mean FL over fishing seasons (sets)", "test": "Spearman rank correlation",
                    "n": len(sm), "statistic": rho, "p": p})
    med = lng.groupby("fishing_season")["FL_cm"].median().reindex(seas_order)
    lr = stats.linregress(np.arange(len(med)), med.values)
    results.append({"comparison": "Linear trend of seasonal median FL (cm per season)", "test": "OLS on season medians",
                    "n": len(med), "statistic": lr.slope, "p": lr.pvalue, "effect_size": lr.rvalue ** 2, "effect_type": "r^2"})

# Pairwise KS between monsoon seasons (Bonferroni)
ks_rows = []
seas = [s for s in SEASON_ORDER if s in set(lng["monsoon_season"])]
pairs = list(itertools.combinations(seas, 2))
for a, b in pairs:
    D, p = stats.ks_2samp(lng.loc[lng.monsoon_season == a, "FL_cm"], lng.loc[lng.monsoon_season == b, "FL_cm"])
    ks_rows.append({"group_1": a, "group_2": b, "D": D, "p_raw": p, "p_bonferroni": min(1, p * len(pairs))})
save_table(pd.DataFrame(ks_rows).round(4), "T09_ks_monsoon_seasons_pairwise", index=False)

# ---------------------------------------------------------------- set-level robustness
sets = lng.groupby("set_id").agg(FL_cm=("FL_cm", "mean"), fishing_season=("fishing_season", "first"),
                                 monsoon_season=("monsoon_season", "first"), province=("province", "first"))
results.append(kw(sets, "FL_cm", "fishing_season", "Set-mean FL among fishing seasons (sets)"))
results.append(kw(sets, "FL_cm", "monsoon_season", "Set-mean FL among monsoon seasons (sets)"))
ss, sb = sets.loc[sets.province == "Sindh", "FL_cm"], sets.loc[sets.province == "Balochistan", "FL_cm"]
if len(ss) >= 3 and len(sb) >= 3:
    U, p = stats.mannwhitneyu(ss, sb, alternative="two-sided")
    results.append({"comparison": "Sindh vs Balochistan (set means)", "test": "Mann-Whitney U",
                    "n": len(ss) + len(sb), "statistic": U, "p": p, "median_1": ss.median(), "median_2": sb.median()})

res = pd.DataFrame(results)
res["significant_at_0.05"] = res["p"] < ALPHA if "p" in res else np.nan
save_table(res.round(5), "T07_statistical_tests", index=False)
print(res[["comparison", "test", "n", "statistic", "p"]].round(4).to_string(index=False))

# ---------------------------------------------------------------- GPS sensitivity (spatial tests)
# Same spatial tests (maritime zones, Sindh vs Balochistan, fish and set means) with all positions
# and without records whose position contains an unresolved one-dot GPS value (flag_pos_uncertain, script 01).
def spatial_tests(d, label):
    out = []
    z_ = d[d["maritime_zone"].isin(ZONE_ORDER[:-1])]
    if len(z_):
        out.append(kw(z_, "FL_cm", "maritime_zone", "FL among maritime zones (fish)"))
    s1, b1 = d.loc[d["province"] == "Sindh", "FL_cm"], d.loc[d["province"] == "Balochistan", "FL_cm"]
    if len(s1) >= 3 and len(b1) >= 3:
        U, p = stats.mannwhitneyu(s1, b1, alternative="two-sided")
        out.append({"comparison": "Sindh vs Balochistan (fish)", "test": "Mann-Whitney U", "n": len(s1) + len(b1),
                    "statistic": U, "p": p, "effect_size": stats.norm.isf(p / 2) / np.sqrt(len(s1) + len(b1)),
                    "effect_type": "r = Z/sqrt(N)", "median_1": s1.median(), "median_2": b1.median()})
        D, p = stats.ks_2samp(s1, b1)
        out.append({"comparison": "Sindh vs Balochistan (fish)", "test": "Kolmogorov-Smirnov",
                    "n": len(s1) + len(b1), "statistic": D, "p": p})
    st = d.groupby("set_id").agg(FL_cm=("FL_cm", "mean"), province=("province", "first"))
    s2, b2 = st.loc[st.province == "Sindh", "FL_cm"], st.loc[st.province == "Balochistan", "FL_cm"]
    if len(s2) >= 3 and len(b2) >= 3:
        U, p = stats.mannwhitneyu(s2, b2, alternative="two-sided")
        out.append({"comparison": "Sindh vs Balochistan (set means)", "test": "Mann-Whitney U",
                    "n": len(s2) + len(b2), "statistic": U, "p": p, "median_1": s2.median(), "median_2": b2.median()})
    o = pd.DataFrame(out); o.insert(0, "positions", label)
    return o

unc = lng["flag_pos_uncertain"].astype(bool)
gs = pd.concat([spatial_tests(lng, "all positions (main)"),
                spatial_tests(lng[~unc], "without uncertain positions (sensitivity)")], ignore_index=True)
if len(gs) and "p" in gs:
    gs["significant_at_0.05"] = gs["p"] < ALPHA
    gs.insert(1, "fish_excluded", np.where(gs["positions"].str.startswith("without"), int(unc.sum()), 0))
    save_table(gs.round(5), "T07b_spatial_tests_gps_sensitivity", index=False)
    piv = gs.pivot_table(index=["comparison", "test"], columns="positions", values="p", aggfunc="first")
    if piv.shape[1] == 2:
        same = ((piv.iloc[:, 0] < ALPHA) == (piv.iloc[:, 1] < ALPHA)).all()
        print(f"GPS sensitivity: {int(unc.sum())} fish with uncertain positions; "
              f"spatial conclusions {'unchanged' if same else 'CHANGE - see T07b'} without them")

# ---------------------------------------------------------------- box plots
def box(by, order, fname, xlabel):
    order = [o for o in order if o in set(lng[by])]
    data = [lng.loc[lng[by] == o, "FL_cm"] for o in order]
    fig, ax = plt.subplots(figsize=(max(4.5, 1.1 * len(order)), 3.6))
    bp = ax.boxplot(data, widths=0.5, patch_artist=True, showfliers=True,
                    flierprops=dict(marker="o", ms=3, mfc="none", mec="#8a8984"),
                    medianprops=dict(color="#0b0b0b", lw=1.5))
    for b in bp["boxes"]:
        b.set(facecolor="#cfe0f6", edgecolor=C_BAR, lw=1)
    ax.set_xticks(range(1, len(order) + 1), [f"{o}\n(n={len(d)})" for o, d in zip(order, data)], fontsize=8)
    ax.set_xlabel(xlabel); ax.set_ylabel("Curved fork length (cm)")
    savefig(fig, fname)

box("fishing_season", sorted(lng["fishing_season"].unique()), "F06_box_fishing_season", "Fishing season (Aug-May)")
box("monsoon_season", SEASON_ORDER, "F07_box_monsoon_season", "Monsoon season")
box("province", ["Sindh", "Balochistan"], "F08_box_province", "Province (by setting longitude)")

# ECDF Sindh vs Balochistan (visual for KS test)
if len(s_) and len(b_):
    fig, ax = plt.subplots(figsize=(5.5, 3.5))
    for v, lab, c in [(s_, "Sindh", C_CAT[0]), (b_, "Balochistan", C_CAT[1])]:
        v = np.sort(v)
        ax.step(v, np.arange(1, len(v) + 1) / len(v), where="post", color=c, lw=2, label=f"{lab} (n={len(v)})")
    ax.set_xlabel("Curved fork length (cm)"); ax.set_ylabel("Cumulative proportion"); ax.legend(frameon=False)
    savefig(fig, "F09_ecdf_province")
