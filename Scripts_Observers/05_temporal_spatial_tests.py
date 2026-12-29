"""
05_temporal_spatial_tests.py  -  Section 3.6.2 statistical comparisons of fork length
Shapiro-Wilk; Kruskal-Wallis + Dunn (Bonferroni) for fishing seasons and monsoon seasons;
Mann-Whitney U and two-sample KS for Sindh vs Balochistan (ECDF figure F09).
Robustness: the same tests on SET means (fish from one net set are not independent).
GPS sensitivity: spatial tests repeated without uncertain positions (T07b).
Weighting: rank tests use individual measured fish (each once) and set means; catch-weighted group
descriptions are in script 04 (T02w). The vessel-turnover trend (T09c) is given catch-weighted and unweighted.
Vessel turnover: the trend over fishing seasons is refitted within vessels (vessel fixed effects, SE clustered by
vessel) and on core vessels only (T09c; core vessels and their fish per season in T09d; figure F20).
Length model (stronger test for Section 4.3): mean FL of each catch record ~ fishing season + month + area + vessel,
weighted least squares with SE clustered by vessel: factor tests T09e, adjusted means T09f, trend T09g; figures F21 (adjusted means) and F22 (partial R² and season trend).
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
    # set means rounded to 1e-6 cm: removes floating-point noise so equal set means are tied the same way in Python and R
    sm = lng.groupby("set_id").agg(FL=("FL_cm", "mean"), s_=("fishing_season", "first"))
    sm["FL"] = sm["FL"].round(6)
    rho, p = stats.spearmanr(sm["s_"].map({s_: i for i, s_ in enumerate(seas_order)}), sm["FL"])
    results.append({"comparison": "Trend in set-mean FL over fishing seasons (sets)", "test": "Spearman rank correlation",
                    "n": len(sm), "statistic": rho, "p": p})
    med = lng.groupby("fishing_season")["FL_cm"].median().reindex(seas_order)
    lr = stats.linregress(np.arange(len(med)), med.values)
    results.append({"comparison": "Linear trend of seasonal median FL (cm per season)", "test": "OLS on season medians",
                    "n": len(med), "statistic": lr.slope, "p": lr.pvalue, "effect_size": lr.rvalue ** 2, "effect_type": "r^2"})

    # ---- Is the trend real, or caused by which vessels reported? (T09c)
    # (1) within-vessel trend: OLS  y = b * season_index + vessel fixed effects, SE clustered by vessel (CR1);
    # (2) the same and Spearman on CORE vessels only (>= CORE_MIN_FISH fish in >= CORE_MIN_SEASONS fishing seasons).
    CORE_MIN_SEASONS, CORE_MIN_FISH = 4, 30

    def fe_trend(y, t, g, w=None):
        """Within-vessel trend: (weighted) least squares with vessel fixed effects, SE clustered by vessel (CR1)."""
        y = np.asarray(y, float); t = np.asarray(t, float); g = pd.Series(g).astype(str).to_numpy()
        w = np.ones(len(y)) if w is None else np.asarray(w, float)
        ok_ = np.isfinite(y) & np.isfinite(t) & np.isfinite(w) & (w > 0)
        y, t, g, w = y[ok_], t[ok_], g[ok_], w[ok_]
        sw = np.sqrt(w / w.mean())
        G_ = pd.get_dummies(g, drop_first=False).to_numpy(float)
        X_ = np.column_stack([t, G_]) * sw[:, None]
        y = y * sw
        XtX_inv = np.linalg.pinv(X_.T @ X_)
        beta = XtX_inv @ X_.T @ y
        e_ = y - X_ @ beta
        groups = pd.unique(g); ng = len(groups)
        meat = np.zeros((X_.shape[1], X_.shape[1]))
        for gg in groups:
            m_ = g == gg
            sg = X_[m_].T @ e_[m_]
            meat += np.outer(sg, sg)
        n_, k_ = X_.shape
        V = XtX_inv @ meat @ XtX_inv * (ng / (ng - 1)) * ((n_ - 1) / (n_ - k_)) if ng > 1 else np.full_like(XtX_inv, np.nan)
        se = float(np.sqrt(V[0, 0])) if ng > 1 else np.nan
        tval = beta[0] / se if se and np.isfinite(se) else np.nan
        pval = 2 * stats.t.sf(abs(tval), ng - 1) if ng > 1 and np.isfinite(tval) else np.nan
        return float(beta[0]), se, pval, ng, n_

    sidx = lng["fishing_season"].map({s_: i for i, s_ in enumerate(seas_order)}).to_numpy(float)
    juv01 = (lng["FL_cm"] < L50).astype(float).to_numpy()
    vs_n = lng.groupby(["Reg_no", "fishing_season"]).size().unstack(fill_value=0)
    core = vs_n.index[(vs_n >= CORE_MIN_FISH).sum(axis=1) >= CORE_MIN_SEASONS]
    is_core = lng["Reg_no"].isin(core).to_numpy()
    t9c = []
    W9 = lng["w_catch"].to_numpy(float)
    def add_row(label, subset, y, unit, weighted=False):
        b_, se_, p_, ng_, n_ = fe_trend(y[subset], sidx[subset], lng["Reg_no"].to_numpy()[subset],
                                        W9[subset] if weighted else None)
        t9c.append({"analysis": label + (", catch-weighted" if weighted else ", unweighted"), "outcome": unit,
                    "fish": int(n_), "vessels": int(ng_),
                    "slope_per_season": b_, "SE_clustered_by_vessel": se_,
                    "CI95_low": b_ - stats.t.ppf(0.975, max(ng_ - 1, 1)) * se_,
                    "CI95_high": b_ + stats.t.ppf(0.975, max(ng_ - 1, 1)) * se_, "p": p_})
    allm = np.ones(len(lng), bool)
    for wtd_ in ([True, False] if WEIGHTING_MAIN == "catch" else [False, True]):
        add_row("within-vessel trend, all vessels", allm, lng["FL_cm"].to_numpy(float), "FL (cm per season)", wtd_)
        add_row("within-vessel trend, all vessels", allm, 100 * juv01, "share < L50 (percentage points per season)", wtd_)
        if is_core.sum() and len(core) >= 2:
            add_row(f"within-vessel trend, core vessels (n = {len(core)})", is_core, lng["FL_cm"].to_numpy(float), "FL (cm per season)", wtd_)
            add_row(f"within-vessel trend, core vessels (n = {len(core)})", is_core, 100 * juv01, "share < L50 (percentage points per season)", wtd_)
    # unweighted rank checks on core vessels (once, outside the weighting loop)
    if is_core.sum() and len(core) >= 2:
        rho_c, p_c = stats.spearmanr(sidx[is_core], lng["FL_cm"].to_numpy()[is_core])
        t9c.append({"analysis": f"Spearman, core vessels only (n = {len(core)})", "outcome": "FL (rho)",
                    "fish": int(is_core.sum()), "vessels": len(core), "slope_per_season": rho_c, "p": p_c})
        medc = lng[is_core].groupby("fishing_season")["FL_cm"].median().reindex(seas_order)
        ok_m = medc.notna()
        if ok_m.sum() >= 3:
            lrc = stats.linregress(np.arange(len(medc))[ok_m.to_numpy()], medc[ok_m].values)
            t9c.append({"analysis": f"OLS on season medians, core vessels (n = {len(core)})", "outcome": "median FL (cm per season)",
                        "fish": int(is_core.sum()), "vessels": len(core), "slope_per_season": lrc.slope, "p": lrc.pvalue})
    rho_a, p_a = stats.spearmanr(sidx, lng["FL_cm"])
    t9c.insert(0, {"analysis": "Spearman, all vessels (as in T07)", "outcome": "FL (rho)", "fish": len(lng),
                   "vessels": int(lng["Reg_no"].nunique()), "slope_per_season": rho_a, "p": p_a})
    T9c = pd.DataFrame(t9c)
    T9c["note"] = (f"core vessels = >= {CORE_MIN_FISH} measured fish in >= {CORE_MIN_SEASONS} fishing seasons; "
                   "within-vessel trend = OLS with vessel fixed effects, SE clustered by vessel")
    save_table(T9c.round(4), "T09c_trend_vessel_adjusted", index=False)
    # F20: season means, all vessels vs core vessels, catch-weighted and unweighted
    fig, ax = plt.subplots(figsize=(7.5, 3.8))
    xs = np.arange(len(seas_order))
    for lab_, msk, wtd, st_, col_ in [("all vessels, catch-weighted", allm, True, "o-", WEIGHT_COL["catch"]),
                                      ("all vessels, unweighted", allm, False, "o:", WEIGHT_COL["unweighted"]),
                                      (f"core vessels (n = {len(core)}), catch-weighted", is_core, True, "s--",
                                       WEIGHT_COL["core"])]:
        if not msk.sum():
            continue
        d_ = lng[msk]
        v_ = [wmean(d_.loc[d_["fishing_season"] == s_, "FL_cm"], d_.loc[d_["fishing_season"] == s_, "w_catch"] if wtd
                    else np.ones((d_["fishing_season"] == s_).sum())) for s_ in seas_order]
        ax.plot(xs, v_, st_, lw=1.5, color=col_, label=lab_, mfc="white" if "core" in lab_ else None)
    wv = T9c[T9c["analysis"].str.startswith("within-vessel trend, all vessels") & (T9c["outcome"] == "FL (cm per season)")]
    if len(wv):
        r_ = wv.iloc[0]
        ax.text(0.02, 0.97, f"within-vessel trend: {r_['slope_per_season']:.2f} cm per season "
                            f"(95% CI {r_['CI95_low']:.2f} to {r_['CI95_high']:.2f}, {p_txt(r_['p'])})",
                transform=ax.transAxes, fontsize=8, bbox=TXT_BOX, va="top")
        ax.set_ylim(ax.get_ylim()[0], ax.get_ylim()[1] + 0.12 * np.diff(ax.get_ylim())[0])   # room above the lines
    ax.set_xticks(xs, seas_order, rotation=30, fontsize=8)
    ax.set_ylabel("Mean fork length (cm)"); legend_outside(ax, "below", ncol=3, y=-0.25, fontsize=7.5)
    ax.set_title("Size trend over fishing seasons: does it survive vessel turnover?", fontsize=10)
    savefig(fig, "F20_trend_vessel_turnover")
    save_table(vs_n.loc[core] if len(core) else vs_n.iloc[0:0], "T09d_core_vessels_fish_by_season")
    print(T9c.round(3).to_string(index=False))

# Pairwise KS between monsoon seasons (Bonferroni)
ks_rows = []
seas = [s for s in SEASON_ORDER if s in set(lng["monsoon_season"])]
pairs = list(itertools.combinations(seas, 2))
for a, b in pairs:
    D, p = stats.ks_2samp(lng.loc[lng.monsoon_season == a, "FL_cm"], lng.loc[lng.monsoon_season == b, "FL_cm"])
    ks_rows.append({"group_1": a, "group_2": b, "D": D, "p_raw": p, "p_bonferroni": min(1, p * len(pairs))})
save_table(pd.DataFrame(ks_rows).round(4), "T09_ks_monsoon_seasons_pairwise", index=False)

# ---------------------------------------------------------------- set-level robustness
# set means rounded to 1e-6 cm: removes floating-point noise so equal set means are tied the same way in Python and R
sets = lng.groupby("set_id").agg(FL_cm=("FL_cm", "mean"), fishing_season=("fishing_season", "first"),
                                 monsoon_season=("monsoon_season", "first"), province=("province", "first"))
sets["FL_cm"] = sets["FL_cm"].round(6)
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
    st["FL_cm"] = st["FL_cm"].round(6)                  # as the set means above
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
    fig, ax = plt.subplots(figsize=(max(6.5, 1.1 * len(order) + 2.5), 3.8))   # same text size as the other figures
    bp = ax.boxplot(data, widths=0.5, patch_artist=True, showfliers=True,
                    flierprops=dict(marker="o", ms=3, mfc="none", mec="#8a8984"),
                    medianprops=dict(color="#0b0b0b", lw=1.5))
    for b in bp["boxes"]:
        b.set(facecolor="#e3eefa", edgecolor=C_BAR, lw=1)
    # catch-weighted mean of each group (the MAIN result), on top of the box plot of measured fish
    wm_ = [wmean(lng.loc[lng[by] == o, "FL_cm"], lng.loc[lng[by] == o, "w_main"]) for o in order]
    ax.scatter(range(1, len(order) + 1), wm_, marker="D", s=28, color="#f28e5b", zorder=4,
               label=f"mean, {WEIGHT_LABEL.split(' (')[0]}")
    ax.axhline(L50, color="#0b0b0b", ls=":", lw=1, label=L50_LABEL)   # in the legend: no text over boxes or whiskers
    labs_ = [str(o).replace(" inter-monsoon", "\ninter-monsoon") for o in order]
    ax.set_xticks(range(1, len(order) + 1), [f"{o}\n(n={len(d)})" for o, d in zip(labs_, data)], fontsize=8)
    ax.set_xlabel(xlabel); ax.set_ylabel("Fork length (cm)")
    from matplotlib.patches import Patch
    h_ = [Patch(facecolor="#e3eefa", edgecolor=C_BAR, label="measured fish (median, quartiles)")] + \
         ax.get_legend_handles_labels()[0]
    ax.legend(handles=h_, loc="upper left", bbox_to_anchor=(1.01, 1.0), borderaxespad=0, fontsize=7.5)
    ax.set_title(f"Fork length by {xlabel.split(' (')[0].lower()}")
    fig.tight_layout()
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
    ax.set_xlabel("Fork length (cm)"); ax.set_ylabel("Cumulative proportion of measured fish"); ax.legend(frameon=False)
    ax.set_xlim(right=LF_PLOT_XMAX)
    ax.set_title("Cumulative length distribution by province (measured fish, unweighted)")
    savefig(fig, "F09_ecdf_province")

# ---------------------------------------------------------------- length model (T09e-T09g, F21)
# Season, month, area and vessel overlap (different vessels fished in different seasons and places), so one-factor
# tests can mistake one for another. A linear model of the mean fork length of each catch record on all of them at
# once separates their effects:  mean FL ~ fishing season + month + area + vessel  (weighted least squares).
# Unit = catch record (its measured fish are one sample of that catch). Weights: TN_Count (catch-weighted, MAIN when
# WEIGHTING_MAIN = "catch"; the record mean represents all fish in the catch) or fish measured (unweighted check).
# SE clustered by vessel (CR1). Factor tests: cluster-robust Wald F; partial R² from the drop-one weighted SSE.
# Adjusted means: each record predicted with the factor set to one level, averaged with the same weights.
import traceback
try:
    MONTH_NAME = {8: "Aug", 9: "Sep", 10: "Oct", 11: "Nov", 12: "Dec", 1: "Jan", 2: "Feb", 3: "Mar", 4: "Apr", 5: "May"}
    rm_ = lng.groupby("row_id").agg(mean_FL=("FL_cm", "mean"), n_measured=("FL_cm", "size"), TN_Count=("TN_Count", "first"),
                                    fishing_season=("fishing_season", "first"), month=("month", "first"),
                                    Reg_no=("Reg_no", "first"), maritime_zone=("maritime_zone", "first"),
                                    province=("province", "first")).reset_index()
    use_zone = rm_["maritime_zone"].notna().sum() > 0.5 * len(rm_) and rm_["maritime_zone"].nunique() > 1
    rm_["area"] = (rm_["maritime_zone"] if use_zone else rm_["province"]).astype(object).where(lambda v: v.notna(), "unknown")
    rm_["month_cat"] = rm_["month"].map(MONTH_NAME)
    rm_["season_index"] = rm_["fishing_season"].map({s_: i for i, s_ in enumerate(sorted(rm_["fishing_season"].unique()))})
    area_lab = "maritime zone" if use_zone else "province"
    FACT = ["fishing_season", "month_cat", "area", "Reg_no"]
    LAB = {"fishing_season": "fishing season", "month_cat": "month", "area": area_lab, "Reg_no": "vessel"}
    # records without a usable TN_Count take the number measured as their catch (they cannot be raised)
    rm_["TN_Count"] = pd.to_numeric(rm_["TN_Count"], errors="coerce")
    rm_["TN_Count"] = rm_["TN_Count"].where(rm_["TN_Count"] >= rm_["n_measured"], rm_["n_measured"])
    rm_ = rm_[np.isfinite(rm_["mean_FL"]) & rm_["Reg_no"].notna() & rm_["fishing_season"].notna()].reset_index(drop=True)
    rm_["season_index"] = rm_["fishing_season"].map({s_: i for i, s_ in enumerate(sorted(rm_["fishing_season"].unique()))})
    y_ = rm_["mean_FL"].to_numpy(float)
    w_catch_r = rm_["TN_Count"].to_numpy(float)
    print(f"length model: {len(rm_)} catch records, {rm_['Reg_no'].nunique()} vessels, area = {area_lab}")
    w_unw_r = rm_["n_measured"].to_numpy(float)
    mods = [("catch-weighted", w_catch_r), ("unweighted", w_unw_r)]
    if WEIGHTING_MAIN != "catch":
        mods = mods[::-1]
    N_WCB = 9999                # wild cluster bootstrap draws for the trend p-value (about 10-30 s per model)
    t9e, t9f, t9g = [], [], []
    for wlab, wr in mods:
        main_tag = " (MAIN)" if wlab == mods[0][0] else ""
        X, names, terms = glm_design(rm_, FACT)
        fit = wls_cluster(X, y_, wr, rm_["Reg_no"])
        for f in FACT:
            keep = [j for j in range(X.shape[1]) if j not in terms[f]]
            fr = wls_cluster(X[:, keep], y_, wr, rm_["Reg_no"])
            if f == "Reg_no":
                # vessel is the cluster, so a vessel-clustered test of the vessel term is not valid: classical F test
                d1 = len(terms[f]); d2 = fit["n"] - X.shape[1]
                Fv = ((fr["sse"] - fit["sse"]) / d1) / (fit["sse"] / d2)
                pv = float(stats.f.sf(Fv, d1, d2)); test_ = "classical F (drop-one)"
            else:
                Fv, d1, d2, pv = wald_term(fit, terms[f]); test_ = "Wald F, clustered by vessel"
            t9e.append({"weighting": wlab + main_tag, "term": LAB[f], "levels": len(terms[f]) + 1, "test": test_, "F": Fv,
                        "df1": d1, "df2": d2, "p": pv, "partial_R2": (fr["sse"] - fit["sse"]) / fr["sse"]})
        for f in ["fishing_season", "month_cat", "area"]:
            am = adjusted_means(rm_, FACT, (), fit, f, wr)
            am.insert(0, "term", LAB[f]); am.insert(0, "weighting", wlab + main_tag)
            raw = rm_.assign(_w=wr, _wy=wr * y_).groupby(rm_[f].astype(str))[["_w", "_wy"]].sum()
            am["raw_mean"] = am["level"].map(raw["_wy"] / raw["_w"])
            am["records"] = am["level"].map(rm_[f].astype(str).value_counts())
            t9f.append(am)
        # trend: season as a number, with and without vessel
        for lab_, fs_ in [("with vessel", ["month_cat", "area", "Reg_no"]), ("without vessel", ["month_cat", "area"])]:
            Xt, nt, tt = glm_design(rm_, fs_, numeric=["season_index"])
            ft = wls_cluster(Xt, y_, wr, rm_["Reg_no"])
            j = tt["season_index"][0]
            b_, se_ = ft["beta"][j], float(np.sqrt(ft["V"][j, j]))
            tq = stats.t.ppf(0.975, ft["G"] - 1)
            t9g.append({"weighting": wlab + main_tag, "model": f"mean FL ~ season (numeric) + month + {area_lab} " +
                        ("+ vessel" if lab_ == "with vessel" else "(no vessel)"), "slope_cm_per_season": b_,
                        "SE_clustered": se_, "CI95_low": b_ - tq * se_, "CI95_high": b_ + tq * se_,
                        "p": 2 * stats.t.sf(abs(b_ / se_), ft["G"] - 1),
                        # wild cluster bootstrap p (Webb weights): the main test with only ~27 vessel clusters
                        "p_wild_cluster_bootstrap": wild_cluster_boot_p(Xt, y_, wr, rm_["Reg_no"], j, B=N_WCB)[0],
                        "records": ft["n"], "vessels": ft["G"]})
    T9e = pd.DataFrame(t9e); T9f = pd.concat(t9f, ignore_index=True); T9g = pd.DataFrame(t9g)
    for t_ in (T9e, T9f, T9g):
        t_["note"] = (f"unit = catch record; model mean FL ~ season + month + {area_lab} + vessel; weighted least squares; "
                      "SE clustered by vessel" + ("; trend p: report p_wild_cluster_bootstrap (few clusters)"
                                                  if "p_wild_cluster_bootstrap" in t_ else ""))
    save_table(T9e.round(4), "T09e_length_model_factor_tests", index=False)
    save_table(T9f.round(2), "T09f_length_model_adjusted_means", index=False)
    save_table(T9g.round(4), "T09g_length_model_trend", index=False)
    print(T9e.round(3).to_string(index=False))
    print(T9g.round(3).to_string(index=False))

    # F21: raw vs model-adjusted means by fishing season, month and area (MAIN weighting)
    mtag = mods[0][0] + " (MAIN)"
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), gridspec_kw=dict(width_ratios=[1, 1, 1.35]), sharey=True)
    n_unknown_ = int((rm_["area"] == "unknown").sum())
    for ax, term in zip(axes, ["fishing season", "month", area_lab]):
        d_ = T9f[(T9f["weighting"] == mtag) & (T9f["term"] == term)].copy()
        if term == area_lab:      # records without a position stay in the model but are not a place: not drawn
            d_ = d_[d_["level"].astype(str) != "unknown"]
        if term == "month":
            d_["o"] = d_["level"].map({v: i for i, v in enumerate(MONTH_NAME.values())}); d_ = d_.sort_values("o")
        elif term == area_lab and use_zone:          # maritime zones from the coast outwards
            d_["o"] = d_["level"].map({v: i for i, v in enumerate(ZONE_ORDER)}).fillna(99); d_ = d_.sort_values("o")
        xs = np.arange(len(d_))
        ax.errorbar(xs, d_["adjusted_mean"], yerr=[d_["adjusted_mean"] - d_["CI95_low"], d_["CI95_high"] - d_["adjusted_mean"]],
                    fmt="o", color="#f28e5b", capsize=3, label="adjusted (model)")
        ax.plot(xs, d_["raw_mean"], "s", color=C_BAR, mfc="none", label="raw")
        import textwrap as _tw
        ax.set_xticks(xs, [ZONE_SHORT.get(str(v_), "\n".join(_tw.wrap(str(v_), 11))) for v_ in d_["level"]],
                      rotation=30 if term == area_lab else 35, ha="right", fontsize=7)
        tt_ = ("(a) ", "(b) ", "(c) ")[["fishing season", "month", area_lab].index(term)] + term
        pr = T9e[(T9e["weighting"] == mtag) & (T9e["term"] == term)]
        if len(pr):
            tt_ += f"\nF = {pr['F'].iloc[0]:.1f}, {p_txt(pr['p'].iloc[0])}, partial R² = {pr['partial_R2'].iloc[0]:.3f}"
        ax.set_title(tt_, fontsize=8.5, loc="left")
    axes[0].set_ylabel("Mean fork length (cm)")
    legend_outside(axes[0], "below", ncol=2, y=-0.3, fontsize=7.5)
    if term == area_lab and n_unknown_:
        axes[2].text(0.99, 0.02, f"{n_unknown_} records without a position: in the model, not shown",
                     transform=axes[2].transAxes, ha="right", va="bottom", fontsize=6.5, color=C_TEXT2)
    fig.suptitle(f"Model-adjusted mean fork length by season, month and {area_lab}", fontsize=9)
    fig.tight_layout()
    savefig(fig, "F21_length_model_adjusted_means")

    # F22: what explains record mean length (partial R², both weightings) and the season trend with / without
    # vessel (slope and 95% CI, both weightings). Shows the T09e and T09g results in one figure.
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.8), gridspec_kw=dict(width_ratios=[1, 1.25]))
    ax = axes[0]
    terms_ = [LAB[f] for f in FACT]
    wl_ = list(dict.fromkeys(T9e["weighting"]))
    hgt = 0.38
    for k_, w_ in enumerate(wl_):
        v_ = T9e[T9e["weighting"] == w_].set_index("term").reindex(terms_)
        yy = np.arange(len(terms_)) + (k_ - 0.5) * hgt
        col_ = WEIGHT_COL["catch"] if w_.startswith("catch") else WEIGHT_COL["unweighted"]
        ax.barh(yy, 100 * v_["partial_R2"].to_numpy(float), height=hgt, color=col_, label=w_)
        for y0_, r2_, p_ in zip(yy, 100 * v_["partial_R2"].to_numpy(float), v_["p"].to_numpy(float)):
            if np.isfinite(r2_):
                ax.text(r2_, y0_, f" {r2_:.1f}%  ({p_txt(p_)})", va="center",
                        fontsize=7, color=C_TEXT2)
    ax.set_yticks(range(len(terms_)), terms_); ax.invert_yaxis()
    ax.set_xlim(0, max(5, 1.6 * 100 * np.nanmax(T9e["partial_R2"].to_numpy(float))))
    ax.set_xlabel("Partial R² (% of variance explained by the term)")
    ax.set_title("(a) Which factors explain record mean length", fontsize=9, loc="left")
    legend_outside(ax, "below", ncol=2, y=-0.2, fontsize=7.5)
    ax = axes[1]
    g_ = T9g.reset_index(drop=True)
    yl_ = [f"{r_['weighting'].replace(' (MAIN)', '*')}\n{'with vessel' if '+ vessel' in r_['model'] else 'no vessel'}"
           for _, r_ in g_.iterrows()]
    for i_, r_ in g_.iterrows():
        col_ = WEIGHT_COL["catch"] if r_["weighting"].startswith("catch") else WEIGHT_COL["unweighted"]
        mfc_ = col_ if "+ vessel" in r_["model"] else "white"
        ax.errorbar(r_["slope_cm_per_season"], i_, xerr=[[r_["slope_cm_per_season"] - r_["CI95_low"]],
                    [r_["CI95_high"] - r_["slope_cm_per_season"]]], fmt="o", color=col_, mfc=mfc_, capsize=3, ms=6)
        p_show = r_["p_wild_cluster_bootstrap"] if "p_wild_cluster_bootstrap" in r_ and pd.notna(r_.get("p_wild_cluster_bootstrap")) else r_["p"]
        ax.text(r_["CI95_high"], i_, f"  {r_['slope_cm_per_season']:+.2f} cm ({p_txt(p_show)})", va="center",
                fontsize=7, color=C_TEXT2)
    ax.axvline(0, color="#0b0b0b", lw=0.8, ls="--")
    ax.set_yticks(range(len(g_)), yl_, fontsize=7.5); ax.invert_yaxis()
    xr_ = max(abs(g_["CI95_low"]).max(), abs(g_["CI95_high"]).max())
    ax.set_xlim(-1.15 * xr_, 1.9 * xr_)
    ax.set_xlabel("Change in mean FL per season (cm; 95% CI clustered by vessel; p: wild cluster bootstrap)")
    ax.set_title("(b) Season trend with and without vessel (* = main weighting)", fontsize=9, loc="left")
    fig.suptitle(f"Length model of catch-record mean FL: season + month + {area_lab} + vessel (T09e, T09g)", fontsize=10)
    fig.tight_layout()
    savefig(fig, "F22_length_model_effects_and_trend")
except Exception as err_:      # keep the rest of the run; the summary (13) reports the failure
    traceback.print_exc()
    print(f"\nLENGTH MODEL FAILED: {err_!r}. Send this message (and the lines above) for checking.")
    save_table(pd.DataFrame([{"weighting": "failed", "term": "length model", "error": repr(err_)}]),
               "T09e_length_model_factor_tests", index=False)
    for f_ in ("T09f_length_model_adjusted_means", "T09g_length_model_trend"):   # no stale results from an older run
        (TAB_DIR / f"{f_}.csv").unlink(missing_ok=True)
    for f_ in ("F21_length_model_adjusted_means", "F22_length_model_effects_and_trend"):
        (FIG_DIR / f"{f_}.png").unlink(missing_ok=True)
