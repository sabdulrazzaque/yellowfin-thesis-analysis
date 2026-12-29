"""
03_fishing_method_check.py  -  do the fishing methods (Fishing_Method column) catch different sizes of yellowfin?
Run after 01 (and 02). Writes a plain-language recommendation to tables/M00_fishing_method_recommendation.csv.

Why it matters: the observer data mix fishing methods. If methods catch different sizes, pooled length frequencies
mix two different catches, and if the mix of methods changed over the years, a "trend" in fish size could simply be
a change of method.

Checks
  M01 fish measured per method (and per method x fishing season)  -> did the method mix change over time?
  M02 length statistics per method (n, mean, median, P5, P95, % < L50)
  M03 Kruskal-Wallis (+ Dunn, Bonferroni) or Mann-Whitney between methods; KS test for the two main methods
  M03 also: chi-square test, method mix independent of fishing season?  (M05 trend within the main method)
  Decision rule (methods with >= 100 measured fish):
    sizes differ (p < 0.05) AND medians differ by >= one length class (BIN_WIDTH cm)
        -> "report results by method as well as pooled"
    otherwise -> "pooled analysis is justified (state the test in Chapter 3)"
  Figures: F15 length frequency by method, F16 method share by fishing season
"""
import importlib, cbop_config
importlib.reload(cbop_config)          # always use the latest cbop_config.py (Jupyter caches modules)
from cbop_config import *
from scipy import stats
import itertools

rec, lng = load_clean()
lng = lng.copy()
lng["method"] = lng["Fishing_Method"].astype(str).str.strip().replace({"nan": "(blank)", "": "(blank)"})
MIN_N = 100

cnt = lng["method"].value_counts()
mxs = pd.crosstab(lng["method"], lng["fishing_season"], margins=True, margins_name="Total")
save_table(mxs, "M01_fish_measured_by_method_and_season")
print("Measured fish by method:\n", cnt.to_string())

t = lng.groupby("method")["FL_cm"].apply(describe_fl).unstack()
t["pct_below_L50"] = pct_below_by(lng, "method")          # main weighting (cbop_config WEIGHTING_MAIN)
t = t.sort_values("n", ascending=False)
save_table(t.round(1), "M02_length_by_method")

main_m = cnt[cnt >= MIN_N].index.tolist()
tests, rec_text, differ = [], "", False
if len(main_m) < 2:
    rec_text = (f"Only one fishing method has >= {MIN_N} measured fish ({', '.join(main_m) or 'none'}); "
                "pooled analysis is effectively one method. State the method mix in Chapter 3.")
else:
    sub = lng[lng["method"].isin(main_m)]
    if len(main_m) == 2:
        a, b = [sub.loc[sub["method"] == m, "FL_cm"] for m in main_m]
        U, p = stats.mannwhitneyu(a, b, alternative="two-sided")
        tests.append({"test": "Mann-Whitney U", "groups": " vs ".join(main_m), "statistic": U, "p": p})
    else:
        H, p = stats.kruskal(*[sub.loc[sub["method"] == m, "FL_cm"] for m in main_m])
        tests.append({"test": "Kruskal-Wallis", "groups": ", ".join(main_m), "statistic": H, "p": p})
        for m1, m2 in itertools.combinations(main_m, 2):
            U, pp = stats.mannwhitneyu(sub.loc[sub["method"] == m1, "FL_cm"], sub.loc[sub["method"] == m2, "FL_cm"])
            npair = len(main_m) * (len(main_m) - 1) / 2
            tests.append({"test": "Mann-Whitney (Bonferroni)", "groups": f"{m1} vs {m2}", "statistic": U,
                          "p": min(1, pp * npair)})
    D, pks = stats.ks_2samp(sub.loc[sub["method"] == main_m[0], "FL_cm"], sub.loc[sub["method"] == main_m[1], "FL_cm"])
    tests.append({"test": "Kolmogorov-Smirnov (two main methods)", "groups": f"{main_m[0]} vs {main_m[1]}", "statistic": D, "p": pks})
    # method mix vs fishing season
    ct = pd.crosstab(sub["method"], sub["fishing_season"])
    chi2, pchi, dof, _ = stats.chi2_contingency(ct)
    tests.append({"test": "Chi-square: method mix vs fishing season", "groups": "all seasons", "statistic": chi2, "p": pchi})
    med = sub.groupby("method")["FL_cm"].median()
    gap = med.max() - med.min()
    differ = (tests[0]["p"] < ALPHA) and (gap >= BIN_WIDTH)
    mix_changes = pchi < ALPHA
    if differ:
        rec_text = (f"Methods catch different sizes (p = {tests[0]['p']:.3g}; medians differ by {gap:.0f} cm). "
                    "Report the main results pooled AND by method (tables M02-M03, figure F15), and say so in Chapter 3. ")
    else:
        rec_text = (f"No meaningful size difference between methods (p = {tests[0]['p']:.3g}; medians differ by {gap:.0f} cm, "
                    f"less than one {BIN_WIDTH} cm class). Pooling all methods is justified; state this test in Chapter 3. ")
    if mix_changes:
        rec_text += ("The mix of methods changed between fishing seasons (chi-square p = %.3g): when interpreting "
                     "trends over years, check them within the main method too (table M05)." % pchi)
        # trend within each main method
        rows = []
        so = sorted(lng["fishing_season"].unique()); idx = {s_: i for i, s_ in enumerate(so)}
        for m in main_m:
            mm = lng[lng["method"] == m]
            if mm["fishing_season"].nunique() >= 3:
                rho, pr = stats.spearmanr(mm["fishing_season"].map(idx), mm["FL_cm"])
                rows.append({"method": m, "seasons": mm["fishing_season"].nunique(), "n": len(mm),
                             "Spearman_rho_FL_vs_season": rho, "p": pr})
        if rows:
            save_table(pd.DataFrame(rows).round(4), "M05_trend_within_method", index=False)
    else:
        rec_text += "The mix of methods did not change significantly between fishing seasons."
save_table(pd.DataFrame(tests).round(5) if tests else pd.DataFrame(), "M03_method_tests", index=False)
pd.DataFrame([{"methods_with_100+_fish": ", ".join(main_m), "sizes_differ": differ, "recommendation": rec_text}]).to_csv(
    TAB_DIR / "M00_fishing_method_recommendation.csv", index=False, encoding="utf-8-sig")
print("\nRECOMMENDATION:\n" + rec_text)

# ---------------------------------------------------------------- figures
# Only drawn when the data hold more than one fishing method with 30+ fish: with one method the figures say nothing
# that one sentence (and table M02) does not.
show = [m_ for m_ in cnt.index[:3].tolist() if cnt[m_] >= 30]          # at most 3 methods on one plot
if len(show) < 2:
    print(f"F15 / F16 not drawn: only one fishing method with 30+ measured fish ({', '.join(map(str, cnt.index[:1]))}).")
else:
    edges = class_edges(lng["FL_cm"].min(), lng["FL_cm"].max())
    fig, ax = plt.subplots(figsize=(7, 3.8))
    for m, c in zip(show, C_CAT):
        v = lng.loc[lng["method"] == m, "FL_cm"]
        h, _ = np.histogram(v, bins=edges)
        ax.step(edges[:-1], np.r_[100 * h / max(h.sum(), 1)], where="post", color=c, lw=2, label=f"{m} (n = {len(v):,})")
    ax.axvline(L50, color="black", ls="-", lw=1, label=L50_LABEL)          # same L50 line style as F01-F04
    ax.set_xlim(edges[0], LF_PLOT_XMAX)
    ax.set_xlabel("Fork length (cm)"); ax.set_ylabel("Fish measured (%, unweighted)"); ax.legend(frameon=False, fontsize=8)
    ax.set_title("Length frequency by fishing method", fontsize=10)
    savefig(fig, "F15_LF_by_fishing_method")

    share = pd.crosstab(lng["fishing_season"], lng["method"], normalize="index")[show] * 100
    fig, ax = plt.subplots(figsize=(7, 3.6))
    for m, c in zip(show, C_CAT):
        ax.plot(share.index, share[m], "o-", color=c, lw=2, ms=5, label=m)
    ax.set_ylabel("Measured fish (%)"); ax.set_ylim(0, 105); ax.legend(frameon=False, fontsize=8)
    ax.set_title("Share of measured fish by fishing method and fishing season", fontsize=10)
    savefig(fig, "F16_method_share_by_season")
