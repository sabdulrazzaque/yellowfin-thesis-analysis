"""
L02_lab_morphometrics.py  —  SFL–CFL conversion, girth and height vs length
==========================================================================
Thesis: Chapter 3 section 3.6.7 (morphometric relationships); Chapter 4 lab section.

What it does
------------
1. CFL vs SFL: OLS regression in both directions (CFL = a + b·SFL and
   SFL = a + b·CFL) with 95% CIs, test of b = 1, r²; mean difference
   (CFL − SFL) with paired t-test and Wilcoxon signed-rank test, effect size
   (Cohen's dz) and Bland–Altman 95% limits of agreement; mean CFL/SFL ratio.
   The SFL = f(CFL) equation converts curved lengths to straight fork length
   (used in L05 when observer lengths are treated as curved).
2. Girth vs SFL and height vs SFL: OLS with 95% CIs; ratios (girth/SFL,
   height/SFL) by month and sex.
3. Plots with 95% confidence and prediction bands.

Valid only for the SFL range of the lab fish (printed and saved).

Outputs: L02_lab_morphometrics.xlsx, Figures/L02_F01..F03
Run:  %run L02_lab_morphometrics.py
"""
import importlib
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats

import lab_config
import lab_tools
importlib.reload(lab_config)
importlib.reload(lab_tools)
cfg, T = lab_config, lab_tools

T.ensure_dirs(cfg)
print("L02 — morphometric relationships")
df = T.load_clean(cfg)


def reg_row(label, x, y, xname, yname):
    f = T.ols(x, y)
    t1, p1 = T.t_test_coef(f["b"], f["se_b"], f["df"], 1.0)
    return f, {"Relationship": label, "Equation": f"{yname} = a + b·{xname}", "n": f["n"],
               "a": f["a"], "a_95lo": f["a_lo"], "a_95hi": f["a_hi"],
               "b": f["b"], "b_SE": f["se_b"], "b_95lo": f["b_lo"], "b_95hi": f["b_hi"],
               "r2": f["r2"], "residual_SD": f["s"], "t_(b=1)": t1, "p_(b=1)": p1,
               f"{xname}_min": f["x_min"], f"{xname}_max": f["x_max"]}


rows, fits, key = [], {}, []

# --- 1. CFL vs SFL ----------------------------------------------------------------------
d = df[["sfl", "cfl", "sex_code", "year_month"]].dropna(subset=["sfl", "cfl"])
d = d[~df.loc[d.index, "flag_cfl_sfl"].astype(bool)] if "flag_cfl_sfl" in df else d
diff_tab = pd.DataFrame()
if len(d) >= 3:
    fits["cfl_on_sfl"], r = reg_row("CFL from SFL", d["sfl"], d["cfl"], "SFL", "CFL")
    rows.append(r)
    fits["sfl_on_cfl"], r = reg_row("SFL from CFL (conversion curved → straight)", d["cfl"], d["sfl"], "CFL", "SFL")
    rows.append(r)
    diff = d["cfl"] - d["sfl"]
    t, p = stats.ttest_rel(d["cfl"], d["sfl"])
    try:
        w, pw = stats.wilcoxon(diff[diff != 0])
    except ValueError:
        w, pw = np.nan, np.nan
    sd = diff.std(ddof=1)
    diff_tab = pd.DataFrame([
        {"Statistic": "n pairs", "Value": len(d)},
        {"Statistic": "Mean CFL − SFL (cm)", "Value": diff.mean()},
        {"Statistic": "SD of difference (cm)", "Value": sd},
        {"Statistic": "95% CI of mean difference, low", "Value": diff.mean() - stats.t.ppf(0.975, len(d) - 1) * sd / np.sqrt(len(d))},
        {"Statistic": "95% CI of mean difference, high", "Value": diff.mean() + stats.t.ppf(0.975, len(d) - 1) * sd / np.sqrt(len(d))},
        {"Statistic": "Median difference (cm)", "Value": diff.median()},
        {"Statistic": "Bland–Altman lower limit of agreement (cm)", "Value": diff.mean() - 1.96 * sd},
        {"Statistic": "Bland–Altman upper limit of agreement (cm)", "Value": diff.mean() + 1.96 * sd},
        {"Statistic": "Mean CFL/SFL ratio", "Value": (d["cfl"] / d["sfl"]).mean()},
        {"Statistic": "Paired t", "Value": t}, {"Statistic": "p (paired t)", "Value": p},
        {"Statistic": "Cohen's dz", "Value": diff.mean() / sd if sd else np.nan},
        {"Statistic": "Wilcoxon W", "Value": w}, {"Statistic": "p (Wilcoxon)", "Value": pw},
        {"Statistic": "Spearman rho, difference vs mean length (proportional bias)",
         "Value": stats.spearmanr((d["cfl"] + d["sfl"]) / 2, diff)[0]},
        {"Statistic": "p (Spearman)", "Value": stats.spearmanr((d["cfl"] + d["sfl"]) / 2, diff)[1]},
    ])
    # regression-based limits of agreement (Bland & Altman 1999): used because the difference grows with length
    _m = ((d["cfl"] + d["sfl"]) / 2).values
    _b1, _b0 = np.polyfit(_m, diff.values, 1)
    _rsd = np.std(diff.values - (_b0 + _b1 * _m), ddof=2)
    diff_tab = pd.concat([diff_tab, pd.DataFrame([
        {"Statistic": "Bias line intercept (CFL − SFL on mean length)", "Value": _b0},
        {"Statistic": "Bias line slope (cm per cm of mean length)", "Value": _b1},
        {"Statistic": "Residual SD about the bias line (cm)", "Value": _rsd},
        {"Statistic": "Regression-based limits of agreement (± cm about the bias line)", "Value": 1.96 * _rsd}])],
        ignore_index=True)
    f = fits["sfl_on_cfl"]
    key += [T.key_row("SFL–CFL pairs", len(d)),
            T.key_row("Conversion SFL = a + b·CFL", f"SFL = {f['a']:.3f} + {f['b']:.4f}·CFL",
                      f"r² {f['r2']:.3f}; CFL {f['x_min']:.1f}–{f['x_max']:.1f} cm"),
            T.key_row("Mean CFL − SFL (cm)", round(diff.mean(), 2),
                      f"95% limits of agreement {diff.mean() - 1.96 * sd:.2f} to {diff.mean() + 1.96 * sd:.2f}; "
                      f"paired t p = {T.fmt_p(p)}")]
else:
    print("  fewer than 3 fish with both SFL and CFL — conversion skipped")

# --- 2. girth and height vs SFL --------------------------------------------------------------
for var, name in [("girth", "Girth"), ("height", "Height")]:
    g = df[["sfl", var]].dropna()
    g = g[~df.loc[g.index, f"flag_{var}_ratio"].astype(bool)]
    if len(g) >= 3:
        fits[var], r = reg_row(f"{name} from SFL", g["sfl"], g[var], "SFL", name)
        rows.append(r)
        key.append(T.key_row(f"{name} = a + b·SFL", f"{fits[var]['a']:.3f} + {fits[var]['b']:.4f}·SFL",
                             f"n {fits[var]['n']}, r² {fits[var]['r2']:.3f}"))
reg_tab = pd.DataFrame(rows)

# Ratios by month and sex (Kruskal–Wallis + Dunn; Mann–Whitney F vs M)
# ratios flagged in L01 (robust |z| > limit, e.g. height = SFL typed in the height column) are not used in the
# ratio tests or in the monthly box plots (L02_F03), as they are already left out of the girth / height fits
for var in ("girth", "height"):
    df.loc[df[f"flag_{var}_ratio"].astype(bool), f"{var}_ratio"] = np.nan
ratio_tests, ratio_desc, dunn_all = [], [], []
for var, name in [("girth_ratio", "Girth/SFL"), ("height_ratio", "Height/SFL"),
                  ("cfl_minus_sfl", "CFL − SFL (cm)")]:
    for grp in ["year_month", "sex_code"]:
        sub = df[[var, grp]].dropna()
        if grp == "sex_code":
            sub = sub[sub[grp].isin(["F", "M"])]
        if len(sub) == 0:
            continue
        desc = sub.groupby(grp)[var].agg(["size", "mean", "std", "median"]).reset_index()
        desc.insert(0, "Variable", name)
        desc = desc.rename(columns={grp: "Group"})
        ratio_desc.append(desc)
        if grp == "sex_code":
            m = T.mann_whitney(sub.loc[sub[grp] == "F", var], sub.loc[sub[grp] == "M", var])
            ratio_tests.append({"Variable": name, "By": "sex (F vs M)", "Test": "Mann–Whitney",
                                "Statistic": m["U"], "p": m["p"], "Effect size": m["effect_r"],
                                "Effect measure": "r", "n": m["n_1"] + m["n_2"]})
        else:
            kw, dunn = T.kruskal_dunn(sub[var], sub[grp], cfg.MIN_N_GROUP)
            ratio_tests.append({"Variable": name, "By": "month", "Test": "Kruskal–Wallis",
                                "Statistic": kw["H"], "p": kw["p"], "Effect size": kw["epsilon2"],
                                "Effect measure": "epsilon²", "n": kw["n"], "Note": kw["note"]})
            if len(dunn):
                dunn.insert(0, "Variable", name)
                dunn_all.append(dunn)

T.save_excel({"KEY": pd.DataFrame(key), "Regressions": reg_tab, "CFL_minus_SFL": diff_tab,
              "Ratio_tests": pd.DataFrame(ratio_tests),
              "Ratio_by_group": pd.concat(ratio_desc) if ratio_desc else None,
              "Dunn_month": pd.concat(dunn_all) if dunn_all else None},
             os.path.join(cfg.TAB_DIR, "L02_lab_morphometrics.xlsx"))


# --- 3. figures --------------------------------------------------------------------------------
def band_plot(ax, x, y, fit, xlabel, ylabel, title, one_to_one=False):
    ax.scatter(x, y, s=14, alpha=0.6, color="#7fa7d9", edgecolor="none")
    xs = np.linspace(min(x), max(x), 100)
    pr = T.ols_predict(fit, xs)
    ax.plot(xs, pr["fit"], color="black", lw=1.5, label=f"y = {fit['a']:.2f} + {fit['b']:.3f}x  (r² {fit['r2']:.3f})")
    ax.fill_between(xs, pr["ci_lo"], pr["ci_hi"], color="grey", alpha=0.35, label="95% CI")
    ax.plot(xs, pr["pi_lo"], "k--", lw=0.8, label="95% prediction interval")
    ax.plot(xs, pr["pi_hi"], "k--", lw=0.8)
    if one_to_one:
        ax.plot(xs, xs, color="#e07b7b", lw=1, ls=":", label="1:1 line")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=10)
    ax.legend(frameon=False, fontsize=8)


if "sfl_on_cfl" in fits:
    # 5 Dec 2026 review: (a) shows the conversion actually used everywhere, SFL = a + b·CFL (CFL on x, SFL on y);
    # (b) CFL − SFL grows with length (proportional bias), so the limits of agreement follow a regression on the
    # mean length (Bland & Altman 1999) instead of two constant lines.
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    band_plot(axes[0], d["cfl"].values, d["sfl"].values, fits["sfl_on_cfl"],
              "Curved fork length, CFL (cm)", "Straight fork length, SFL (cm)",
              f"(a) Conversion used: SFL = {fits['sfl_on_cfl']['a']:.3f} + {fits['sfl_on_cfl']['b']:.4f}·CFL", one_to_one=True)
    axes[0].text(0.98, 0.03, f"fitted on CFL {d['cfl'].min():.0f}–{d['cfl'].max():.0f} cm;\nlarger observer fish are extrapolated",
                 transform=axes[0].transAxes, ha="right", va="bottom", fontsize=7.5, color="#52514e")
    mean_len = ((d["cfl"] + d["sfl"]) / 2).values
    diff = (d["cfl"] - d["sfl"]).values
    axes[1].scatter(mean_len, diff, s=14, alpha=0.6, color="#7fa7d9", edgecolor="none")
    b1_, b0_ = np.polyfit(mean_len, diff, 1)                       # bias line: difference on mean length
    res_sd = np.std(diff - (b0_ + b1_ * mean_len), ddof=2)
    xs_ = np.linspace(mean_len.min(), mean_len.max(), 100)
    axes[1].plot(xs_, b0_ + b1_ * xs_, color="black", lw=1.2, label=f"bias = {b0_:.2f} + {b1_:.4f}·mean")
    axes[1].plot(xs_, b0_ + b1_ * xs_ - 1.96 * res_sd, "k--", lw=0.9, label="95% limits of agreement (regression-based)")
    axes[1].plot(xs_, b0_ + b1_ * xs_ + 1.96 * res_sd, "k--", lw=0.9)
    axes[1].set_xlabel("Mean of SFL and CFL (cm)")
    axes[1].set_ylabel("CFL − SFL (cm)")
    axes[1].set_title(f"(b) Bland–Altman: CFL − SFL rises from {b0_ + b1_ * xs_[0]:.1f} to {b0_ + b1_ * xs_[-1]:.1f} cm "
                      f"(limits ± {1.96 * res_sd:.2f} cm)", fontsize=9.5)
    axes[1].legend(frameon=False, fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(cfg.FIG_DIR, "L02_F01_SFL_CFL.png"), dpi=300)
    plt.close(fig)

panels = [v for v in ["girth", "height"] if v in fits]
if panels:
    fig, axes = plt.subplots(1, len(panels), figsize=(5.5 * len(panels), 4.5), squeeze=False)
    for ax, var in zip(axes[0], panels):
        g = df[["sfl", var]].dropna()
        g = g[~df.loc[g.index, f"flag_{var}_ratio"].astype(bool)]
        band_plot(ax, g["sfl"].values, g[var].values, fits[var], "Straight fork length, SFL (cm)",
                  f"{var.capitalize()} (cm)", f"{var.capitalize()} vs SFL")
    fig.tight_layout()
    fig.savefig(os.path.join(cfg.FIG_DIR, "L02_F02_girth_height.png"), dpi=300)
    plt.close(fig)

rd = df[["year_month", "girth_ratio", "height_ratio"]].dropna(subset=["year_month"])
if rd[["girth_ratio", "height_ratio"]].notna().any().any():
    months = sorted(rd["year_month"].unique())
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for ax, var, lab in [(axes[0], "girth_ratio", "Girth / SFL"), (axes[1], "height_ratio", "Height / SFL")]:
        data = [rd.loc[rd["year_month"] == m, var].dropna().values for m in months]
        ax.boxplot(data)
        ax.set_xticks(range(1, len(months) + 1))
        ax.set_xticklabels(months, rotation=45, ha="right")
        ax.set_ylabel(lab)
        ax.set_title(f"{lab} by month", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(cfg.FIG_DIR, "L02_F03_body_shape_by_month.png"), dpi=300)
    plt.close(fig)

print(pd.DataFrame(key).to_string(index=False))
print("L02 done.")
