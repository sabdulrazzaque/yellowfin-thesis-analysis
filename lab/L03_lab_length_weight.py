"""
L03_lab_length_weight.py  —  Individual-fish length–weight relationship and condition
====================================================================================
Thesis: Chapter 3 section 3.6.7 (length–weight and condition); Chapter 4 lab section.
Unlike the observer data (section 3.6.4, rounded catch weights), every lab fish was
weighed individually, so this is the biological length–weight relationship (LWR).

What it does
------------
1. W = a·L^b fitted as log10 W = log10 a + b·log10 L (W kg, L = SFL cm), OLS.
   Outlier rule: fish with |externally studentised residual| > 3 removed, then refit
   (Froese 2006).  95% CIs of a and b, r², t-test of b = 3 (isometry), Theil–Sen
   robust slope with 95% CI as a check.
2. Same fit with CFL (for completeness) and by sex (F, M) and by season / quarter
   (groups with >= MIN_N_GROUP fish).
3. ANCOVA (log W ~ log L × group): homogeneity of slopes, then adjusted intercepts,
   for sex and for season, with partial eta².
4. Condition: Fulton K = 100·W(g)/L³ (cm) and relative condition Kn = W / (a·L^b)
   using the pooled lab LWR (Le Cren 1951).  Compared by month, season and sex
   (Kruskal–Wallis + Dunn with Bonferroni, Mann–Whitney; effect sizes).

Valid only for the SFL range of the lab fish.  Outputs: L03_lab_length_weight.xlsx,
L03_lab_condition_per_fish.csv, Figures/L03_F01..F04.
Run:  %run L03_lab_length_weight.py
"""
import importlib
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import lab_config
import lab_tools
importlib.reload(lab_config)
importlib.reload(lab_tools)
cfg, T = lab_config, lab_tools

T.ensure_dirs(cfg)
print("L03 — length–weight relationship and condition")
df = T.load_clean(cfg)
Lc = cfg.LENGTH_FOR_LWR
d = df[df[Lc].notna() & df["tw"].notna()].copy()
print(f"  fish with {Lc.upper()} and weight: {len(d)}")
if len(d) < 5:
    raise ValueError("Fewer than 5 fish with length and weight — cannot fit the LWR.")

rows, key = [], []

# --- 1. pooled fit -------------------------------------------------------------------
fit = T.lwr_fit(d[Lc], d["tw"], cfg.OUTLIER_STUDENT_RESID)
rows.append(T.lwr_row(f"All fish ({Lc.upper()})", fit))
d["lwr_used"] = fit["mask"]
outliers = d.loc[~d["lwr_used"], ["row_in_file", "sample_id", "date", Lc, "tw", "weight_ratio_ref"]]

if d["cfl"].notna().sum() >= 5:
    dc = d[d["cfl"].notna()]
    rows.append(T.lwr_row("All fish (CFL)", T.lwr_fit(dc["cfl"], dc["tw"], cfg.OUTLIER_STUDENT_RESID)))

# --- 2. by sex / season / quarter -------------------------------------------------------
sub_fits = {}
for col, label in [("sex_code", "Sex"), ("season", "Season"), ("quarter_from_date", "Quarter")]:
    for lv, g in d.groupby(col):
        if col == "sex_code" and lv not in ("F", "M"):
            continue
        if len(g) >= cfg.MIN_N_GROUP:
            f = T.lwr_fit(g[Lc], g["tw"], cfg.OUTLIER_STUDENT_RESID)
            rows.append(T.lwr_row(f"{label}: {lv}", f))
            sub_fits[(col, lv)] = f
lwr_tab = pd.DataFrame(rows)

# --- 3. ANCOVA -------------------------------------------------------------------------------
anc = []
du = d[d["lwr_used"]]
for col, label in [("sex_code", "Sex (F vs M)"), ("season", "Season")]:
    g = du[du[col].notna()]
    if col == "sex_code":
        g = g[g[col].isin(["F", "M"])]
    cnt = g[col].value_counts()
    g = g[g[col].isin(cnt[cnt >= cfg.MIN_N_GROUP].index)]
    if g[col].nunique() >= 2:
        a = T.ancova(np.log10(g[Lc]), np.log10(g["tw"]), g[col].values)
        a.insert(0, "Factor", label)
        a.insert(1, "n", len(g))
        anc.append(a)
anc_tab = pd.concat(anc) if anc else pd.DataFrame([{"Factor": "none", "Test": "fewer than 2 groups with enough fish"}])

# --- 4. condition ------------------------------------------------------------------------------
d["fulton_K"] = 100 * (d["tw"] * 1000) / d[Lc] ** 3
d["Kn"] = d["tw"] / (fit["a_arith"] * d[Lc] ** fit["b"])
d.loc[~d["lwr_used"], ["Kn"]] = np.nan          # outliers excluded from condition too
d.loc[~d["lwr_used"], ["fulton_K"]] = np.nan
cond_desc, cond_tests, dunn_all = [], [], []
for var, name in [("fulton_K", "Fulton K"), ("Kn", "Relative condition Kn")]:
    for col, label in [("year_month", "month"), ("season", "season"), ("sex_code", "sex")]:
        s = d[[var, col]].dropna()
        if col == "sex_code":
            s = s[s[col].isin(["F", "M"])]
        if len(s) == 0:
            continue
        desc = s.groupby(col)[var].agg(["size", "mean", "std", "median"]).reset_index()
        desc.insert(0, "Index", name)
        desc.insert(1, "By", label)
        cond_desc.append(desc.rename(columns={col: "Group"}))
        if col == "sex_code":
            m = T.mann_whitney(s.loc[s[col] == "F", var], s.loc[s[col] == "M", var])
            cond_tests.append({"Index": name, "By": label, "Test": "Mann–Whitney (F vs M)",
                               "Statistic": m["U"], "p": m["p"], "Effect size": m["effect_r"],
                               "Effect measure": "r", "n": m["n_1"] + m["n_2"]})
        else:
            kw, dunn = T.kruskal_dunn(s[var], s[col], cfg.MIN_N_GROUP)
            cond_tests.append({"Index": name, "By": label, "Test": "Kruskal–Wallis",
                               "Statistic": kw["H"], "p": kw["p"], "Effect size": kw["epsilon2"],
                               "Effect measure": "epsilon²", "n": kw["n"], "Note": kw["note"]})
            if len(dunn):
                dunn.insert(0, "Index", name)
                dunn.insert(1, "By", label)
                dunn_all.append(dunn)
cond_desc = pd.concat(cond_desc) if cond_desc else pd.DataFrame()
cond_tests = pd.DataFrame(cond_tests)

kn = d["Kn"].dropna()

# --- KEY --------------------------------------------------------------------------------------
r0 = rows[0]
key += [
    T.key_row("LWR fish used / outliers removed", f"{fit['n_used']} / {fit['n_removed']}",
              f"|studentised residual| > {cfg.OUTLIER_STUDENT_RESID}"),
    T.key_row("LWR length range (SFL cm)", f"{fit['L_min']:.1f}–{fit['L_max']:.1f}",
              "relationship valid only in this range"),
    T.key_row("LWR a (kg, cm)", f"{fit['a_arith']:.3e}"),
    T.key_row("LWR b (95% CI)", f"{fit['b']:.3f} ({fit['b_lo']:.3f}–{fit['b_hi']:.3f})", f"r² {fit['r2']:.3f}"),
    T.key_row("b vs 3", f"t = {fit['t_b3']:.2f}, p = {T.fmt_p(fit['p_b3'])}", r0["Growth type"]),
    T.key_row("Theil–Sen b (95% CI)", f"{fit['ts_b']:.3f} ({fit['ts_b_lo']:.3f}–{fit['ts_b_hi']:.3f})"),
    T.key_row("Mean Fulton K", round(d["fulton_K"].mean(), 3), "100·W(g)/L³"),
    T.key_row("Mean Kn", round(kn.mean(), 3), "≈ 1 by construction"),
]
for (col, lv), f in sub_fits.items():
    if col == "sex_code":
        key.append(T.key_row(f"LWR b, sex {lv}", f"{f['b']:.3f} ({f['b_lo']:.3f}–{f['b_hi']:.3f})", f"n {f['n_used']}"))
for _, r in (anc_tab.iterrows() if "p" in anc_tab else []):
    key.append(T.key_row(f"ANCOVA {r['Factor']}: {r['Test']}",
                         f"F = {r['F']:.2f}, p = {T.fmt_p(r['p'])}", f"partial η² {r['partial_eta2']:.3f}"))
for _, r in cond_tests.iterrows():
    key.append(T.key_row(f"{r['Index']} by {r['By']}", f"p = {T.fmt_p(r['p'])}",
                         f"{r['Effect measure']} {r['Effect size']:.3f}" if pd.notna(r["Effect size"]) else ""))

# months / seasons with highest and lowest mean condition (for the Chapter 4 text)
for var, name in [("Kn", "Kn"), ("fulton_K", "Fulton K")]:
    for col, label in [("year_month", "month"), ("season", "season")]:
        g = d[[var, col]].dropna().groupby(col)[var].agg(["mean", "size"])
        g = g[g["size"] >= cfg.MIN_N_GROUP]
        if len(g) >= 2:
            hi, lo = g["mean"].idxmax(), g["mean"].idxmin()
            key.append(T.key_row(f"{name}: highest / lowest {label}",
                                 f"{hi} ({g.loc[hi, 'mean']:.3f}) / {lo} ({g.loc[lo, 'mean']:.3f})",
                                 f"mean {name}; {label}s with n >= {cfg.MIN_N_GROUP}"))

T.save_excel({"KEY": pd.DataFrame(key), "LWR": lwr_tab, "ANCOVA": anc_tab, "LWR_outliers": outliers,
              "Condition_by_group": cond_desc, "Condition_tests": cond_tests,
              "Dunn_condition": pd.concat(dunn_all) if dunn_all else None},
             os.path.join(cfg.TAB_DIR, "L03_lab_length_weight.xlsx"))
d[["row_in_file", "sample_id", "date", "year_month", "season", "sex_code", Lc, "tw",
   "lwr_used", "fulton_K", "Kn"]].to_csv(os.path.join(cfg.DATA_DIR, "L03_lab_condition_per_fish.csv"), index=False)

# --- figures ------------------------------------------------------------------------------------
Ls = np.linspace(fit["L_min"], fit["L_max"], 100)
pr = T.ols_predict(fit, np.log10(Ls))
fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
ax = axes[0]
ax.scatter(d.loc[d["lwr_used"], Lc], d.loc[d["lwr_used"], "tw"], s=14, alpha=0.6, color="#4f81bd",
           edgecolor="none", label=f"Fish used (n {fit['n_used']})")
if (~d["lwr_used"]).any():
    ax.scatter(d.loc[~d["lwr_used"], Lc], d.loc[~d["lwr_used"], "tw"], s=22, marker="x", color="#c0504d",
               label=f"Outliers removed (n {fit['n_removed']})")
ax.plot(Ls, 10 ** pr["fit"], "k-", label=f"W = {fit['a_arith']:.2e}·L^{fit['b']:.3f}")
ax.fill_between(Ls, 10 ** pr["pi_lo"], 10 ** pr["pi_hi"], color="grey", alpha=0.25, label="95% prediction interval")
ax.set_xlabel("Straight fork length, SFL (cm)")
ax.set_ylabel("Total weight (kg)")
ax.set_title("Length–weight relationship, lab yellowfin", fontsize=10)
ax.legend(frameon=False, fontsize=8)
ax = axes[1]
ax.scatter(np.log10(d.loc[d["lwr_used"], Lc]), np.log10(d.loc[d["lwr_used"], "tw"]), s=14, alpha=0.6,
           color="#4f81bd", edgecolor="none")
ax.plot(np.log10(Ls), pr["fit"], "k-")
ax.fill_between(np.log10(Ls), pr["ci_lo"], pr["ci_hi"], color="grey", alpha=0.35)
ax.set_xlabel("log10 SFL")
ax.set_ylabel("log10 W")
ax.set_title(f"log–log fit: b = {fit['b']:.3f} ({fit['b_lo']:.3f}–{fit['b_hi']:.3f}), r² = {fit['r2']:.3f}", fontsize=10)
fig.tight_layout()
fig.savefig(os.path.join(cfg.FIG_DIR, "L03_F01_LWR.png"), dpi=300)
plt.close(fig)

sx = [(lv, f) for (col, lv), f in sub_fits.items() if col == "sex_code"]
if sx:
    fig, ax = plt.subplots(figsize=(6, 4.5))
    colors = {"F": "#c0504d", "M": "#4f81bd"}
    for lv, f in sx:
        g = d[(d["sex_code"] == lv) & d["lwr_used"]]
        ax.scatter(g[Lc], g["tw"], s=12, alpha=0.5, color=colors[lv], edgecolor="none")
        xs = np.linspace(f["L_min"], f["L_max"], 50)
        ax.plot(xs, f["a_arith"] * xs ** f["b"], color=colors[lv], label=f"{lv}: b = {f['b']:.3f} (n {f['n_used']})")
    ax.set_xlabel("SFL (cm)")
    ax.set_ylabel("Total weight (kg)")
    ax.set_title("Length–weight relationship by sex", fontsize=10)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(cfg.FIG_DIR, "L03_F02_LWR_by_sex.png"), dpi=300)
    plt.close(fig)

for var, fname, lab in [("Kn", "L03_F03_Kn_by_month.png", "Relative condition Kn"),
                        ("fulton_K", "L03_F04_FultonK_by_month.png", "Fulton K")]:
    s = d[[var, "year_month"]].dropna()
    if len(s):
        months = sorted(s["year_month"].unique())
        fig, ax = plt.subplots(figsize=(8, 4))
        ax.boxplot([s.loc[s["year_month"] == m, var].values for m in months])
        ax.set_xticks(range(1, len(months) + 1))
        ax.set_xticklabels(months, rotation=45, ha="right")
        if var == "Kn":
            ax.axhline(1, color="grey", ls="--", lw=1)
        ax.set_ylabel(lab)
        ax.set_title(f"{lab} by month (lab yellowfin)", fontsize=10)
        fig.tight_layout()
        fig.savefig(os.path.join(cfg.FIG_DIR, fname), dpi=300)
        plt.close(fig)

print(pd.DataFrame(key).to_string(index=False))
print("L03 done.")
