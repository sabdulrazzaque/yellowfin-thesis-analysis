"""
L06_lab_summary.py  —  Lab_summary.xlsx and a combined Chapter 4 figure
=======================================================================
Thesis: Chapter 4 lab section (tables and figures), Chapter 3 section 3.6.7.

What it does
------------
0. Outputs: output_lab/Tables (all Excel tables), output_lab/Figures (all graphs), output_lab/Data (data files).
1. Collects the KEY sheet of every lab workbook (L01–L05) into Lab_summary.xlsx:
   Data_quality (L01), Key_results (L02–L05), Output_guide (every file written,
   what it holds and which thesis section uses it), Settings (lab_config values).
2. Draws L06_F01_lab_overview.png: SFL–CFL, length–weight with published curves,
   Kn by month, sex ratio by month — a four-panel figure for Chapter 4.
3. Writes Lab_thesis_tables.xlsx: the Chapter 4 laboratory tables, numbered and rounded,
   ready to copy into Word (sheet Index = table titles and thesis sections; sheet Figures =
   every figure file with a suggested caption).

Run after L01–L05:  %run L06_lab_summary.py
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
print("L06 — lab summary")

books = [("Tables/L01_lab_QC.xlsx", "L01 cleaning and QC"),
         ("Tables/L02_lab_morphometrics.xlsx", "L02 morphometrics"),
         ("Tables/L03_lab_length_weight.xlsx", "L03 length–weight and condition"),
         ("Tables/L04_lab_reproduction.xlsx", "L04 reproduction"),
         ("Tables/L05_lab_vs_observer.xlsx", "L05 comparison with published and observer")]
parts, missing = [], []
for f, label in books:
    p = os.path.join(cfg.OUT_DIR, f)          # f already starts with "Tables/"
    if os.path.exists(p):
        k = pd.read_excel(p, sheet_name="KEY", engine="openpyxl")
        k.insert(0, "Script", label)
        parts.append(k)
    else:
        missing.append(f)
if missing:
    print(f"  not found (run these scripts first): {missing}")
allkey = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
dq = allkey[allkey["Script"].str.startswith("L01")] if len(allkey) else allkey
kr = allkey[~allkey["Script"].str.startswith("L01")] if len(allkey) else allkey

guide = pd.DataFrame([
    ("Data/L01_lab_clean.csv", "Cleaned yellowfin lab table (one row per fish, flags, season, GSI)", "input for L02–L06"),
    ("Tables/L01_lab_QC.xlsx", "Column inventory, species, range/soft checks, duplicates, digit preference, daily totals, sex/maturity coding, gonad checks, missing values, samples per month/season/recorder", "3.6.7 data processing; 4.x data quality"),
    ("Tables/L02_lab_morphometrics.xlsx", "SFL–CFL regressions both ways, mean difference, Bland–Altman, girth and height vs SFL, body-shape ratios by month/sex", "3.6.7; 4.x morphometrics; conversion for L05"),
    ("Tables/L03_lab_length_weight.xlsx", "LWR (OLS + outlier rule, Theil–Sen, b vs 3) pooled, CFL, by sex/season/quarter; ANCOVA; Fulton K and Kn by month/season/sex", "3.6.7; 4.x length–weight and condition"),
    ("Data/L03_lab_condition_per_fish.csv", "Fulton K and Kn for each fish", "appendix / checking"),
    ("Tables/L04_lab_reproduction.xlsx", "Sex ratio (overall, month, season, length class), maturity stages, GSI and gonad length index, L50 (if possible) with Zudaire et al. 2013", "3.6.7; 4.x reproduction; Ch 5 L50 discussion"),
    ("Tables/L05_lab_vs_observer.xlsx", "Lab LWR vs published LWRs and observer b; observer recorded ÷ predicted weight re-computed with the lab LWR", "4.x; Ch 5 discussion of observer weights (3.6.4)"),
    ("Figures/L01_F01, L01_F02", "Samples per month by sex; SFL range by month", "4.x data description"),
    ("Figures/L02_F01–F03", "SFL vs CFL with Bland–Altman; girth and height vs SFL; body-shape ratios by month", "4.x morphometrics"),
    ("Figures/L03_F01–F04", "LWR (arithmetic and log–log); LWR by sex; Kn and Fulton K by month", "4.x length–weight and condition"),
    ("Figures/L04_F01–F05", "Sex ratio by month; maturity by month; GSI and gonad length index by month/sex; maturity ogive (if fitted)", "4.x reproduction"),
    ("Figures/L05_F01–F03", "Lab vs published LWR curves; b comparison; observer weight ratios", "4.x and Ch 5"),
    ("Figures/L06_F01_lab_overview.png", "Four-panel overview for Chapter 4", "4.x"),
    ("Tables/Lab_thesis_tables.xlsx", "Numbered, rounded Chapter 4 laboratory tables + figure list with captions", "Chapter 4 (copy into Word)"),
], columns=["File", "Contents", "Thesis use"])

settings = pd.DataFrame([
    ("Length used for LWR", cfg.LENGTH_FOR_LWR.upper()),
    ("Outlier rule", f"|externally studentised residual| > {cfg.OUTLIER_STUDENT_RESID}"),
    ("Mature", f"macroscopic stage ≥ {cfg.MATURE_MIN_STAGE}"),
    ("Maturity scale", "; ".join(cfg.MATURITY_LABELS.values())),
    ("Gonad weight treated as not measured below (g)", cfg.GONAD_W_MIN_VALID_G),
    ("Minimum n per group", cfg.MIN_N_GROUP),
    ("Minimum mature and immature fish for L50", cfg.MIN_MATURE_FOR_L50),
    ("Alpha", cfg.ALPHA), ("Multiple comparisons", "Bonferroni"),
    ("Seasons", "NE monsoon Dec–Feb; spring inter-monsoon Mar–May; SW monsoon Jun–Sep; autumn inter-monsoon Oct–Nov"),
    ("Reference LWR for QC", cfg.REF_LWR),
    ("Hard range limits", "; ".join(f"{cfg.COLS[k]} {v[0]}–{v[1]}" for k, v in cfg.RANGE.items())),
], columns=["Setting", "Value"])

T.save_excel({"Data_quality": dq, "Key_results": kr, "Output_guide": guide, "Settings": settings},
             os.path.join(cfg.TAB_DIR, "Lab_summary.xlsx"))

# --- overview figure ------------------------------------------------------------------------
df = T.load_clean(cfg)
fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))

ax = axes[0, 0]
d = df[["sfl", "cfl"]].dropna()
if len(d) >= 3:
    f = T.ols(d["sfl"], d["cfl"])
    ax.scatter(d["sfl"], d["cfl"], s=10, alpha=0.6, color="#4f81bd", edgecolor="none")
    xs = np.linspace(d["sfl"].min(), d["sfl"].max(), 50)
    ax.plot(xs, f["a"] + f["b"] * xs, "k-", label=f"CFL = {f['a']:.2f} + {f['b']:.3f}·SFL")
    ax.plot(xs, xs, ":", color="#c0504d", label="1:1")
    ax.legend(frameon=False, fontsize=8)
ax.set_xlabel("SFL (cm)")
ax.set_ylabel("CFL (cm)")
ax.set_title("(a) Curved vs straight fork length", fontsize=10)

ax = axes[0, 1]
d = df[df["sfl"].notna() & df["tw"].notna()]
if len(d) >= 5:
    fit = T.lwr_fit(d["sfl"], d["tw"], cfg.OUTLIER_STUDENT_RESID)
    du = d[fit["mask"]]
    ax.scatter(du["sfl"], du["tw"], s=10, alpha=0.6, color="#4f81bd", edgecolor="none")
    xs = np.linspace(fit["L_min"], fit["L_max"], 100)
    ax.plot(xs, fit["a_arith"] * xs ** fit["b"], color="#1f3b73", lw=2, label=f"Lab, b = {fit['b']:.3f}")
    for (name, a, b, *_), ls in zip(cfg.LIT_LWR, ["-", "-.", ":"]):
        ax.plot(xs, a * xs ** b, color="grey", ls=ls, lw=1, label=f"{name}, b = {b}")
    ax.legend(frameon=False, fontsize=7)
ax.set_xlabel("SFL (cm)")
ax.set_ylabel("Weight (kg)")
ax.set_title("(b) Length–weight relationship", fontsize=10)

ax = axes[1, 0]
cp = os.path.join(cfg.DATA_DIR, "L03_lab_condition_per_fish.csv")
if os.path.exists(cp):
    c = pd.read_csv(cp).dropna(subset=["Kn", "year_month"])
    months = sorted(c["year_month"].unique())
    if months:
        ax.boxplot([c.loc[c["year_month"] == m, "Kn"].values for m in months])
        ax.set_xticks(range(1, len(months) + 1))
        ax.set_xticklabels(months, rotation=45, ha="right", fontsize=8)
        ax.axhline(1, color="grey", ls="--", lw=1)
ax.set_ylabel("Kn")
ax.set_title("(c) Relative condition by month", fontsize=10)

ax = axes[1, 1]
s = df[df["sex_code"].isin(["F", "M"])]
if len(s):
    t = pd.crosstab(s["year_month"], s["sex_code"])
    for c_ in ["F", "M"]:
        if c_ not in t:
            t[c_] = 0
    p = 100 * t["F"] / (t["F"] + t["M"])
    ax.bar(p.index, p.values, color="#c0504d")
    ax.axhline(50, color="black", ls="--", lw=1)
    plt.setp(ax.get_xticklabels(), rotation=45, ha="right", fontsize=8)
    ax.set_ylim(0, 100)
ax.set_ylabel("Females (%)")
ax.set_title("(d) Sex ratio by month", fontsize=10)

fig.suptitle("Laboratory sample of yellowfin tuna, Karachi Fish Harbour", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(cfg.FIG_DIR, "L06_F01_lab_overview.png"), dpi=300)
plt.close(fig)
print(f"  saved {os.path.join(cfg.FIG_DIR, 'L06_F01_lab_overview.png')}")
if len(allkey):
    print(allkey.to_string(index=False))
print("L06 done.")


# =============================================================================================
# Lab_thesis_tables.xlsx — numbered Chapter 4 tables (rounded) + figure list with captions
# =============================================================================================
def book(name):
    p = os.path.join(cfg.TAB_DIR, name)
    if not os.path.exists(p):
        return {}
    return pd.read_excel(p, sheet_name=None, engine="openpyxl")


def r(x, d=3):
    try:
        return round(float(x), d)
    except (TypeError, ValueError):
        return x


def p_txt(p):
    return T.fmt_p(p) if pd.notna(p) else "NA"


def ci(est, lo, hi, d=3):
    if pd.isna(est):
        return ""
    if pd.isna(lo) or pd.isna(hi):
        return f"{est:.{d}f}"
    return f"{est:.{d}f} ({lo:.{d}f}–{hi:.{d}f})"


B1, B2, B3, B4, B5 = (book(f) for f in ["L01_lab_QC.xlsx", "L02_lab_morphometrics.xlsx",
                                         "L03_lab_length_weight.xlsx", "L04_lab_reproduction.xlsx",
                                         "L05_lab_vs_observer.xlsx"])
tables, index = {}, []


def add(code, title, section, frame, note=""):
    if frame is None or len(frame) == 0:
        return
    tables[code] = frame
    index.append({"Table": code, "Title": title, "Thesis section": section, "Note": note})


try:   # L1 samples by month
    pm = B1["Per_month"].copy()
    t = pd.DataFrame({"Month": pm["year_month"], "Fish (n)": pm["n_fish"], "Sampling days": pm["n_days"],
                      "SFL min (cm)": pm["SFL_min"].round(1), "SFL median (cm)": pm["SFL_median"].round(1),
                      "SFL max (cm)": pm["SFL_max"].round(1), "Females": pm["n_F"], "Males": pm["n_M"],
                      "Sex not determined": pm["n_U"]})
    tot = {"Month": "Total", "Fish (n)": t["Fish (n)"].sum(), "Sampling days": t["Sampling days"].sum(),
           "SFL min (cm)": t["SFL min (cm)"].min(), "SFL median (cm)": round(df["sfl"].median(), 1),
           "SFL max (cm)": t["SFL max (cm)"].max(), "Females": t["Females"].sum(), "Males": t["Males"].sum(),
           "Sex not determined": t["Sex not determined"].sum()}
    t = pd.concat([t, pd.DataFrame([tot])], ignore_index=True)
    add("Table L1", "Yellowfin tuna sampled in the laboratory by month, Karachi Fish Harbour", "4 (lab: sample description)", t,
        "Sampling targeted the smallest landed fish; not a length-frequency sample.")
except KeyError:
    pass

try:   # L2 morphometric regressions
    rg = B2["Regressions"]
    rows = []
    for _, x in rg.iterrows():
        xn = [c for c in rg.columns if c.endswith("_min")]
        xm = [c for c in rg.columns if c.endswith("_max")]
        rng = ""
        for a_, b_ in zip(xn, xm):
            if pd.notna(x.get(a_)):
                rng = f"{x[a_]:.1f}–{x[b_]:.1f}"
        rows.append({"Relationship": x["Relationship"], "Equation": x["Equation"], "n": int(x["n"]),
                     "a (95% CI)": ci(x["a"], x["a_95lo"], x["a_95hi"], 3),
                     "b (95% CI)": ci(x["b"], x["b_95lo"], x["b_95hi"], 4),
                     "r²": r(x["r2"], 3), "Residual SD (cm)": r(x["residual_SD"], 2), "x range (cm)": rng})
    add("Table L2", "Morphometric relationships of yellowfin tuna (laboratory samples)", "3.6.4 / 4 (lab)", pd.DataFrame(rows))
except KeyError:
    pass

try:   # L3 CFL − SFL
    d2 = B2["CFL_minus_SFL"].copy()
    d2["Value"] = d2["Value"].apply(lambda v: r(v, 3))
    add("Table L3", "Difference between curved and straight fork length (CFL − SFL)", "3.6.4 / 4 (lab)", d2)
except KeyError:
    pass

try:   # L4 LWR
    lw = B3["LWR"]
    t = pd.DataFrame({"Group": lw["Group"], "n": lw["n_used"], "Outliers removed": lw["n_outliers_removed"],
                      "Length range (cm)": lw["L_min_cm"].round(1).astype(str) + "–" + lw["L_max_cm"].round(1).astype(str),
                      "a (kg, cm)": lw["a_kg"].map(lambda v: f"{v:.3e}"),
                      "b (95% CI)": [ci(a, b, c, 3) for a, b, c in zip(lw["b"], lw["b_95lo"], lw["b_95hi"])],
                      "r²": lw["r2"].round(3), "t (b = 3)": lw["t_(b=3)"].round(2),
                      "p (b = 3)": lw["p_(b=3)"].map(p_txt), "Growth": lw["Growth type"],
                      "Theil–Sen b (95% CI)": [ci(a, b, c, 3) for a, b, c in zip(lw["TheilSen_b"], lw["TheilSen_b_95lo"], lw["TheilSen_b_95hi"])]})
    add("Table L4", "Length–weight relationships W = aL^b of yellowfin tuna (laboratory samples)", "3.6.4 / 4 (lab); H₀₄", t,
        "SFL = straight fork length (primary, comparable with literature); CFL row = curved fork length.")
except KeyError:
    pass

try:   # L5 ANCOVA
    an = B3["ANCOVA"].copy()
    if "F" in an:
        an = pd.DataFrame({"Factor": an["Factor"], "n": an["n"], "Test": an["Test"], "F": an["F"].round(2),
                           "df": an["df1"].astype(int).astype(str) + ", " + an["df2"].astype(int).astype(str),
                           "p": an["p"].map(p_txt), "Partial η²": an["partial_eta2"].round(3)})
        add("Table L5", "ANCOVA of log weight on log length by sex and season", "3.6.4 / 4 (lab)", an)
except KeyError:
    pass

try:   # L6 condition by month
    cb = B3["Condition_by_group"]
    cm = cb[cb["By"] == "month"]
    k = cm[cm["Index"] == "Fulton K"].set_index("Group")
    kn = cm[cm["Index"] == "Relative condition Kn"].set_index("Group")
    k = k.sort_index()
    t = pd.DataFrame({"Month": k.index, "n": k["size"].values,
                      "Fulton K mean ± SD": [f"{a:.3f} ± {b:.3f}" for a, b in zip(k["mean"], k["std"])],
                      "Kn mean ± SD": [f"{kn.loc[m, 'mean']:.3f} ± {kn.loc[m, 'std']:.3f}" if m in kn.index else "" for m in k.index]})
    ct = B3["Condition_tests"]
    note = "; ".join(f"{a} by {b}: {c} p = {p_txt(d)}, {e} = {f:.3f}" for a, b, c, d, e, f in
                     zip(ct["Index"], ct["By"], ct["Test"], ct["p"], ct["Effect measure"], ct["Effect size"]) if pd.notna(f))
    add("Table L6", "Condition of yellowfin tuna by month (Fulton K and relative condition Kn)", "3.6.4 / 4 (lab)", t, note)
except KeyError:
    pass

try:   # L7 sex ratio
    sr = B4["Sex_ratio"]
    t = pd.DataFrame({"Group": sr["Group"], "Females": sr["n_F"], "Males": sr["n_M"],
                      "F:M": sr["F:M"].map(lambda v: f"{v:.2f}:1" if pd.notna(v) else ""),
                      "χ²": sr["chi2"].round(2), "p": sr["p_chi2"].map(p_txt),
                      "p (Bonferroni)": sr["p_chi2_Bonferroni"].map(p_txt), "Cohen's w": sr["cohen_w"].round(3),
                      "Note": sr["Note"].fillna("")})
    add("Table L7", "Sex ratio of yellowfin tuna: overall, by month, season and length class (χ² against 1:1)", "3.6.7 / 4 (lab)", t)
except KeyError:
    pass

try:   # L8 maturity by month
    mn = B4["Maturity_by_month_n"].set_index("year_month")
    mp = B4["Maturity_by_month_pct"].set_index("year_month")
    t = pd.DataFrame(index=mn.index)
    for c in mn.columns:
        t[c] = [f"{int(a)} ({b:.1f}%)" for a, b in zip(mn[c], mp[c])]
    t["Total"] = mn.sum(axis=1)
    t = t.reset_index().rename(columns={"year_month": "Month"})
    add("Table L8", "Macroscopic maturity stages of yellowfin tuna by month, n (%)", "3.6.7 / 4 (lab)", t,
        f"Mature = stage ≥ {cfg.MATURE_MIN_STAGE}.")
except KeyError:
    pass

try:   # L8b maturity by size class and sex
    mcs = B4["Maturity_by_class_and_sex"].rename(columns={"len_class_lbl": "SFL class (cm)"})
    add("Table L8b", "Macroscopic maturity stages of yellowfin tuna by 5-cm SFL class and sex (n) and % mature",
        "3.6.7 / 4 (lab); 3.6.6", mcs, f"Mature = stage ≥ {cfg.MATURE_MIN_STAGE} (Diaha et al., 2015).")
except KeyError:
    pass

try:   # L9 GSI by month and sex
    g = B4["GSI_GLI_by_group"]
    g = g[(g["Index"] == "GSI (%)") & (g["By"] == "month") & (g["Sex"].isin(["F", "M"]))]
    rows = []
    for m in sorted(g["Group"].unique()):
        row = {"Month": m}
        for sx, lab in [("F", "Females"), ("M", "Males")]:
            x = g[(g["Group"] == m) & (g["Sex"] == sx)]
            row[f"{lab} GSI mean ± SD (n)"] = (f"{x['mean'].iloc[0]:.3f} ± {x['std'].iloc[0]:.3f} ({int(x['size'].iloc[0])})"
                                              if len(x) else "")
        rows.append(row)
    gt = B4.get("GSI_GLI_tests", pd.DataFrame())
    note = "; ".join(f"{a} {s} by {b}: p = {p_txt(c)}, {e} = {f:.3f}" for a, s, b, c, e, f in
                     zip(gt["Index"], gt["Sex"], gt["By"], gt["p"], gt["Effect measure"], gt["Effect size"])
                     if pd.notna(f) and a == "GSI (%)") if len(gt) else ""
    add("Table L9", "Gonadosomatic index (GSI, %) of yellowfin tuna by month and sex", "3.6.7 / 4 (lab)", pd.DataFrame(rows), note)
except KeyError:
    pass

try:   # L10 L50
    l5 = B4["L50"]
    rows = []
    for _, x in l5.iterrows():
        rows.append({"Source": f"This study, {x['Group'].lower()} (macroscopic, SFL)", "n": x["n"],
                     "Mature (n)": x["n_mature"],
                     "L50 (cm)": ci(x.get("L50_cm"), x.get("L50_95lo"), x.get("L50_95hi"), 1) if "L50_cm" in x else "not fitted",
                     "Status": x["Status"]})
    for n_, v in cfg.LIT_L50:
        rows.append({"Source": n_ + " (females, histology, FL)", "L50 (cm)": v})
    add("Table L10", "Length at 50% maturity (L50): this study (indicative) and published values", "3.6.7 / 4 (lab); 3.6.6", pd.DataFrame(rows),
        "Sampling targeted small fish: the laboratory L50 is indicative only.")
except KeyError:
    pass

try:   # L11 LWR vs published
    lp = B5["Lab_vs_published"]
    cols = [c for c in ["Reference", "Region", "a_kg", "b", "Published length range", "t (lab b = published b)", "p",
                        "Published ÷ lab weight at lab Lmin", "Published ÷ lab weight at lab Lmax"] if c in lp]
    t = lp[cols].copy()
    for c in t.columns:
        if c == "p":
            t[c] = t[c].map(p_txt)
        elif c == "a_kg":
            t[c] = t[c].map(lambda v: f"{v:.3e}" if pd.notna(v) else "")
        elif t[c].dtype.kind == "f":
            t[c] = t[c].round(3)
    add("Table L11", "Laboratory length–weight relationship compared with published yellowfin relationships", "4 (lab); Ch 5", t)
except KeyError:
    pass

try:   # L12 observer cross-check
    ow = B5["Observer_weight_ratio"]
    rows = []
    for (lwr_, sub), x in ow.groupby(["LWR", "Subset"], sort=False):
        row = {"Predicted with": lwr_, "Records": sub}
        for _, y in x.iterrows():
            row[f"TN {y['TN_Count class']}"] = (f"{y['median ratio']:.3f} ({int(y['n records'])})"
                                                if pd.notna(y["median ratio"]) else "")
        rows.append(row)
    add("Table L12", "Observer recorded weight ÷ predicted weight, median (number of records), by fish per record",
        "3.5 consistency check / Ch 5", pd.DataFrame(rows),
        "Observer lengths are curved fork length (tape over the body). Main result = lab LWR on CFL, fully measured records inside the lab length range.")
except KeyError:
    pass

# figure list with suggested captions
CAPTIONS = {
    "L01_F01": "Number of yellowfin tuna sampled in the laboratory per month, by sex.",
    "L01_F02": "Straight fork length of laboratory yellowfin by month (targeted small fish; not a length-frequency sample).",
    "L02_F01": "Curved vs straight fork length (left) and Bland–Altman plot of their difference (right).",
    "L02_F02": "Girth and body height against straight fork length, with 95% confidence and prediction bands.",
    "L02_F03": "Girth/SFL and height/SFL ratios by month.",
    "L03_F01": "Length–weight relationship of laboratory yellowfin (arithmetic and log–log scales).",
    "L03_F02": "Length–weight relationships of females and males.",
    "L03_F03": "Relative condition factor (Kn) by month.",
    "L03_F04": "Fulton's condition factor (K) by month.",
    "L04_F01": "Percentage of females among sexed yellowfin by month (dashed line = 1:1).",
    "L04_F02": "Macroscopic maturity stages by month.",
    "L04_F03": "Gonadosomatic index (GSI) by month and sex.",
    "L04_F04": "Gonad length index by month and sex.",
    "L04_F05": "Maturity ogive (indicative; sampling targeted small fish) with published L50 values.",
    "L05_F01": "Laboratory length–weight relationship compared with published relationships (full and laboratory length range).",
    "L05_F02": "Length–weight exponent b: laboratory, observer and published estimates.",
    "L05_F03": "Observer recorded weight ÷ predicted weight by number of fish per record.",
    "L06_F01": "Overview of the laboratory results: (a) CFL vs SFL, (b) length–weight, (c) Kn by month, (d) sex ratio by month.",
}
figs = sorted(f for f in os.listdir(cfg.FIG_DIR) if f.lower().endswith(".png"))
fig_tab = pd.DataFrame([{"File": f, "Suggested caption": CAPTIONS.get(f[:7], "")} for f in figs])

T.save_excel({"Index": pd.DataFrame(index), **{k.replace("Table ", "T_"): v for k, v in tables.items()},
              "Figures": fig_tab},
             os.path.join(cfg.TAB_DIR, "Lab_thesis_tables.xlsx"))
print(f"  {len(tables)} thesis tables in {cfg.TAB_DIR}; {len(figs)} figures in {cfg.FIG_DIR}")
