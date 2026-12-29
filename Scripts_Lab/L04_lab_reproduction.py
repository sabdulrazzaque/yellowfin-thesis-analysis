"""
L04_lab_reproduction.py  —  Sex ratio, maturity, GSI and (if possible) L50
==========================================================================
Thesis: Chapter 3 section 3.6.7 (reproductive biology); Chapter 4 lab section;
Chapter 5 discussion of the L50 choice (observer Pmat with L50 = 101.7 cm SFL (108.2 cm CFL; Zudaire et al. 2022)
vs 75 cm SFL (79.6 cm CFL); see observer script 10).

What it does
------------
1. Sex ratio F:M overall, by month, by season and by 5-cm SFL class:
   chi-square against 1:1 (with exact binomial p and Cohen's w); month and
   length-class heterogeneity by chi-square of independence (Cramér's V).
2. Maturity stages (macroscopic) by month and by sex — counts and percentages.
3. GSI = gonad weight (g) / total weight (g) × 100 by month, season and sex
   (Kruskal–Wallis + Dunn/Bonferroni; Mann–Whitney F vs M), using only valid
   gonad weights (see L01).  Gonad length index (gonad length / SFL × 100) is
   reported the same way, as it is available for more fish.
4. L50: logistic maturity ogive (maximum likelihood, bootstrap 95% CI) for
   females and for both sexes, ONLY if there are >= MIN_MATURE_FOR_L50 mature
   and immature fish.  Sampling targeted small fish, so any lab L50 is
   indicative only; it is compared with Zudaire et al. (2013) 75 cm and 102 cm FL and Zudaire et al. (2022) 101.7 cm FL.
5. Age of each fish by cohort slicing with the same growth curves as observer script 07b (Farley et al. 2023,
   IOTC otoliths, main; Kaymaram et al. 2014 and Hashemi et al. 2020, Oman Sea), and maturity and GSI by age class. Otoliths were
   extracted and archived but not read, so these ages come from growth curves (sheets Age_by_growth_curve,
   Maturity_GSI_by_age).

Outputs: L04_lab_reproduction.xlsx, Figures/L04_F01..F06 (F06 = age and maturity by age class).
Run:  %run L04_lab_reproduction.py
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
print("L04 — sex ratio, maturity, GSI, L50")
df = T.load_clean(cfg)
w = cfg.LENGTH_CLASS_CM
df["len_class"] = (np.floor(df["sfl"] / w) * w)
df["len_class_lbl"] = df["len_class"].apply(lambda v: f"{v:.0f}–{v + w:.0f}" if pd.notna(v) else np.nan)
key = []

# --- 1. sex ratio -----------------------------------------------------------------------
sexed = df[df["sex_code"].isin(["F", "M"])]
n_u = int((df["sex_code"] == "U").sum())
over = T.sex_ratio_test((sexed["sex_code"] == "F").sum(), (sexed["sex_code"] == "M").sum())
over = {"Group": "All fish", **over}
sr_rows = [over]
for col, label in [("year_month", "Month"), ("season", "Season"), ("len_class_lbl", "SFL class (cm)")]:
    order = sorted(sexed[col].dropna().unique(), key=lambda v: (float(v.split("–")[0]) if col == "len_class_lbl" else v))
    for lv in order:
        g = sexed[sexed[col] == lv]
        r = T.sex_ratio_test((g["sex_code"] == "F").sum(), (g["sex_code"] == "M").sum())
        sr_rows.append({"Group": f"{label}: {lv}", **r})
sr = pd.DataFrame(sr_rows)
# Bonferroni within each grouping
sr["p_chi2_Bonferroni"] = sr["p_chi2"]
for label in ["Month", "Season", "SFL class (cm)"]:
    m = sr["Group"].str.startswith(label + ":")
    sr.loc[m, "p_chi2_Bonferroni"] = np.minimum(1, sr.loc[m, "p_chi2"] * m.sum())
sr["Note"] = np.where(sr["n_F"] + sr["n_M"] < cfg.MIN_N_GROUP, f"n < {cfg.MIN_N_GROUP}: interpret with care", "")

# Sex determination by length class: macroscopic sexing of small immature tuna is unreliable, so a very low share of
# undetermined fish among small fish suggests some fish were sexed by guess (caveat for the sex ratio).
sx = df.dropna(subset=["len_class_lbl"]).copy()
sx["sex_group"] = np.where(sx["sex_code"].isin(["F", "M"]), sx["sex_code"],
                           np.where(sx["sex_code"] == "U", "Undetermined", "Blank"))
sex_det = pd.crosstab(sx["len_class_lbl"], sx["sex_group"])
sex_det = sex_det.loc[sorted(sex_det.index, key=lambda v: float(v.split("–")[0]))]
for c_ in ["F", "M", "Undetermined", "Blank"]:
    if c_ not in sex_det:
        sex_det[c_] = 0
sex_det = sex_det[["F", "M", "Undetermined", "Blank"]]
sex_det["Total"] = sex_det.sum(axis=1)
sex_det["Undetermined_%"] = (100 * sex_det["Undetermined"] / sex_det["Total"]).round(1)
sex_det["F_share_of_sexed_%"] = (100 * sex_det["F"] / (sex_det["F"] + sex_det["M"]).where(lambda v: v > 0)).round(1)
key.append(T.key_row("Fish recorded as sex undetermined", f"{n_u} of {len(df)} ({100 * n_u / max(len(df), 1):.1f}%)",
                     "macroscopic sexing of small immature fish is unreliable: sex ratio may include sexing error"))

het = []
for col, label in [("year_month", "month"), ("season", "season"), ("len_class_lbl", "SFL class")]:
    tab = pd.crosstab(sexed[col], sexed["sex_code"])
    r = T.chi2_independence(tab.values)
    het.append({"Sex ratio differs by": label, **r})
het = pd.DataFrame(het)
key += [T.key_row("Fish sexed (F + M) / not determined", f"{len(sexed)} / {n_u}"),
        T.key_row("Sex ratio F:M", f"{over['F:M']:.2f}:1" if pd.notna(over["F:M"]) else "NA",
                  f"χ² = {over['chi2']:.2f}, p = {T.fmt_p(over['p_chi2'])}, w = {over['cohen_w']:.3f}"
                  if pd.notna(over["chi2"]) else "")]
for _, r in het.iterrows():
    key.append(T.key_row(f"Sex ratio by {r['Sex ratio differs by']}",
                         f"χ² = {r['chi2']:.2f}, p = {T.fmt_p(r['p'])}" if pd.notna(r["chi2"]) else "NA",
                         f"Cramér's V {r['cramers_V']:.3f}; {r['pct_expected_lt5']:.0f}% expected < 5"
                         if pd.notna(r["chi2"]) else ""))

# --- 2. maturity stages ------------------------------------------------------------------
m = df[df["mat"].notna()].copy()
m["mat_label"] = m["mat"].map(cfg.MATURITY_LABELS).fillna(m["mat"].astype(str) + " (not in scale)")
mat_month = pd.crosstab(m["year_month"], m["mat_label"])
mat_month_pct = (100 * mat_month.div(mat_month.sum(axis=1), axis=0)).round(1)
mat_sex = pd.crosstab(m["sex_code"], m["mat_label"])
mat_class = pd.crosstab(m["len_class_lbl"], m["mat_label"])
_ord = sorted(mat_class.index, key=lambda v: float(str(v).split("–")[0]))
mat_class = mat_class.loc[_ord]
# stage by 5-cm SFL class AND sex (the full picture of who is mature at what size)
ms = m[m["sex_code"].isin(["F", "M"])]
mat_class_sex = pd.crosstab(ms["len_class_lbl"], [ms["sex_code"], ms["mat_label"]])
mat_class_sex = mat_class_sex.loc[sorted(mat_class_sex.index, key=lambda v: float(str(v).split("–")[0]))]
mat_class_sex.columns = [f"{a} {b}" for a, b in mat_class_sex.columns]
for sx in ["F", "M"]:
    cols = [c for c in mat_class_sex.columns if c.startswith(sx + " ")]
    mature_cols = [c for c in cols if c.split(" ")[1].isdigit() and int(c.split(" ")[1]) >= cfg.MATURE_MIN_STAGE]
    tot = mat_class_sex[cols].sum(axis=1)
    mat_class_sex[f"{sx} % mature"] = (100 * mat_class_sex[mature_cols].sum(axis=1) / tot.where(tot > 0)).round(1)
n_mature = int((m["mature"] == 1).sum())
key += [T.key_row("Fish with maturity stage", len(m)),
        T.key_row(f"Mature (stage ≥ {cfg.MATURE_MIN_STAGE})", n_mature,
                  f"{100 * n_mature / len(m):.1f}%" if len(m) else ""),
        T.key_row("SFL of smallest mature fish (cm)",
                  m.loc[m["mature"] == 1, "sfl"].min() if n_mature else "none mature")]

# --- 3. GSI and gonad length index -----------------------------------------------------------
idx_desc, idx_tests, dunn_all = [], [], []
for var, name in [("gsi", "GSI (%)"), ("gonad_len_index", "Gonad length index (%)")]:
    for col, label in [("year_month", "month"), ("season", "season"), ("sex_code", "sex")]:
        s = df[list(dict.fromkeys([var, col, "sex_code"]))].dropna(subset=[var, col])
        if col == "sex_code":
            s = s[s[col].isin(["F", "M"])]
        if len(s) == 0:
            continue
        for sx in (["All"] + (["F", "M"] if col != "sex_code" else [])):
            ss = s if sx == "All" else s[s["sex_code"] == sx]
            if len(ss) == 0:
                continue
            desc = ss.groupby(col)[var].agg(["size", "mean", "std", "median", "min", "max"]).reset_index()
            desc.insert(0, "Index", name)
            desc.insert(1, "Sex", sx)
            desc.insert(2, "By", label)
            idx_desc.append(desc.rename(columns={col: "Group"}))
            if col == "sex_code":
                r = T.mann_whitney(ss.loc[ss[col] == "F", var], ss.loc[ss[col] == "M", var])
                idx_tests.append({"Index": name, "Sex": "F vs M", "By": label, "Test": "Mann–Whitney",
                                  "Statistic": r["U"], "p": r["p"], "Effect size": r["effect_r"],
                                  "Effect measure": "r", "n": r["n_1"] + r["n_2"]})
            else:
                kw, dunn = T.kruskal_dunn(ss[var], ss[col], cfg.MIN_N_GROUP)
                idx_tests.append({"Index": name, "Sex": sx, "By": label, "Test": "Kruskal–Wallis",
                                  "Statistic": kw["H"], "p": kw["p"], "Effect size": kw["epsilon2"],
                                  "Effect measure": "epsilon²", "n": kw["n"], "Note": kw["note"]})
                if len(dunn):
                    dunn.insert(0, "Index", name)
                    dunn.insert(1, "Sex", sx)
                    dunn.insert(2, "By", label)
                    dunn_all.append(dunn)
idx_desc = pd.concat(idx_desc) if idx_desc else pd.DataFrame()
idx_tests = pd.DataFrame(idx_tests)
n_gsi = int(df["gsi"].notna().sum())
key.append(T.key_row("Fish with valid GSI", n_gsi,
                     "" if n_gsi else "no valid gonad weights — check Gonad_Weight_g (see L01 Gonad_checks)"))
if n_gsi:
    key.append(T.key_row("Mean GSI (%)", round(df["gsi"].mean(), 3)))
for _, r in idx_tests.iterrows():
    if r["Sex"] in ("All", "F vs M"):
        key.append(T.key_row(f"{r['Index']} by {r['By']}", f"p = {T.fmt_p(r['p'])}",
                             f"{r['Effect measure']} {r['Effect size']:.3f}" if pd.notna(r["Effect size"]) else ""))

# --- 4. L50 ------------------------------------------------------------------------------------
l50_rows = []
for label, sub in [("Females", m[m["sex_code"] == "F"]), ("Both sexes", m[m["sex_code"].isin(["F", "M", "U"])])]:
    sub = sub.dropna(subset=["sfl", "mature"])
    nm, ni = int((sub["mature"] == 1).sum()), int((sub["mature"] == 0).sum())
    row = {"Group": label, "n": len(sub), "n_mature": nm, "n_immature": ni,
           "SFL_range": f"{sub['sfl'].min():.1f}–{sub['sfl'].max():.1f}" if len(sub) else ""}
    if nm >= cfg.MIN_MATURE_FOR_L50 and ni >= cfg.MIN_MATURE_FOR_L50:
        r = T.logistic_l50(sub["sfl"].values, sub["mature"].values, cfg.N_BOOT, cfg.RANDOM_SEED)
        row.update({"L50_cm": r["L50"], "L50_95lo": r.get("L50_95lo"), "L50_95hi": r.get("L50_95hi"),
                    "L25_cm": r["L25"], "L75_cm": r["L75"], "slope": r["b1"],
                    "Status": "fitted — INDICATIVE ONLY (sampling targeted small fish)"})
        if not (sub["sfl"].min() < r["L50"] < sub["sfl"].max()):
            row["Status"] += "; L50 outside sampled length range — not reliable"
        else:
            # few fish above L50 means the upper half of the ogive is not observed
            n_above = int((sub["sfl"] >= r["L50"]).sum())
            hi_ = r.get("L50_95hi")
            if n_above < 20 or (hi_ is not None and pd.notna(hi_) and hi_ > sub["sfl"].max()):
                row["Status"] += (f"; only {n_above} fish at or above L50"
                                  + (" and the upper CI is beyond the largest fish sampled" if hi_ is not None and pd.notna(hi_)
                                     and hi_ > sub["sfl"].max() else "")
                                  + " — upper ogive not observed; report as a lower bound, not an estimate")
        row["n_at_or_above_L50"] = int((sub["sfl"] >= r["L50"]).sum())
        row["_fit"] = r
    else:
        row["Status"] = (f"not fitted: needs >= {cfg.MIN_MATURE_FOR_L50} mature and immature fish "
                         f"(have {nm} mature, {ni} immature)")
    l50_rows.append(row)
l50_fits = {r["Group"]: r.pop("_fit") for r in l50_rows if "_fit" in r}
l50 = pd.DataFrame(l50_rows)
lit = pd.DataFrame([{"Reference": n, "L50_cm_FL": v, "Note": "females, histology, Indian Ocean"}
                    for n, v in cfg.LIT_L50])
lit["Used in observer analysis"] = lit["L50_cm_FL"].map({cfg.OBS_L50_SFL: "main (observer scripts 09, 10)",
                                                         cfg.OBS_L50_SENS_SFL: "sensitivity"}).fillna("")
key.append(T.key_row("L50 used in observer analysis (SFL)",
                     f"{cfg.OBS_L50_SFL:.1f} cm main; {cfg.OBS_L50_SENS_SFL:.0f} cm sensitivity",
                     "Zudaire et al. (2022) functional / Zudaire et al. (2013) physiological; lab L50 is indicative only"))
for _, r in l50.iterrows():
    key.append(T.key_row(f"L50 {r['Group']}",
                         f"{r['L50_cm']:.1f} cm ({r['L50_95lo']:.1f}–{r['L50_95hi']:.1f})"
                         if "L50_cm" in r and pd.notna(r.get("L50_cm")) else "not fitted", r["Status"]))

# --- 5. age of each fish (cohort slicing; otoliths archived, not read) ---------------------------
def _age(L, Linf, K, t0):
    t0 = t0 if t0 is not None else -10 ** (-0.3922 - 0.2752 * np.log10(Linf) - 1.038 * np.log10(K))   # Pauly 1979
    return t0 - np.log(1 - np.minimum(np.asarray(L, float), 0.995 * Linf) / Linf) / K


age_rows, age_mat = [], []
for gname, (Li_, Ki_, ti_) in cfg.AGE_GROWTH_SFL.items():
    a_ = pd.Series(_age(df["sfl"], Li_, Ki_, ti_), index=df.index)
    cls_ = pd.cut(a_, [-np.inf, 1, 2, 3, np.inf], right=False, labels=["0", "1", "2", "3+"])
    age_rows.append({"Growth curve": gname, "n": int(a_.notna().sum()), "Mean age (yr)": a_.mean(),
                     "Min age": a_.min(), "Max age": a_.max(),
                     **{f"% age {c}": 100 * (cls_ == c).mean() for c in ["0", "1", "2", "3+"]}})
    mm_ = m.assign(age_class=cls_.reindex(m.index))
    t_ = mm_.groupby("age_class", observed=False).agg(n=("mature", "size"), mature=("mature", "sum"))
    t_["% mature"] = 100 * t_["mature"] / t_["n"].where(t_["n"] > 0)
    if "gsi" in df:
        t_["mean GSI (%)"] = df.assign(age_class=cls_).groupby("age_class", observed=False)["gsi"].mean()
    age_mat.append(t_.reset_index().assign(**{"Growth curve": gname}))
    if gname == cfg.AGE_GROWTH_MAIN:
        df["age_main"] = a_
age_tab = pd.DataFrame(age_rows)
age_mat = pd.concat(age_mat, ignore_index=True)
r0 = age_tab[age_tab["Growth curve"] == cfg.AGE_GROWTH_MAIN].iloc[0]
key.append(T.key_row("Age of lab fish (cohort slicing, years)", f"mean {r0['Mean age (yr)']:.2f} (range {r0['Min age']:.2f}–{r0['Max age']:.2f}); "
                     f"age 0: {r0['% age 0']:.0f}%, age 1: {r0['% age 1']:.0f}%", f"{cfg.AGE_GROWTH_MAIN}; " + cfg.OTOLITHS_NOTE))
if n_mature:
    key.append(T.key_row("Age of smallest mature fish (years)",
                         f"{_age(m.loc[m['mature'] == 1, 'sfl'].min(), *cfg.AGE_GROWTH_SFL[cfg.AGE_GROWTH_MAIN]):.2f}",
                         cfg.AGE_GROWTH_MAIN))

T.save_excel({"KEY": pd.DataFrame(key), "Sex_ratio": sr, "Sex_ratio_heterogeneity": het,
              "Sex_determination_by_SFL_class": sex_det.reset_index(),
              "Maturity_by_month_n": mat_month.reset_index(), "Maturity_by_month_pct": mat_month_pct.reset_index(),
              "Maturity_by_sex": mat_sex.reset_index(), "Maturity_by_SFL_class": mat_class.reset_index(),
              "Maturity_by_class_and_sex": mat_class_sex.reset_index(),
              "GSI_GLI_by_group": idx_desc, "GSI_GLI_tests": idx_tests,
              "Dunn_GSI_GLI": pd.concat(dunn_all) if dunn_all else None,
              "L50": l50, "L50_literature": lit, "Age_by_growth_curve": age_tab, "Maturity_GSI_by_age": age_mat},
             os.path.join(cfg.TAB_DIR, "L04_lab_reproduction.xlsx"))

# --- figures ------------------------------------------------------------------------------------
srm = sr[sr["Group"].str.startswith("Month:")]
if len(srm):
    fig, ax = plt.subplots(figsize=(8, 4))
    labels = srm["Group"].str.replace("Month: ", "", regex=False)
    ax.bar(labels, 100 * srm["prop_F"], color="#e07b7b")
    # 5 Dec 2026 review: exact (Clopper-Pearson) 95% CI of the share of females, and * where the month differs from
    # 1:1 after the Bonferroni correction (p_chi2_Bonferroni, as in sheet Sex_ratio)
    from scipy.stats import binomtest as _bt
    for i, (_, r) in enumerate(srm.iterrows()):
        nF_, n_ = int(r["n_F"]), int(r["n_F"] + r["n_M"])
        if n_ > 0:
            ci_ = _bt(nF_, n_).proportion_ci(confidence_level=0.95, method="exact")
            ax.plot([i, i], [100 * ci_.low, 100 * ci_.high], color="black", lw=1)
            if pd.notna(r.get("p_chi2_Bonferroni")) and r["p_chi2_Bonferroni"] < 0.05:
                ax.text(i + 0.12, 100 * ci_.high + 1.0, "*", ha="left", va="bottom", fontsize=11)   # beside the CI top
        ax.text(i, 2, f"n={n_}", ha="center", va="bottom", fontsize=7, color="white")
    ax.axhline(50, color="black", ls="--", lw=1)
    ax.set_ylim(0, 110)
    ax.text(0.99, 0.97, "dashed line = 1:1;  * differs from 1:1 (chi-square, Bonferroni)", transform=ax.transAxes,
            ha="right", va="top", fontsize=7.5, color="#52514e")
    ax.set_ylabel("Females (% of sexed fish, 95% CI)")
    ax.set_title("Sex ratio by month (dashed line = 1:1; * differs from 1:1, chi-square with Bonferroni)", fontsize=10)
    plt.setp(ax.get_xticklabels(), rotation=45, ha="right")
    fig.tight_layout()
    fig.savefig(os.path.join(cfg.FIG_DIR, "L04_F01_sex_ratio_month.png"), dpi=300)
    plt.close(fig)

if len(mat_month_pct):
    fig, ax = plt.subplots(figsize=(8, 4))
    bottom = np.zeros(len(mat_month_pct))
    _stage_cols = ["#c6dbef", "#a8dcc0", "#fdd49e", "#fc8d59", "#e07b7b", "#bdbdbd"]   # light: immature blues -> ripe warm
    cmap = lambda i: _stage_cols[i % len(_stage_cols)]
    for i, c in enumerate(mat_month_pct.columns):
        ax.bar(mat_month_pct.index, mat_month_pct[c], bottom=bottom, label=c, color=cmap(i))
        bottom += mat_month_pct[c].values
    ax.set_ylabel("% of fish")
    ax.set_title("Macroscopic maturity stage by month", fontsize=10)
    ax.legend(frameon=False, fontsize=7, bbox_to_anchor=(1.01, 1), loc="upper left")
    plt.setp(ax.get_xticklabels(), rotation=45, ha="right")
    fig.tight_layout()
    fig.savefig(os.path.join(cfg.FIG_DIR, "L04_F02_maturity_month.png"), dpi=300)
    plt.close(fig)

for var, fname, lab in [("gsi", "L04_F03_GSI_month.png", "GSI (%)"),
                        ("gonad_len_index", "L04_F04_gonad_length_index_month.png", "Gonad length / SFL × 100")]:
    s = df[[var, "year_month", "sex_code"]].dropna(subset=[var, "year_month"])
    s = s[s["sex_code"].isin(["F", "M"])]
    if len(s):
        months = sorted(s["year_month"].unique())
        fig, ax = plt.subplots(figsize=(8, 4))
        for sx, col, off in [("F", "#e07b7b", -0.18), ("M", "#7fa7d9", 0.18)]:
            data = [s.loc[(s["year_month"] == mo) & (s["sex_code"] == sx), var].values for mo in months]
            pos = [i + 1 + off for i in range(len(months))]
            keep = [(p, x) for p, x in zip(pos, data) if len(x)]
            if keep:
                bp = ax.boxplot([x for _, x in keep], positions=[p for p, _ in keep], widths=0.3, patch_artist=True)
                for b in bp["boxes"]:
                    b.set_facecolor(col)
                    b.set_alpha(0.6)
            ax.plot([], [], color=col, lw=6, alpha=0.6, label="Female" if sx == "F" else "Male")
        ax.set_xticks(range(1, len(months) + 1))
        ax.set_xticklabels(months, rotation=45, ha="right")
        ax.set_ylabel(lab)
        ax.set_title(f"{lab} by month and sex", fontsize=10)
        ax.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1))   # outside: no overlap
        fig.tight_layout()
        fig.savefig(os.path.join(cfg.FIG_DIR, fname), dpi=300)
        plt.close(fig)

if l50_fits:
    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    for (label, r), col in zip(l50_fits.items(), ["#e07b7b", "#7fa7d9"]):
        sub = m[m["sex_code"] == "F"] if label == "Females" else m
        cls = sub.groupby("len_class")["mature"].agg(["mean", "size"]).reset_index()
        ax.scatter(cls["len_class"] + w / 2, cls["mean"], s=10 + 2 * cls["size"], color=col, alpha=0.6)
        xs = np.linspace(sub["sfl"].min(), sub["sfl"].max(), 200)
        _n_ab = int((sub["sfl"] >= r["L50"]).sum())
        _est = (sub["sfl"].min() < r["L50"] < sub["sfl"].max()) and _n_ab >= 20
        ax.plot(xs, 1 / (1 + np.exp(-(r["b0"] + r["b1"] * xs))), color=col,
                label=(f"{label}: L50 {r['L50']:.1f} cm" if _est else
                       f"{label}: L50 not estimable (fit {r['L50']:.1f} cm; {_n_ab} fish ≥ it, largest {sub['sfl'].max():.0f} cm)"))
    drawn_ = []
    lstyles_ = [":", "-.", "--", (0, (1, 3))]
    for n, v in sorted(cfg.LIT_L50, key=lambda t: -t[1] if "2022" in t[0] else t[1]):
        if any(abs(v - d_) < 2 for d_ in drawn_):      # 102 and 101.7 cm: draw once
            continue
        drawn_.append(v)                                # published L50 as reference lines, named in the legend
        ax.axvline(v, color="#52514e", ls=lstyles_[(len(drawn_) - 1) % 4], lw=1,
                   label=f"{v:g} cm: {n.split(', ')[-1]}" + (" (L50 used in this study)" if "2022" in n else ""))
    ax.axhline(0.5, color="black", ls="--", lw=0.8)
    ax.set_xlabel("SFL (cm)")
    ax.set_ylabel("Proportion mature")
    ax.set_title(f"Maturity ogive — indicative only (small-fish sampling)\nmature = macroscopic stage ≥ {cfg.MATURE_MIN_STAGE} "
                 f"({cfg.MATURITY_LABELS.get(cfg.MATURE_MIN_STAGE, '')}); not comparable with histological L50", fontsize=9)
    ax.set_ylim(-0.03, 1.05)
    ax.legend(frameon=False, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=1)
    fig.tight_layout()
    fig.savefig(os.path.join(cfg.FIG_DIR, "L04_F05_maturity_ogive.png"), dpi=300)
    plt.close(fig)

# --- L04_F06 age of lab fish and maturity by age (cohort slicing) ---------------------------------
# one panel: age of the lab fish by growth curve (maturity by age is in sheet Maturity_GSI_by_age)
fig, ax = plt.subplots(figsize=(7, 4))
curves_ = [cfg.AGE_GROWTH_MAIN] + [g_ for g_ in cfg.AGE_GROWTH_SFL if g_ != cfg.AGE_GROWTH_MAIN]   # main first
_GCOL = {"Farley et al. (2023), IOTC otoliths": "#a07cc5", "Kaymaram et al. (2014), Oman Sea": "#5aae61",
         "Hashemi et al. (2020), Oman Sea": "#8a8984"}                  # same colours as the observer figures
cols_ = [_GCOL.get(g_, "#52514e") for g_ in curves_]
cls_ = ["0", "1", "2", "3+"]
w_ = 0.8 / len(curves_)
for k_, gname in enumerate(curves_):
    r_ = age_tab[age_tab["Growth curve"] == gname].iloc[0]
    ax.bar(np.arange(len(cls_)) + (k_ - (len(curves_) - 1) / 2) * w_, [r_[f"% age {c}"] for c in cls_], w_,
           color=cols_[k_], label=gname + (" (main)" if gname == cfg.AGE_GROWTH_MAIN else ""))
ax.set_xticks(range(len(cls_)), [f"{c}" for c in cls_]); ax.set_xlabel("Age class (years)")
ax.set_ylabel("Laboratory fish (%)"); ax.set_ylim(0, 100); ax.grid(axis="x", visible=False)
ax.set_title("Age of laboratory yellowfin from length (otoliths not read)")
ax.legend(title="Growth curve", loc="upper right", fontsize=8)
fig.savefig(os.path.join(cfg.FIG_DIR, "L04_F06_age_of_lab_fish.png"), dpi=300)
_old = os.path.join(cfg.FIG_DIR, "L04_F06_age_and_maturity.png")        # name before 5 Dec 2026 (showed age only)
if os.path.exists(_old):
    os.replace(_old, os.path.join(cfg.FIG_DIR, "_replaced_L04_F06_age_and_maturity.png"))
plt.close(fig)

print(pd.DataFrame(key).to_string(index=False))
print("L04 done.")
