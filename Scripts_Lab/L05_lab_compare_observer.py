"""
L05_lab_compare_observer.py  —  Lab LWR vs published LWRs and observer weights
=============================================================================
Thesis: Chapter 4 lab section and Chapter 5 discussion of the observer weight data
(section 3.6.4).  This is the ONLY link between the lab and observer analyses, and it
is a cross-check only: nothing here changes the observer length-frequency, growth,
mortality or Froese results.

What it does
------------
(a) Lab LWR vs published LWRs (Kaymaram et al. 2014; Rohit et al. 2012; Ghofar et al.
    2021; b of Kaymaram, Emadi and Kiabi 2000): t-test of lab b against each
    published b; ratio of published to lab-predicted weight across the lab length
    range; whether each published curve lies inside the lab 95% prediction interval.
(b) Lab b vs observer b (single-fish records; read from observer table W02, script 08): z-test of the
    difference using the observer 95% CI.
(c) Re-predicts the observer weight cross-check.  The crew measured CURVED fork length (tape
    over the body); the observer analysis converts every length to straight fork length (FL)
    with the lab equation.  PRIMARY: lab LWR on FL applied to the observer lengths converted to
    FL (same as observer script 08).  The lab LWR fitted on CFL, applied to the recorded curved
    lengths, is kept as a check.
    Also shown for comparison:
    recorded TW_kg ÷ (TN_Count × mean predicted weight of the measured fish), by
    TN_Count class, using (1) lab LWR on SFL with observer CFL converted to SFL (L02
    conversion), (2) Kaymaram et al. (2014) with observer CFL converted to SFL (= the
    secondary check in observer script 08), and two wrong-length-type versions kept only
    to show the effect of the length type (lengths used as if straight; this is what the
    old script 08 did before the curved-length update).  Done for all records (lab LWR
    extrapolated beyond the lab range — flagged) and for fully measured records whose
    fish all lie inside the lab length range (primary).  Observer script 08 table W05f
    uses the same record rules and should reproduce the PRIMARY numbers.
    Single-fish records: % of recorded weights below / inside / above the lab 95%
    prediction interval.

Observer data: OBSERVER_DATA_FILE in lab_config (None = search OBS_OUTPUT_DIR for files
with TN_Count, TW_kg, Length_1_cm; files named like QC/flagged subsets are skipped and the
one with the most records is used; all candidates are listed in sheet
Observer_file_candidates).  Setting OBSERVER_DATA_FILE explicitly is safest.  If none is
found, parts (a) and (b) still run.

Outputs: L05_lab_vs_observer.xlsx, Figures/L05_F01..F03.
Run:  %run L05_lab_compare_observer.py
"""
import glob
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
print("L05 — lab LWR vs published LWRs and observer weights")
df = T.load_clean(cfg)
Lc = cfg.LENGTH_FOR_LWR
d = df[df[Lc].notna() & df["tw"].notna()]
fit = T.lwr_fit(d[Lc], d["tw"], cfg.OUTLIER_STUDENT_RESID)
Lmin, Lmax = fit["L_min"], fit["L_max"]
a_lab, b_lab = fit["a_arith"], fit["b"]
key = [T.key_row("Lab LWR used", f"W = {a_lab:.3e}·SFL^{b_lab:.3f}", f"SFL {Lmin:.1f}–{Lmax:.1f} cm, n {fit['n_used']}")]

# Lab LWR on CURVED fork length (lab fish have both SFL and CFL measured) — a check on the
# recorded (curved) observer lengths; the PRIMARY observer check uses the LWR on FL (below).
dcl = df[df["cfl"].notna() & df["tw"].notna()]
fit_c = T.lwr_fit(dcl["cfl"], dcl["tw"], cfg.OUTLIER_STUDENT_RESID) if len(dcl) >= 5 else None
if fit_c is not None:
    key.append(T.key_row("Lab LWR on CFL (check on recorded curved observer lengths)",
                         f"W = {fit_c['a_arith']:.3e}·CFL^{fit_c['b']:.3f}",
                         f"CFL {fit_c['L_min']:.1f}–{fit_c['L_max']:.1f} cm, n {fit_c['n_used']}, "
                         f"b 95% CI {fit_c['b_lo']:.3f}–{fit_c['b_hi']:.3f}"))

# conversion CFL → SFL (same as L02)
dc = df[["sfl", "cfl"]].dropna()
dc = dc[~df.loc[dc.index, "flag_cfl_sfl"].astype(bool)]
conv = T.ols(dc["cfl"], dc["sfl"]) if len(dc) >= 3 else None

# --- (a) published LWRs ---------------------------------------------------------------
Ls = np.linspace(Lmin, Lmax, 200)
pr = T.ols_predict(fit, np.log10(Ls))
w_lab = 10 ** pr["fit"].values
lit_rows = []
for name, a, b, region, rng in cfg.LIT_LWR:
    t, p = T.t_test_coef(b_lab, fit["se_b"], fit["df"], b)
    w_pub = a * Ls ** b
    inside = (np.log10(w_pub) >= pr["pi_lo"].values) & (np.log10(w_pub) <= pr["pi_hi"].values)
    ratio = w_pub / w_lab
    lit_rows.append({"Reference": name, "Region": region, "a_kg": a, "b": b,
                     "Published length range": f"{rng[0]}–{rng[1]}" if rng else "not stated here",
                     "Lab b": b_lab, "t (lab b = published b)": t, "p": p,
                     "Published ÷ lab weight at lab Lmin": ratio[0],
                     "Published ÷ lab weight at lab median": ratio[len(ratio) // 2],
                     "Published ÷ lab weight at lab Lmax": ratio[-1],
                     "% of lab range inside lab 95% PI": 100 * inside.mean()})
for name, b, region in cfg.LIT_B_ONLY:
    t, p = T.t_test_coef(b_lab, fit["se_b"], fit["df"], b)
    lit_rows.append({"Reference": name, "Region": region, "a_kg": np.nan, "b": b, "Lab b": b_lab,
                     "t (lab b = published b)": t, "p": p})
lit_tab = pd.DataFrame(lit_rows)
ref = lit_tab[lit_tab["Reference"] == cfg.REF_LWR].iloc[0]
key += [T.key_row(f"Lab b vs {cfg.REF_LWR} b {ref['b']}", f"t = {ref['t (lab b = published b)']:.2f}, p = {T.fmt_p(ref['p'])}"),
        T.key_row(f"{cfg.REF_LWR} ÷ lab predicted weight (lab range)",
                  f"{ref['Published ÷ lab weight at lab Lmin']:.3f} at {Lmin:.0f} cm to "
                  f"{ref['Published ÷ lab weight at lab Lmax']:.3f} at {Lmax:.0f} cm",
                  f"{ref['% of lab range inside lab 95% PI']:.0f}% of lab range inside lab 95% prediction interval")]

# --- (b) observer b ---------------------------------------------------------------------
ob = dict(cfg.OBS_RESULTS); ob_src = "lab_config.OBS_RESULTS (fallback)"
_tdir = cfg.OBS_TABLES_DIR or os.path.join(os.path.dirname(os.path.dirname(cfg.OBSERVER_DATA_FILE)), "tables")
_w02 = os.path.join(_tdir, "W02_length_weight_relationship.csv")
if os.path.exists(_w02):          # use the observer result of the same run (keeps lab and observer aligned)
    _w = pd.read_csv(_w02, encoding="utf-8-sig")
    _m = _w["model"].astype(str)
    _s = _w[_m.str.startswith("single-fish records (log-log")]
    if len(_s):
        ob.update(b_single=float(_s["b"].iloc[0]), b_single_ci=(float(_s["b_95CI_low"].iloc[0]), float(_s["b_95CI_high"].iloc[0])),
                  r2_single=float(_s["r2"].iloc[0]))
        _f = _w[_m.str.startswith("fully measured")]; _t = _w[_m.str.contains("Theil-Sen")]
        ob["b_fully_measured"] = float(_f["b"].iloc[0]) if len(_f) else None
        ob["b_theil_sen"] = float(_t["b"].iloc[0]) if len(_t) else None
        ob_src = _w02
print(f"observer b from {ob_src}: {ob['b_single']:.3f}")
se_obs = (ob["b_single_ci"][1] - ob["b_single_ci"][0]) / (2 * 1.96)
z = (b_lab - ob["b_single"]) / np.sqrt(fit["se_b"] ** 2 + se_obs ** 2)
p_z = 2 * stats.norm.sf(abs(z))
b_tab = pd.DataFrame([
    {"Source": "Laboratory sampling 2025-26, individually weighed fish", "b": b_lab, "b_95lo": fit["b_lo"], "b_95hi": fit["b_hi"]},
    {"Source": "Laboratory sampling 2025-26, Theil–Sen", "b": fit["ts_b"], "b_95lo": fit["ts_b_lo"], "b_95hi": fit["ts_b_hi"]},
    {"Source": "Observer data 2012-18, single-fish records", "b": ob["b_single"],
     "b_95lo": ob["b_single_ci"][0], "b_95hi": ob["b_single_ci"][1]},
    {"Source": "Observer data 2012-18, fully measured records", "b": ob["b_fully_measured"]},
    {"Source": "Observer data 2012-18, Theil–Sen", "b": ob["b_theil_sen"]},
] + [{"Source": r["Reference"], "b": r["b"]} for _, r in lit_tab.iterrows()])
b_test = pd.DataFrame([{"Comparison": "Lab b − observer single-fish b", "Difference": b_lab - ob["b_single"],
                        "z": z, "p": p_z, "Note": "observer SE from its 95% CI"}])
key.append(T.key_row(f"Lab b vs observer b {ob['b_single']:.2f}", f"difference {b_lab - ob['b_single']:.3f}, z = {z:.2f}, p = {T.fmt_p(p_z)}"))


# --- (c) observer weights ----------------------------------------------------------------
def wilcox_p(r):
    v = np.log(np.asarray(r, float))
    v = v[np.isfinite(v) & (v != 0)]
    if len(v) < 10:
        return np.nan
    try:
        return stats.wilcoxon(v)[1]
    except ValueError:
        return np.nan


EXCLUDE_WORDS = ("flag", "qc", "outlier", "summary", "check", "ratio", "lwr", "length_weight")
candidates_tab = None


def find_observer_file():
    """Return the observer record table to use.

    OBSERVER_DATA_FILE wins if set.  Otherwise every csv/xlsx/parquet in OBS_OUTPUT_DIR
    (and one level below) that has TN_Count, TW_kg and Length_1_cm is listed with its
    row count; files whose names suggest a QC / flagged subset are skipped, and the
    file with the MOST records is used (the full cleaned table, not a subset).
    """
    global candidates_tab
    if cfg.OBSERVER_DATA_FILE:
        if os.path.exists(cfg.OBSERVER_DATA_FILE):
            return cfg.OBSERVER_DATA_FILE
        print(f"  OBSERVER_DATA_FILE not found: {cfg.OBSERVER_DATA_FILE} — searching {cfg.OBS_OUTPUT_DIR}")
    pats = []
    for ext in ("pkl", "csv", "xlsx", "parquet"):
        pats += glob.glob(os.path.join(cfg.OBS_OUTPUT_DIR, f"*.{ext}"))
        pats += glob.glob(os.path.join(cfg.OBS_OUTPUT_DIR, "*", f"*.{ext}"))
    need = {T.norm(cfg.OBS_COLS["tn"]), T.norm(cfg.OBS_COLS["tw"]), T.norm(cfg.OBS_COLS["len"][0])}
    rows = []
    for p in sorted(pats):
        name = os.path.basename(p).lower()
        skipped = any(w in name for w in EXCLUDE_WORDS)
        try:
            if p.endswith(".pkl"):
                cols = pd.read_pickle(p).columns
            elif p.endswith(".csv"):
                cols = pd.read_csv(p, nrows=0).columns
            elif p.endswith(".parquet"):
                cols = pd.read_parquet(p).columns
            else:
                cols = pd.read_excel(p, nrows=0, engine="openpyxl").columns
        except Exception:
            continue
        if not need <= {T.norm(c) for c in cols}:
            continue
        try:
            if p.endswith(".pkl"):
                n = len(pd.read_pickle(p))
            elif p.endswith(".csv"):
                with open(p, encoding="utf-8", errors="ignore") as fh:
                    n = sum(1 for _ in fh) - 1
            elif p.endswith(".parquet"):
                n = len(pd.read_parquet(p))
            else:
                n = len(pd.read_excel(p, usecols=[0], engine="openpyxl"))
        except Exception:
            n = -1
        rows.append({"File": p, "Records": n,
                     "Used": False, "Skipped (name looks like a QC/flagged subset)": skipped})
    candidates_tab = pd.DataFrame(rows)
    if not len(candidates_tab):
        return None
    ok = candidates_tab[~candidates_tab["Skipped (name looks like a QC/flagged subset)"]]
    if not len(ok):
        return None
    best = ok.sort_values("Records", ascending=False).index[0]
    candidates_tab.loc[best, "Used"] = True
    print("  observer files with TN_Count, TW_kg and Length_1_cm:")
    print(candidates_tab.to_string(index=False))
    return candidates_tab.loc[best, "File"]


def read_any(p):
    if p.lower().endswith(".pkl"):
        return pd.read_pickle(p)
    if p.endswith(".csv"):
        return pd.read_csv(p, low_memory=False)
    if p.endswith(".parquet"):
        return pd.read_parquet(p)
    return pd.read_excel(p, sheet_name=cfg.OBSERVER_SHEET, engine="openpyxl")


PRIMARY = "Lab LWR on FL, observer lengths converted to FL (PRIMARY)"
REF08 = f"{cfg.REF_LWR}, observer lengths converted to FL"            # secondary check in observer script 08
obs_file = find_observer_file()
ratio_tab = single_tab = obs_info = None
obs = None
if obs_file is None:
    msg = ("No observer record file found. Set OBSERVER_DATA_FILE in lab_config.py to the observer "
           "database or the cleaned record table (needs TN_Count, TW_kg, Length_1_cm..Length_3_cm).")
    print("  " + msg)
    key.append(T.key_row("Observer weight re-check", "not run", msg))
else:
    print(f"  >>> observer data used: {obs_file}")
    key.append(T.key_row("Observer file used", obs_file,
                         "must be the FULL cleaned yellowfin record table (about 8,200 records), not a QC subset"))
    raw = read_any(obs_file)
    raw = raw.reset_index(drop=True)
    raw.columns = [str(c).strip() for c in raw.columns]
    lk = {T.norm(c): c for c in raw.columns}
    need_cols = [cfg.OBS_COLS["tn"], cfg.OBS_COLS["tw"], cfg.OBS_COLS["len"][0]]
    if any(T.norm(c) not in lk for c in need_cols):
        raise KeyError(f"Observer file lacks {[c for c in need_cols if T.norm(c) not in lk]}. "
                       f"Columns present: {list(raw.columns)}")
    tn_c, tw_c = lk[T.norm(cfg.OBS_COLS["tn"])], lk[T.norm(cfg.OBS_COLS["tw"])]
    len_c = [lk[T.norm(c)] for c in cfg.OBS_COLS["len"] if T.norm(c) in lk]
    info = [{"Step": "Records in file", "n": len(raw)}]
    # yellowfin filter (only if a species column exists)
    already_yft = "yft_records_clean" in os.path.basename(obs_file).lower()
    sp_cols = [lk[T.norm(c)] for c in cfg.OBS_COLS["species"] if T.norm(c) in lk]
    if already_yft:
        info.append({"Step": "Cleaned yellowfin table from script 01 — species filter not applied", "n": len(raw)})
    if sp_cols and not already_yft:
        # build one lower-case text per record from the species columns (blank cells → "")
        txt = pd.Series("", index=raw.index)
        for c in sp_cols:
            txt = txt + " " + raw[c].fillna("").astype(object).map(lambda v: str(v).lower())
        is_y = txt.str.contains("|".join(cfg.OBS_YFT_PATTERNS), regex=True)
        raw = raw[is_y]
        info.append({"Step": f"Yellowfin (patterns {cfg.OBS_YFT_PATTERNS} in {sp_cols})", "n": len(raw)})
    if T.norm(cfg.OBS_COLS["date"]) in lk:
        dt = T.parse_dates(raw[lk[T.norm(cfg.OBS_COLS["date"])]])
        a0, a1 = pd.Timestamp(cfg.OBS_PERIOD[0]), pd.Timestamp(cfg.OBS_PERIOD[1])
        raw = raw[(dt >= a0) & (dt <= a1) & ~dt.dt.month.isin([6, 7])]
        info.append({"Step": f"Inside {cfg.OBS_PERIOD[0]} – {cfg.OBS_PERIOD[1]}, Jun–Jul excluded", "n": len(raw)})
    raw = raw.reset_index(drop=True)
    obs = pd.DataFrame({"tn": pd.to_numeric(raw[tn_c], errors="coerce"),
                        "tw": pd.to_numeric(raw[tw_c], errors="coerce")})
    Lmat = np.column_stack([pd.to_numeric(raw[c], errors="coerce").values.astype(float) for c in len_c])
    lo, hi = cfg.OBS_LEN_RANGE
    Lmat = np.where((Lmat >= lo) & (Lmat <= hi), Lmat, np.nan)
    obs["n_meas"] = np.sum(~np.isnan(Lmat), axis=1)
    keep = ((obs["tn"] >= 1) & (obs["tw"] > 0) & (obs["n_meas"] >= 1)).values
    obs, Lmat = obs[keep], Lmat[keep]
    info.append({"Step": "Records with TN_Count ≥ 1, TW_kg > 0 and ≥ 1 valid length", "n": len(obs)})
    obs = obs.reset_index(drop=True)

    a_ref, b_ref = [(r[1], r[2]) for r in cfg.LIT_LWR if r[0] == cfg.REF_LWR][0]
    # Recorded observer lengths are CURVED fork length (crew used a tape over the body); the observer analysis
    # converts them to FL. PRIMARY: lab LWR on FL, observer lengths converted to FL (as observer script 08).
    scen = {}
    lab_range = {}
    if conv is not None:
        scen[PRIMARY] = (conv["a"] + conv["b"] * Lmat, a_lab, b_lab, fit)
        scen[REF08] = (conv["a"] + conv["b"] * Lmat, a_ref, b_ref, None)
    if fit_c is not None:
        scen["Lab LWR on CFL, observer recorded (curved) lengths"] = (Lmat, fit_c["a_arith"], fit_c["b"], fit_c)
    scen[f"{cfg.REF_LWR}, observer lengths used as straight (old script 08, wrong length type)"] = (Lmat, a_ref, b_ref, None)
    scen["Lab LWR on SFL, observer lengths used as straight (wrong length type)"] = (Lmat, a_lab, b_lab, fit)
    rows, single_rows = [], []
    for sname, (LL, a, b, f_lab) in scen.items():
        wpred = a * LL ** b
        mean_w = np.nanmean(wpred, axis=1)
        obs[f"ratio__{sname}"] = obs["tw"] / (obs["tn"] * mean_w)
        # inside lab range = record FULLY measured (TN_Count = number measured) and every fish
        # inside the lab length range (of the length type used), so no unmeasured fish
        f_rng = f_lab if f_lab is not None else (fit_c if (fit_c is not None and LL is Lmat) else fit)
        lo_r, hi_r = f_rng["L_min"], f_rng["L_max"]
        within = (np.all(np.isnan(LL) | ((LL >= lo_r) & (LL <= hi_r)), axis=1)
                  & (obs["n_meas"].values == obs["tn"].values))
        obs[f"within__{sname}"] = within
        for subset, msk in [("All records", np.ones(len(obs), bool)), ("Fully measured, all fish inside lab length range", within)]:
            for t0, t1, lab in cfg.OBS_TN_CLASSES + [(1, 10 ** 9, "All")]:
                mm = msk & (obs["tn"] >= t0) & (obs["tn"] <= t1)
                rr = obs.loc[mm, f"ratio__{sname}"].dropna()
                rows.append({"LWR": sname, "Subset": subset, "TN_Count class": lab, "n records": len(rr),
                             "median ratio": rr.median() if len(rr) else np.nan,
                             "Q1": rr.quantile(0.25) if len(rr) else np.nan,
                             "Q3": rr.quantile(0.75) if len(rr) else np.nan,
                             "% ratio < 1": 100 * (rr < 1).mean() if len(rr) else np.nan,
                             "Wilcoxon p (median ratio = 1)": wilcox_p(rr),
                             "Note": "lab LWR extrapolated beyond lab range" if (sname.startswith("Lab") and subset == "All records") else ""})
        # single-fish records vs lab 95% PI
        if f_lab is not None:
            m1 = (obs["tn"] == 1) & within
            L1 = np.nanmean(LL[m1.values], axis=1) if m1.any() else np.array([])
            if len(L1):
                pi = T.ols_predict(f_lab, np.log10(L1))
                lw = np.log10(obs.loc[m1, "tw"].values)
                single_rows.append({"LWR": sname, "n single-fish records in lab range": len(L1),
                                    "% below lab 95% PI": 100 * (lw < pi["pi_lo"].values).mean(),
                                    "% inside": 100 * ((lw >= pi["pi_lo"].values) & (lw <= pi["pi_hi"].values)).mean(),
                                    "% above": 100 * (lw > pi["pi_hi"].values).mean()})
    ratio_tab = pd.DataFrame(rows)
    single_tab = pd.DataFrame(single_rows)
    obs_info = pd.DataFrame(info)
    obs_n_in = int(obs[f"within__{list(scen)[0]}"].sum())
    key.append(T.key_row("Observer records used / fully measured inside lab length range", f"{len(obs)} / {obs_n_in}",
                         "observer script 08 table W05f uses the same rules and should give the same PRIMARY medians"))
    for sname in scen:
        for subset in ["All records", "Fully measured, all fish inside lab length range"]:
            r = ratio_tab[(ratio_tab["LWR"] == sname) & (ratio_tab["Subset"] == subset) & (ratio_tab["TN_Count class"] == "All")]
            r1 = ratio_tab[(ratio_tab["LWR"] == sname) & (ratio_tab["Subset"] == subset) & (ratio_tab["TN_Count class"] == "1")]
            if len(r):
                key.append(T.key_row(f"Recorded ÷ predicted, {sname}, {subset}",
                                     f"median {r['median ratio'].iloc[0]:.3f} (n {r['n records'].iloc[0]})",
                                     f"single-fish records {r1['median ratio'].iloc[0]:.3f}" if len(r1) and pd.notna(r1['median ratio'].iloc[0]) else ""))

T.save_excel({"KEY": pd.DataFrame(key), "Observer_file_candidates": candidates_tab,
              "Lab_vs_published": lit_tab, "b_comparison": b_tab,
              "Lab_vs_observer_b": b_test, "Observer_records_used": obs_info,
              "Observer_weight_ratio": ratio_tab, "Single_fish_vs_lab_PI": single_tab},
             os.path.join(cfg.TAB_DIR, "L05_lab_vs_observer.xlsx"))

# --- figures ----------------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(8, 5))
Lall = np.linspace(20, 200, 300)
du = d[fit["mask"]]
ax.scatter(du[Lc], du["tw"], s=10, color="#7fa7d9", alpha=0.6, edgecolor="none", label="Lab fish (individually weighed)")
ax.plot(Ls, a_lab * Ls ** b_lab, color="#3d78b5", lw=2.5, label=f"Lab LWR, b = {b_lab:.3f} (fitted range)")
ax.plot(Lall, a_lab * Lall ** b_lab, color="#3d78b5", lw=1, ls="--", label="Lab LWR extrapolated")
styles = ["-", "-.", ":"]
for (name, a, b, region, rng), ls in zip(cfg.LIT_LWR, styles):
    ax.plot(Lall, a * Lall ** b, color="#7f7f7f", ls=ls, lw=1.2, label=f"{name}, b = {b}")
ax.set_xlabel("Straight fork length, SFL (cm)")
ax.set_ylabel("Total weight (kg)")
ax.set_title("Laboratory length-weight relationship and published relationships")
ax.legend(loc="upper left", fontsize=8)
# one figure, drawn over the laboratory length range (+15 cm): extrapolating to 200 cm would not be supported
ax.set_xlim(max(15, Lmin - 15), Lmax + 15)
ax.set_ylim(0, a_lab * (Lmax + 15) ** b_lab * 1.3)
fig.savefig(os.path.join(cfg.FIG_DIR, "L05_F01_LWR_vs_published.png"), dpi=300)
_old_ = os.path.join(cfg.FIG_DIR, "L05_F01b_LWR_vs_published_lab_range.png")
if os.path.exists(_old_):
    os.remove(_old_)
plt.close(fig)

bt = b_tab.dropna(subset=["b"]).iloc[::-1]
fig, ax = plt.subplots(figsize=(7, 0.45 * len(bt) + 1.2))
y = np.arange(len(bt))
src_ = bt["Source"].astype(str)                  # same colours as observer figure L_F04
cols_ = np.where(src_.str.startswith("Laboratory"), "#1b9e77", np.where(src_.str.startswith("Observer"), "#f28e5b", "#8a8984"))
ax.scatter(bt["b"], y, color=cols_, zorder=3, s=40)
for i, (_, r) in enumerate(bt.iterrows()):
    if pd.notna(r.get("b_95lo")):
        ax.plot([r["b_95lo"], r["b_95hi"]], [i, i], color=cols_[i])
ax.axvline(3, color="grey", ls="--", lw=1)
ax.set_yticks(y)
ax.set_yticklabels(bt["Source"], fontsize=8)
ax.set_xlabel("Length–weight exponent b (95% CI where available)")
ax.set_title("Length–weight exponent b: laboratory sampling, observer data and published studies", fontsize=9)
from matplotlib.lines import Line2D as _L2
ax.legend(handles=[_L2([], [], marker="o", ls="", color=c_, label=l_) for c_, l_ in
                   (("#1b9e77", "laboratory sampling 2025-26 (biological LWR)"),
                    ("#f28e5b", "observer data 2012-18 (rounded recorded weights)"), ("#8a8984", "published studies"))],
          fontsize=7.5, frameon=True, loc="best")
fig.tight_layout()
fig.savefig(os.path.join(cfg.FIG_DIR, "L05_F02_b_comparison.png"), dpi=300)
plt.close(fig)

if obs is not None and len(obs):
    fig, ax = plt.subplots(figsize=(8, 4.5))
    cls = cfg.OBS_TN_CLASSES
    snames = [s for s in [REF08, PRIMARY] if f"ratio__{s}" in obs]
    for j, s in enumerate(snames):
        data, pos = [], []
        for i, (t0, t1, lab) in enumerate(cls):
            mm = (obs["tn"] >= t0) & (obs["tn"] <= t1) & obs[f"within__{s}"] if s == PRIMARY else (obs["tn"] >= t0) & (obs["tn"] <= t1)
            v = obs.loc[mm, f"ratio__{s}"].dropna().values
            if len(v):
                data.append(v)
                pos.append(i + 1 + (j - 0.5) * 0.35)
        if data:
            bp = ax.boxplot(data, positions=pos, widths=0.3, showfliers=False, patch_artist=True)
            for b in bp["boxes"]:
                b.set_facecolor(["#bfbfbf", "#7fa7d9"][j])
        ax.plot([], [], lw=6, color=["#bfbfbf", "#7fa7d9"][j],
                label="Kaymaram et al. (2014), lengths converted to FL, all records" if s != PRIMARY
                else "Lab LWR on FL (fully measured records inside lab range)")
    ax.axhline(1, color="black", ls="--", lw=1)
    ax.set_xticks(range(1, len(cls) + 1))
    ax.set_xticklabels([c[2] for c in cls])
    ax.set_xlabel("Fish per catch record (number of fish recorded)")
    ax.set_ylabel("Recorded ÷ predicted weight")
    ax.set_title("Observer recorded weights vs predicted weights", fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=1)
    fig.tight_layout()
    fig.savefig(os.path.join(cfg.FIG_DIR, "L05_F03_observer_weight_ratio.png"), dpi=300)
    plt.close(fig)

print(pd.DataFrame(key).to_string(index=False))
print("L05 done.")
