"""
07_growth_vbgm.py  -  Section 3.6.3  von Bertalanffy growth model (VBGM) by ELEFAN, in Python
Run after 01. No R needed (uses elefan_py.py in the same folder).

Runs (all in tables/G01_vbgm_all_runs.csv):
  A  all individuals, full monthly series Aug 2012 - May 2018 (Linf, K estimated) -> tables/G00_vbgm_main_parameters.csv
  B  all individuals, seasonal VBGM (C, ts)
  C  all individuals, months pooled over years (one Aug -> May sequence) = month effect
  D  all individuals, Linf fixed (LINF_FIXED) -> K;  plus K-scan (Rn vs K)   (main ELEFAN fit; sensitivity in 09 and 10)
  Growth used by 09 and 10 = GROWTH_FOR_DOWNSTREAM in cbop_config.py (default "published": Kaymaram et al. 2014),
  because K is not identifiable from these length frequencies (see G_F05, G_F06, G_F09).
  E  by fishing season (Aug-May) and by calendar year
  F  by vessel                         INDICATIVE (growth is a stock property)
  G  leave-one-vessel-out jackknife    does any single vessel drive Linf / K? (run A and run D)
  L  by location (GPS): province (Sindh / Balochistan), maritime zone (internal waters, 12 nm, 24 nm, EEZ,
     extended continental shelf, high seas; plus EEZ combined and beyond-200-nm combined),
     and 2° x 2° GPS blocks             INDICATIVE, same reason as vessels
  H  sensitivity: class width 2, 3, 5 cm x moving-average span 5, 7, 9; LFQ raised by TN_Count
     (2 and 3 cm classes are distorted when lengths are rounded to 0/5: see digit preference, QC_05)
  Months with fewer than MIN_FISH_PER_MONTH_LFQ (30) measured fish are excluded (tables/G10).
  I  bootstrap 95% CI (fish resampled within months) for run A and run D + stability over 5 random seeds
  J  ELEFAN score (Rn) surface over Linf x K      K  length-at-age table, age at L50
Figures: G_F01a/b observed + restructured LFQ with cohort curves (used run / comparison run), G_F02 months pooled,
  G_F03 estimates by group (CIs, Oman Sea range), G_F04 growth curves, G_F05 K-scan, G_F06 bootstrap,
  G_F07 Rn surface, G_F08 class width x MA sensitivity, G_F09 leave-one-vessel-out
Groups are fitted only if they have >= MIN_MONTHS months with >= MIN_FISH_MONTH fish and >= MIN_FISH fish.

Validation (simulated data, known Linf 175 cm, K 0.5): phi' recovered within 0.03; with Linf fixed,
K recovered within 0.02; with Linf free, Linf and K trade off (the known ELEFAN limitation) -> report
phi' and the Linf-fixed K alongside the free estimate.
"""
import importlib, cbop_config, elefan_py
importlib.reload(cbop_config); importlib.reload(elefan_py)    # always use the latest versions (Jupyter caches modules)
from cbop_config import *
from elefan_py import make_lfq, fit_elefan, Scorer, restructure, cohort_lengths, k_scan, bootstrap_lfq, t0_pauly

# ------------------------------------------------------------------ settings  [CONFIRM against Chapter 3]
BIN_MAIN, MA_MAIN = 5, 5
BOUNDS = {"Linf": (140, 220), "K": (0.10, 1.50), "t_anchor": (0, 1), "C": (0, 1), "ts": (0, 1)}
# LINF_FIXED comes from cbop_config.py: 177 cm SFL (Oman Sea centre) converted to curved FL (189 cm CFL)
GA_MAIN = dict(maxiter=150, popsize=30)
GA_FAST = dict(maxiter=80, popsize=20)
MIN_MONTHS, MIN_FISH_MONTH, MIN_FISH = 4, 10, 100
GPS_BLOCK_DEG = 2.0
N_BOOT = 200
RUN = dict(seasonal=True, groups=True, vessels=True, jackknife=True, location=True, sensitivity=True, bootstrap=True)

rec, lng = load_clean()
d = lng[["Fishing_Date", "FL_cm", "raise_w", "Fishing_Method", "Reg_no", "fishing_season", "year", "month", "province", "maritime_zone",
         "lat", "lon"]].copy()
# Months with very few measured fish give spiky, unreliable length frequencies: leave them out of the growth fits
MIN_FISH_PER_MONTH_LFQ = 30
_mon = d["Fishing_Date"].dt.to_period("M")
_n = _mon.value_counts().sort_index()
mtab = pd.DataFrame({"fish_measured": _n, "used_in_growth": _n >= MIN_FISH_PER_MONTH_LFQ})
save_table(mtab, "G10_months_used_in_growth")
d = d[_mon.isin(_n[_n >= MIN_FISH_PER_MONTH_LFQ].index)].copy()
print(f"Months with >= {MIN_FISH_PER_MONTH_LFQ} measured fish: {int(mtab['used_in_growth'].sum())} of {len(mtab)} "
      f"(fish kept: {len(d)} of {int(_n.sum())})")
print(f"Fish: {len(d)} | vessels: {d['Reg_no'].nunique()} | months: {d['Fishing_Date'].dt.to_period('M').nunique()}")

runs = []

def enough(lfq):
    cs = lfq["catch"].sum(axis=0)
    return (cs >= MIN_FISH_MONTH).sum() >= MIN_MONTHS and cs.sum() >= MIN_FISH

def run_fit(sub, run, group, level, bin_w=BIN_MAIN, ma=MA_MAIN, synthetic=False, seasonal=False, fixed=None,
            ga=GA_FAST, check=True, note="", weight_col=None):
    if len(sub) == 0:
        runs.append(dict(run=run, group=group, level=level, n_fish=0, note="no fish")); return None, None
    lfq = make_lfq(sub, bin_w, synthetic=synthetic, weight_col=weight_col)
    cs = lfq["catch"].sum(axis=0)
    row = dict(run=run, group=group, level=level, n_fish=int(cs.sum()), n_months=int((cs > 0).sum()),
               months_with_10_fish=int((cs >= MIN_FISH_MONTH).sum()), bin_cm=bin_w, MA=ma,
               length_range=f"{sub['FL_cm'].min():.0f}-{sub['FL_cm'].max():.0f}")
    if check and not enough(lfq):
        row["note"] = "not fitted: too few months/fish"; runs.append(row); return None, lfq
    try:
        f = fit_elefan(lfq, MA=ma, bounds=BOUNDS, seasonal=seasonal, fixed=fixed, seed=1, **ga)
    except Exception as e:
        row["note"] = f"failed: {e}"; runs.append(row); return None, lfq
    row.update({k: f[k] for k in ["Linf", "K", "t_anchor", "C", "ts", "phi_prime", "Rn"]})
    row["note"] = (note + (" | estimate at search limit" if f["at_search_limit"] and not fixed else "")).strip(" |")
    runs.append(row)
    print(f"  {run} {group:<24} {str(level):<34} n={row['n_fish']:>6}  Linf={f['Linf']:6.1f}  K={f['K']:.3f}  "
          f"phi'={f['phi_prime']:.3f}  Rn={f['Rn']:.3f}")
    return f, lfq

# ================================================================== A  all individuals (Linf and K estimated)
print("A  all individuals")
fA, lfqA = run_fit(d, "A", "all individuals", "Aug 2012 - May 2018", ga=GA_MAIN, check=False,
                  note="Linf and K estimated" + (" | used by 09, 10" if GROWTH_FOR_DOWNSTREAM == "free" else ""))
main = pd.DataFrame([{"Linf": fA["Linf"], "K": fA["K"], "t_anchor": fA["t_anchor"], "phi_prime": fA["phi_prime"],
                      "t0_Pauly1979": t0_pauly(fA["Linf"], fA["K"]), "Rn": fA["Rn"], "bin_cm": BIN_MAIN,
                      "MA": MA_MAIN, "n_fish": len(d)}])
main.round(4).to_csv(TAB_DIR / "G00_vbgm_main_parameters.csv", index=False)   # read by scripts 09, 10 and 11

# ================================================================== B, C, D
if RUN["seasonal"]:
    print("B  seasonal VBGM")
    run_fit(d, "B", "all individuals", "seasonal VBGM (C, ts)", seasonal=True, ga=GA_MAIN, check=False)
print("C  months pooled over years")
fC, lfqC = run_fit(d, "C", "all individuals", "months pooled (Aug->May)", synthetic=True, ga=GA_MAIN, check=False)
print("D  Linf fixed")
fD, _ = run_fit(d, "D", "all individuals", f"Linf fixed at {LINF_FIXED:.0f} cm", fixed={"Linf": LINF_FIXED},
                ga=GA_MAIN, check=False, note="used by 09, 10" if GROWTH_FOR_DOWNSTREAM == "linf_fixed" else "")
ks = k_scan(lfqA, LINF_FIXED, MA=MA_MAIN)
save_table(ks.round(4), "G02_K_scan_Linf_fixed", index=False)

# ================================================================== E  fishing season, calendar year
if RUN["groups"]:
    print("E  fishing season / calendar year")
    for s_ in sorted(d["fishing_season"].unique()):
        run_fit(d[d["fishing_season"] == s_], "E", "fishing season", s_)
    for y in sorted(d["year"].unique()):
        run_fit(d[d["year"] == y], "E", "calendar year", int(y))

    print("E  fishing method (indicative)")
    for m in d["Fishing_Method"].astype(str).str.strip().value_counts().index:
        run_fit(d[d["Fishing_Method"].astype(str).str.strip() == m], "E", "fishing method (indicative)", m)

# ================================================================== F, G  vessels
if RUN["vessels"]:
    print("F  by vessel (indicative)")
    for v in sorted(d["Reg_no"].unique()):
        run_fit(d[d["Reg_no"] == v], "F", "vessel (indicative)", v)
if RUN["jackknife"] and d["Reg_no"].nunique() > 2:
    print("G  leave one vessel out")
    for v in sorted(d["Reg_no"].unique()):
        run_fit(d[d["Reg_no"] != v], "G", "leave one vessel out", f"without {v}", check=False)
        run_fit(d[d["Reg_no"] != v], "GD", f"leave one vessel out, Linf fixed {LINF_FIXED:.0f}", f"without {v}",
                check=False, fixed={"Linf": LINF_FIXED})

# ================================================================== L  location (GPS)
if RUN["location"]:
    print("L  location (GPS)")
    pos = d[d["lat"].notna() & d["lon"].notna()].copy()
    print(f"   fish with a valid position: {len(pos)} of {len(d)}")
    for p_ in ["Sindh", "Balochistan"]:
        run_fit(pos[pos["province"] == p_], "L", "province (indicative)", p_)
    if pos["maritime_zone"].notna().any():
        zt = pos.groupby("maritime_zone").agg(fish=("FL_cm", "size"), mean_FL=("FL_cm", "mean"),
                                              months=("Fishing_Date", lambda x: x.dt.to_period("M").nunique()),
                                              vessels=("Reg_no", "nunique"))
        save_table(zt.reindex([z for z in ZONE_ORDER + ["On land"] if z in zt.index]).round(1), "G07_fish_per_maritime_zone")
        # every zone from the shapefiles: internal waters, 12 nm, 24 nm, EEZ, ECS, high seas
        for z in ZONE_ORDER[:-1]:
            run_fit(pos[pos["maritime_zone"] == z], "L", "maritime zone (indicative)", z)
        # all Pakistan EEZ zones together (0-200 nm) and everything beyond 200 nm
        run_fit(pos[pos["maritime_zone"].isin(ZONES_IN_PAK_EEZ)], "L", "maritime zone (indicative)", "Pakistan EEZ combined (0-200 nm)")
        run_fit(pos[pos["maritime_zone"].isin([ZONE_ECS, ZONE_HIGH_SEAS])], "L", "maritime zone (indicative)", "Beyond 200 nm combined (ECS + high seas)")
    b = GPS_BLOCK_DEG
    pos["block"] = [f"{np.floor(la / b) * b:.0f}-{np.floor(la / b) * b + b:.0f}N, {np.floor(lo / b) * b:.0f}-{np.floor(lo / b) * b + b:.0f}E"
                    for la, lo in zip(pos["lat"], pos["lon"])]
    blk = pos.groupby("block").agg(fish=("FL_cm", "size"), mean_FL=("FL_cm", "mean"),
                                   months=("Fishing_Date", lambda x: x.dt.to_period("M").nunique()),
                                   vessels=("Reg_no", "nunique")).sort_values("fish", ascending=False)
    save_table(blk.round(1), f"G06_fish_per_GPS_block_{b:.0f}deg")
    for blk_name in blk.index:
        run_fit(pos[pos["block"] == blk_name], "L", f"GPS block {b:.0f}° (indicative)", blk_name)

# ================================================================== H  sensitivity
if RUN["sensitivity"]:
    print("H  sensitivity: class width x MA")
    for bw in [2, 3, 5]:
        for ma in [5, 7, 9]:
            run_fit(d, "H", "sensitivity", f"bin {bw} cm, MA {ma}", bin_w=bw, ma=ma, check=False,
                    note="" if bw == 5 else "lengths rounded to 0/5 fall in alternate classes: unreliable")

    # up to 3 fish measured at random per record: raise each fish to the record's TN_Count (catch-weighted LFQ)
    run_fit(d, "H", "sensitivity", "raised by TN_Count (weighted LFQ)", check=False, weight_col="raise_w")

# ------------------------------------------------------------------ save all runs
cols = ["run", "group", "level", "n_fish", "n_months", "months_with_10_fish", "length_range", "bin_cm", "MA",
        "Linf", "K", "t_anchor", "C", "ts", "phi_prime", "Rn", "note"]
allr = pd.DataFrame(runs).reindex(columns=cols)
save_table(allr.round(4), "G01_vbgm_all_runs", index=False)

# jackknife summary
jsum = []
for run_, full_, pars_ in [("G", fA, ["Linf", "K", "phi_prime"]), ("GD", fD, ["K", "phi_prime"])]:
    jk = allr[(allr["run"] == run_) & allr["K"].notna()]
    if len(jk) > 2 and full_ is not None:
        n = len(jk)
        for p_ in pars_:
            jsum.append({"fit": "run A (Linf, K estimated)" if run_ == "G" else f"run D (Linf fixed {LINF_FIXED:.0f})",
                         "parameter": p_, "full_data": full_[p_], "jackknife_mean": jk[p_].mean(),
                         "jackknife_SE": np.sqrt((n - 1) / n * ((jk[p_] - jk[p_].mean()) ** 2).sum()),
                         "min": jk[p_].min(), "max": jk[p_].max(),
                         "vessel_with_largest_effect": jk.loc[(jk[p_] - full_[p_]).abs().idxmax(), "level"]})
if jsum:
    save_table(pd.DataFrame(jsum).round(4), "G04_jackknife_vessel_summary", index=False)

# ================================================================== which run is used downstream (09, 10)
USE_D = (GROWTH_FOR_DOWNSTREAM in ("linf_fixed", "published")) and fD is not None
ELEFAN_DOWNSTREAM = GROWTH_FOR_DOWNSTREAM != "published"      # False: 09/10 use published growth
USED_TAG = "used" if ELEFAN_DOWNSTREAM else "main ELEFAN fit"
fSel, runSel = (fD, "D") if USE_D else (fA, "A")
labSel = f"Linf fixed at {LINF_FIXED:.0f} cm (run D)" if USE_D else "Linf and K estimated (run A)"
fOther, runOther = (fA, "A") if USE_D else (fD, "D")
OMAN = {"Linf": tuple(np.round(sfl_to_cfl(OMAN_RANGE_SFL["Linf"]), 1)), "K": OMAN_RANGE_SFL["K"]}  # Oman Sea range, Linf as CFL
OMAN["phi_prime"] = (np.log10(OMAN["K"][0]) + 2 * np.log10(OMAN["Linf"][0]),
                     np.log10(OMAN["K"][1]) + 2 * np.log10(OMAN["Linf"][1]))

# ================================================================== I  bootstrap (both runs) + seed stability
bt, btD, ciD = None, None, None
if RUN["bootstrap"]:
    print(f"I  bootstrap ({N_BOOT} resamples, run A and run D)")
    rng = np.random.default_rng(2024)
    boots, bootsD = [], []
    for i in range(N_BOOT):
        lb = bootstrap_lfq(lfqA, rng)
        f = fit_elefan(lb, MA=MA_MAIN, bounds=BOUNDS, seed=i + 1, **GA_FAST)
        boots.append({k: f[k] for k in ["Linf", "K", "t_anchor", "phi_prime", "Rn"]})
        f = fit_elefan(lb, MA=MA_MAIN, bounds=BOUNDS, fixed={"Linf": LINF_FIXED}, seed=i + 1, **GA_FAST)
        bootsD.append({k: f[k] for k in ["K", "t_anchor", "phi_prime", "Rn"]})
        if (i + 1) % 50 == 0:
            print(f"   {i + 1} done")
    bt, btD = pd.DataFrame(boots), pd.DataFrame(bootsD)
    save_table(bt.round(4), "G03b_vbgm_bootstrap_raw", index=False)
    save_table(btD.round(4), "G03e_vbgm_bootstrap_raw_Linf_fixed", index=False)
    ci = pd.DataFrame({"estimate_full_data": [fA[p_] for p_ in bt.columns],
                       "boot_median": bt.median(), "lower_2.5": bt.quantile(0.025), "upper_97.5": bt.quantile(0.975)},
                      index=bt.columns)
    save_table(ci.round(4), "G03_vbgm_bootstrap_CI")
    ciD = pd.DataFrame({"estimate_full_data": [fD[p_] for p_ in btD.columns],
                        "boot_median": btD.median(), "lower_2.5": btD.quantile(0.025), "upper_97.5": btD.quantile(0.975)},
                       index=btD.columns)
    save_table(ciD.round(4), "G03d_vbgm_bootstrap_CI_Linf_fixed")
    print("run A:\n", ci.round(3), "\nrun D (Linf fixed):\n", ciD.round(3))
    seeds = pd.DataFrame([{**{"seed": s_}, **{k: v for k, v in fit_elefan(lfqA, MA=MA_MAIN, bounds=BOUNDS, seed=s_, **GA_MAIN).items()
                                              if k in ["Linf", "K", "t_anchor", "phi_prime", "Rn"]}} for s_ in range(1, 6)])
    save_table(seeds.round(4), "G03c_vbgm_seed_stability", index=False)

# ================================================================== J  Rn response surface (Linf x K)
print("J  Rn response surface")
scA = Scorer(lfqA, MA_MAIN)
L_grid = np.arange(BOUNDS["Linf"][0], BOUNDS["Linf"][1] + 0.1, 2.0)
K_grid = np.round(np.arange(0.10, 1.01, 0.02), 3)
TA_grid = np.arange(0, 1.0, 0.05)
surf = np.array([[max(scA.rn(Li, Ki, ta) for ta in TA_grid) for Li in L_grid] for Ki in K_grid])
pd.DataFrame(surf, index=pd.Index(K_grid, name="K"), columns=L_grid).round(4).to_csv(
    TAB_DIR / "G08_Rn_response_surface.csv", encoding="utf-8-sig")

# ================================================================== K  length at age (VBGM, t0 from Pauly 1979)
ages = [0.5, 1, 1.5, 2, 3, 4, 5, 6, 8]
laa = {}
for lab_, f_ in [(f"run {runSel} ({USED_TAG})", fSel), (f"run {runOther}", fOther)]:
    if f_ is None:
        continue
    t0 = t0_pauly(f_["Linf"], f_["K"])
    laa[lab_] = {f"age {a}": f_["Linf"] * (1 - np.exp(-f_["K"] * (a - t0))) for a in ages}
    laa[lab_]["t0 (Pauly 1979)"] = t0
    laa[lab_][f"age at L50 = {L50:.0f} cm"] = t0 - np.log(1 - L50 / f_["Linf"]) / f_["K"] if L50 < f_["Linf"] else np.nan
    laa[lab_]["age at mean catch length"] = t0 - np.log(1 - d["FL_cm"].mean() / f_["Linf"]) / f_["K"]
LAA = pd.DataFrame(laa)
save_table(LAA.round(2), "G09_length_at_age")
print(LAA.round(1))

# ================================================================== figures
CLOSED = [6, 7]

def shade_closed(ax, t0_, t1_):
    for y in range(int(np.floor(t0_)), int(np.ceil(t1_)) + 1):
        ax.axvspan(y + 5 / 12, y + 7 / 12, color="#f1f0ec", zorder=0, lw=0)

def plot_lfq_fit(lfq, f, title, fname, ma=MA_MAIN, synthetic=False):
    """Two panels: (a) observed monthly length frequencies, (b) restructured scores with VBGM cohort curves."""
    R = restructure(lfq["catch"], ma)
    t, mid, C = lfq["t"], lfq["mid"], lfq["catch"]
    gap = np.min(np.diff(np.unique(t))) if len(t) > 1 else 0.08
    x0, x1 = t.min() - 0.6 * gap, t.max() + 0.9 * gap
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(12 if not synthetic else 8.5, 8), sharex=True)
    for ax in (a1, a2):
        if not synthetic:
            shade_closed(ax, x0, x1)
    scC = 0.85 * gap / max(C.max(), 1)
    for j in range(C.shape[1]):
        a1.barh(mid, C[:, j] * scC, left=t[j], height=lfq["bin"] * 0.9, color=C_BAR, lw=0)
    a1.set_ylabel("Curved fork length (cm)"); a1.grid(False)
    a1.set_title("(a) Observed monthly length frequencies (bar length = number of fish)", fontsize=9, loc="left")
    scR = 0.85 * gap / max(np.abs(R).max(), 1e-9)
    for j in range(R.shape[1]):
        pos_, neg_ = R[:, j] > 0, R[:, j] < 0
        a2.barh(mid[pos_], R[pos_, j] * scR, left=t[j], height=lfq["bin"] * 0.9, color="#0b0b0b", lw=0)
        a2.barh(mid[neg_], -R[neg_, j] * scR, left=t[j], height=lfq["bin"] * 0.9, color="#c9c8c2", lw=0)
    tt = np.linspace(x0, x1, 800)
    for yb in range(int(np.floor(t.min())) - 15, int(np.floor(t.max())) + 2):
        tb = yb + f["t_anchor"]
        L = np.where(tt > tb, f["Linf"] * (1 - np.exp(-f["K"] * (tt - tb))), np.nan)
        a2.plot(tt, L, color="#eb6834", lw=1.4)
    a2.set_ylim(lfq["edges"][0], lfq["edges"][-1]); a2.set_xlim(x0, x1)
    a2.set_ylabel("Curved fork length (cm)"); a2.grid(False)
    a2.set_title("(b) Restructured frequencies (black = peaks, grey = troughs) and fitted VBGM cohort curves",
                 fontsize=9, loc="left")
    if synthetic:
        a2.set_xticks(t); a2.set_xticklabels(pd.to_datetime(lfq["dates"]).strftime("%b")); a2.set_xlabel("Month (all years pooled)")
    else:
        yrs = np.arange(np.ceil(x0), np.floor(x1) + 1)
        a2.set_xticks(yrs); a2.set_xticklabels([str(int(y)) for y in yrs]); a2.set_xlabel("Year (grey bands: June-July closed season)")
    fig.suptitle(f"{title}\nLinf = {f['Linf']:.1f} cm, K = {f['K']:.3f} /yr, t_anchor = {f['t_anchor']:.2f}, "
                 f"φ′ = {f['phi_prime']:.2f}, Rn = {f['Rn']:.3f}", fontsize=10)
    fig.tight_layout()
    savefig(fig, fname)

plot_lfq_fit(lfqA, fSel, f"ELEFAN, all individuals - {labSel}  " + ("[used for mortality and Froese indicators]" if ELEFAN_DOWNSTREAM
             else "[mortality and Froese use Kaymaram et al. (2014) growth: K not identifiable here]"),
             "G_F01a_elefan_lfq_used_run")
if fOther is not None:
    plot_lfq_fit(lfqA, fOther, f"ELEFAN, all individuals - run {runOther} (comparison)", "G_F01b_elefan_lfq_comparison_run")
if fC:
    plot_lfq_fit(lfqC, fC, "ELEFAN, months pooled over 2012-2018 (Aug -> May)", "G_F02_elefan_months_pooled", synthetic=True)

# ---- G_F03 estimates by group, with sections, bootstrap CIs and the Oman Sea reference range
SECTIONS = [("All individuals", lambda r: r["run"].isin(["A", "B", "C", "D"])),
            ("Fishing season", lambda r: r["group"] == "fishing season"),
            ("Calendar year", lambda r: r["group"] == "calendar year"),
            ("Fishing method", lambda r: r["group"].astype(str).str.startswith("fishing method")),
            ("Province", lambda r: r["group"].astype(str).str.startswith("province")),
            ("Maritime zone", lambda r: r["group"].astype(str).str.startswith("maritime zone")),
            ("GPS block (2°)", lambda r: r["group"].astype(str).str.startswith("GPS block"))]
RUNLAB = {"A": "A: Linf and K estimated", "B": "B: seasonal VBGM", "C": "C: months pooled", "D": f"D: Linf fixed {LINF_FIXED:.0f} cm"}
rows_, ylab, yhead, y = [], [], [], 0
for name, rule in SECTIONS:
    sub = allr[rule(allr) & allr["K"].notna()]
    if not len(sub):
        continue
    yhead.append((y, name)); y += 1
    for _, r in sub.iterrows():
        rows_.append((y, r)); ylab.append((y, RUNLAB.get(r["run"], str(r["level"])) if name == "All individuals" else str(r["level"])))
        y += 1
    y += 0.4
if rows_:
    H = 0.27 * y + 1.6
    fig, axes = plt.subplots(1, 3, figsize=(12.5, H), sharey=True)
    for ax, p_, xl in zip(axes, ["Linf", "K", "phi_prime"], ["Linf (cm CFL)", "K (per year)", "φ′"]):
        ax.axvspan(*OMAN[p_], color="#e4e3df", zorder=0, lw=0)
        ax.axvline(fSel[p_], color="#eb6834", ls="--", lw=1, zorder=1)
        for yy, r in rows_:
            used = (r["run"] == runSel)
            lim = isinstance(r["note"], str) and "search limit" in r["note"]
            ax.scatter(r[p_], yy, s=34 if used else 22, zorder=3,
                       facecolor="white" if lim else ("#eb6834" if used else C_BAR),
                       edgecolor="#eb6834" if used else C_BAR, linewidth=1.2)
            src = ci if (r["run"] == "A" and bt is not None) else (ciD if (r["run"] == "D" and ciD is not None) else None)
            if src is not None and p_ in src.index and not (r["run"] == "D" and p_ == "Linf"):
                ax.plot([src.loc[p_, "lower_2.5"], src.loc[p_, "upper_97.5"]], [yy, yy], color=ax.collections[-1].get_edgecolor()[0], lw=1.4, zorder=2)
        ax.set_xlabel(xl); ax.grid(axis="y", visible=False)
    axes[0].set_yticks([a for a, _ in ylab], [b for _, b in ylab], fontsize=7)
    for yy, name in yhead:
        axes[0].text(-0.02, yy, name, transform=axes[0].get_yaxis_transform(), ha="right", va="center",
                     fontsize=8, fontweight="bold")
    axes[0].set_ylim(y, -1)
    fig.suptitle(f"VBGM estimates by group  (orange = run {runSel}, {USED_TAG}; bars = bootstrap 95% CI; "
                 "open circle = at search limit; grey band = Oman Sea range)", fontsize=9)
    fig.tight_layout()
    savefig(fig, "G_F03_vbgm_estimates_by_group")

# ---- G_F04 growth curves: used run, comparison run, fishing seasons; age at L50 marked
age = np.linspace(0, 8, 300)
fig, ax = plt.subplots(figsize=(8.5, 5))
seas = allr[(allr["group"] == "fishing season") & allr["K"].notna()]
for _, r in seas.iterrows():
    ax.plot(age, r.Linf * (1 - np.exp(-r.K * (age - t0_pauly(r.Linf, r.K)))), color="#c9daf0", lw=1, zorder=1)
if len(seas):
    ax.plot([], [], color="#c9daf0", lw=1, label=f"fishing seasons (n = {len(seas)})")
if fOther is not None:
    ax.plot(age, fOther["Linf"] * (1 - np.exp(-fOther["K"] * (age - t0_pauly(fOther["Linf"], fOther["K"])))),
            color="#0b0b0b", ls="--", lw=1.4, label=f"run {runOther}: Linf {fOther['Linf']:.0f}, K {fOther['K']:.2f}", zorder=3)
t0s = t0_pauly(fSel["Linf"], fSel["K"])
ax.plot(age, fSel["Linf"] * (1 - np.exp(-fSel["K"] * (age - t0s))), color="#eb6834", lw=2.6,
        label=f"run {runSel} ({USED_TAG}): Linf {fSel['Linf']:.0f}, K {fSel['K']:.2f}", zorder=4)
if L50 < fSel["Linf"]:
    aL50 = t0s - np.log(1 - L50 / fSel["Linf"]) / fSel["K"]
    ax.plot([0, aL50, aL50], [L50, L50, 0], color=C_TEXT2, ls=":", lw=1)
    ax.annotate(f"L50 = {L50:.0f} cm reached at {aL50:.1f} yr", (aL50, L50), xytext=(8, -14), textcoords="offset points", fontsize=8)
pc = np.percentile(d["FL_cm"], [5, 95])
ax.axhspan(*pc, color="#f1f0ec", zorder=0, lw=0)
ax.text(7.9, pc[1] - 3, "5-95% of observed lengths", ha="right", va="top", fontsize=7, color=C_TEXT2)
ax.set_xlabel("Age (years)"); ax.set_ylabel("Curved fork length (cm)"); ax.set_xlim(0, 8); ax.set_ylim(0, None)
ax.set_title("von Bertalanffy growth curves (t0 from Pauly 1979)", fontsize=10)
ax.legend(frameon=False, fontsize=8, loc="lower right")
savefig(fig, "G_F04_vbgm_curves")

# ---- G_F05 K-scan (Linf fixed) with Oman Sea K range and bootstrap CI of K
fig, ax = plt.subplots(figsize=(6.5, 3.8))
ax.axvspan(*OMAN["K"], color="#e4e3df", lw=0, zorder=0, label="Oman Sea K range")
if ciD is not None:
    ax.axvspan(ciD.loc["K", "lower_2.5"], ciD.loc["K", "upper_97.5"], color="#fbe3d8", lw=0, zorder=0, label="bootstrap 95% CI")
ax.plot(ks["K"], ks["Rn"], color=C_BAR, lw=1.8, zorder=2)
kb = ks.loc[ks["Rn"].idxmax()]
ax.scatter([kb.K], [kb.Rn], color="#eb6834", zorder=3)
ax.annotate(f"K = {kb.K:.2f}", (kb.K, kb.Rn), xytext=(6, -12), textcoords="offset points", fontsize=8)
ax.set_xlabel("K (per year)"); ax.set_ylabel("Rn (best t_anchor)")
ax.set_title(f"K-scan with Linf fixed at {LINF_FIXED:.0f} cm", fontsize=10); ax.legend(frameon=False, fontsize=8)
savefig(fig, "G_F05_K_scan")

# ---- G_F06 bootstrap: (a) Linf-K for run A with φ′ isolines, (b) K distribution with Linf fixed
if bt is not None:
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2))
    a1.scatter(bt["Linf"], bt["K"], s=12, color="#9fc2ea", edgecolor="none", label="bootstrap fits (run A)")
    a1.scatter([fA["Linf"]], [fA["K"]], s=55, color="#0b0b0b", zorder=3, label="run A, full data")
    Lg = np.linspace(bt["Linf"].min() - 5, bt["Linf"].max() + 5, 100)
    phq = np.quantile(bt["phi_prime"], [0.025, 0.5, 0.975])
    for ph in phq:
        a1.plot(Lg, 10 ** (ph - 2 * np.log10(Lg)), color=C_TEXT2, lw=0.8, ls=":")
    a1.plot([], [], color=C_TEXT2, lw=0.8, ls=":", label=f"φ′ 2.5 / 50 / 97.5% = {phq[0]:.2f} / {phq[1]:.2f} / {phq[2]:.2f}")
    a1.add_patch(plt.Rectangle((OMAN["Linf"][0], OMAN["K"][0]), np.diff(OMAN["Linf"])[0], np.diff(OMAN["K"])[0],
                               fill=False, ec="#eb6834", lw=1.2, label="Oman Sea range"))
    a1.set_ylim(min(bt["K"].min(), OMAN["K"][0]) * 0.9, max(bt["K"].max(), OMAN["K"][1]) * 1.1)
    a1.set_xlabel("Linf (cm CFL)"); a1.set_ylabel("K (per year)"); a1.legend(frameon=False, fontsize=7, loc="upper right")
    a1.set_title("(a) Linf and K trade off; φ′ is stable", fontsize=9, loc="left")
    a2.hist(btD["K"], bins=20, color="#9fc2ea", edgecolor="white")
    for v_, ls_ in [(ciD.loc["K", "lower_2.5"], ":"), (ciD.loc["K", "upper_97.5"], ":"), (fD["K"], "-")]:
        a2.axvline(v_, color="#eb6834", ls=ls_, lw=1.4)
    a2.set_xlabel("K (per year)"); a2.set_ylabel("Bootstrap fits")
    a2.set_title(f"(b) K with Linf fixed at {LINF_FIXED:.0f} cm: {fD['K']:.3f} "
                 f"(95% CI {ciD.loc['K', 'lower_2.5']:.3f}-{ciD.loc['K', 'upper_97.5']:.3f})", fontsize=9, loc="left")
    fig.tight_layout()
    savefig(fig, "G_F06_bootstrap")

# ---- G_F07 Rn response surface
fig, ax = plt.subplots(figsize=(7, 5))
m = ax.pcolormesh(L_grid, K_grid, surf, cmap="Blues", shading="nearest")
cb = fig.colorbar(m, ax=ax, shrink=0.85); cb.set_label("Rn (best t_anchor)"); cb.outline.set_visible(False)
ax.contour(L_grid, K_grid, surf, levels=[np.nanmax(surf) * 0.95], colors="#eb6834", linewidths=1)
ax.scatter([fA["Linf"]], [fA["K"]], color="#0b0b0b", s=40, zorder=3, label="run A (Linf, K estimated)")
ax.axvline(LINF_FIXED, color="#0b0b0b", ls="--", lw=1, label=f"run D: Linf fixed {LINF_FIXED:.0f} cm")
ax.add_patch(plt.Rectangle((OMAN["Linf"][0], OMAN["K"][0]), np.diff(OMAN["Linf"])[0], np.diff(OMAN["K"])[0],
                           fill=False, ec="#eb6834", lw=1.4, ls="-", label="Oman Sea range"))
ax.set_xlabel("Linf (cm CFL)"); ax.set_ylabel("K (per year)"); ax.grid(False)
ax.set_title("ELEFAN score surface: the ridge shows Linf and K trading off\n(orange contour = within 5% of the best score)", fontsize=10)
ax.legend(frameon=True, framealpha=0.9, fontsize=7, loc="upper right")
savefig(fig, "G_F07_Rn_response_surface")

# ---- G_F08 sensitivity: class width x moving average
sens = allr[(allr["run"] == "H") & allr["K"].notna() & allr["level"].astype(str).str.startswith("bin")].copy()
if len(sens):
    sens["bin"] = sens["level"].str.extract(r"bin (\d+)").astype(int)[0]
    sens["ma"] = sens["level"].str.extract(r"MA (\d+)").astype(int)[0]
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.2))
    for ax, p_, fmt in zip(axes, ["Linf", "K", "phi_prime"], ["{:.0f}", "{:.2f}", "{:.2f}"]):
        tab_ = sens.pivot(index="bin", columns="ma", values=p_)
        im = ax.imshow(tab_.values, cmap="Blues", aspect="auto")
        for i in range(tab_.shape[0]):
            for j in range(tab_.shape[1]):
                v_ = tab_.values[i, j]
                ax.text(j, i, fmt.format(v_), ha="center", va="center", fontsize=8,
                        color="white" if v_ > np.nanmean(tab_.values) + 0.5 * np.nanstd(tab_.values) else "#0b0b0b")
        ax.set_xticks(range(tab_.shape[1]), [f"MA {c}" for c in tab_.columns])
        ax.set_yticks(range(tab_.shape[0]), [f"{b} cm" for b in tab_.index])
        ax.set_title({"Linf": "Linf (cm)", "K": "K (per year)", "phi_prime": "φ′"}[p_], fontsize=9); ax.grid(False)
    fig.suptitle("Sensitivity of ELEFAN to length-class width and moving-average span (Linf and K estimated)", fontsize=10)
    fig.tight_layout()
    savefig(fig, "G_F08_sensitivity_bin_MA")

# ---- G_F09 leave-one-vessel-out: K of the used run (D) and φ′ of run A
jkD = allr[(allr["run"] == "GD") & allr["K"].notna()].copy()
jkA = allr[(allr["run"] == "G") & allr["K"].notna()].copy()
if len(jkD) > 2 and len(jkA) > 2:
    for j_ in (jkD, jkA):
        j_["vessel"] = j_["level"].str.replace("without ", "", regex=False)
    order_ = jkD.sort_values("K")["vessel"].tolist()
    jkD = jkD.set_index("vessel").loc[order_]; jkA = jkA.set_index("vessel").reindex(order_)
    fig, axes = plt.subplots(1, 2, figsize=(10, 0.22 * len(order_) + 1.8), sharey=True)
    for ax, src_, p_, full_, xl, col_ in [(axes[0], jkD, "K", fD["K"], f"K (per year), Linf fixed {LINF_FIXED:.0f} cm (run D)", "#eb6834"),
                                          (axes[1], jkA, "phi_prime", fA["phi_prime"], "φ′ (run A)", C_BAR)]:
        ax.scatter(src_[p_], range(len(order_)), s=18, color=col_, zorder=3)
        ax.axvline(full_, color="#0b0b0b", ls="--", lw=1)
        if p_ == "K" and ciD is not None:
            ax.axvspan(ciD.loc["K", "lower_2.5"], ciD.loc["K", "upper_97.5"], color="#fbe3d8", lw=0, zorder=0)
        ax.set_xlabel(xl); ax.grid(axis="y", visible=False)
    axes[0].set_yticks(range(len(order_)), order_, fontsize=7)
    fig.suptitle("Leave-one-vessel-out: estimate when each vessel is removed\n(dashed = all vessels; shaded = bootstrap 95% CI)", fontsize=10)
    fig.tight_layout()
    savefig(fig, "G_F09_leave_one_vessel_out")

print("\nDone. Main estimate -> tables/G00_vbgm_main_parameters.csv (scripts 09, 10 and 11 read it).")
