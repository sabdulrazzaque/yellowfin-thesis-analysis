"""
07_growth_vbgm.py  -  Section 3.6.3  von Bertalanffy growth model (VBGM) by ELEFAN, in Python
Run after 01. No R needed (uses elefan_py.py in the same folder).

Runs (all in tables/G01_vbgm_all_runs.csv):
  A  all individuals, full monthly series Aug 2012 - May 2018 (Linf, K estimated) -> tables/G00_vbgm_main_parameters.csv
  B  all individuals, seasonal VBGM (C, ts)
  C  all individuals, months pooled over years (one Aug -> May sequence) = month effect
  D  all individuals, Linf fixed (LINF_FIXED) -> K;  plus K-scan (Rn vs K)   (main ELEFAN fit; sensitivity in 09 and 10)
  Growth used by 09 and 10 = GROWTH_FOR_DOWNSTREAM in cbop_config.py (default "published": Farley et al. 2023, IOTC otoliths),
  because K is not identifiable from these length frequencies (see G_F05, G_F06, G_F09).
  E  by fishing season (Aug-May) and by calendar year
  F  by vessel                         INDICATIVE (growth is a stock property)
  G  leave-one-vessel-out jackknife    does any single vessel drive Linf / K? (run A and run D)
  L  by location (GPS): province (Sindh / Balochistan), maritime zone (internal waters, 12 nm, 24 nm, EEZ,
     extended continental shelf, high seas; plus EEZ combined and beyond-200-nm combined),
     and 2° x 2° GPS blocks             INDICATIVE, same reason as vessels
  H  sensitivity: class width 2, 3, 5 cm recorded (1.87, 2.80, 4.66 cm FL) x moving-average span 5, 7, 9; LFQ raised by TN_Count
     (2 and 3 cm classes are distorted when lengths are rounded to 0/5: see digit preference, QC_05)
  Months with fewer than MIN_FISH_PER_MONTH_LFQ (30) measured fish are excluded (tables/G10).
  I  bootstrap 95% CI (fish resampled within months) for run A and run D + stability over 5 random seeds
  J  ELEFAN score (Rn) surface over Linf x K      K  length-at-age table, age at L50
Figures: G_F01a/b observed + restructured LFQ with cohort curves (used run / comparison run), G_F02 months pooled,
  G_F03 estimates by group (CIs, Oman Sea range), G_F04 growth curves, G_F05 K-scan, G_F06 bootstrap,
  G_F07 Rn surface, G_F08 class width x MA sensitivity, G_F09 leave-one-vessel-out
Tables: G00 main parameters, G01 all runs, G02 K-scan (Linf fixed), G03/G03b bootstrap CI and raw values,
  G03c seed stability, G03d/G03e bootstrap with Linf fixed, G04 leave-one-vessel-out,
  G06 fish per GPS block, G07 fish per maritime zone, G08 Rn surface, G09 length at age, G10 months used
Groups are fitted only if they have >= MIN_MONTHS months with >= MIN_FISH_MONTH fish and >= MIN_FISH fish.

Validation (simulated data, known Linf 175 cm, K 0.5): phi' recovered within 0.03; with Linf fixed,
K recovered within 0.02; with Linf free, Linf and K trade off (the known ELEFAN limitation) -> report
phi' and the Linf-fixed K alongside the free estimate.
Weighting: ELEFAN runs A-G use the unweighted monthly length frequencies (raising by catch adds noise to the modal
  structure that ELEFAN scores); run H repeats run A on the catch-weighted LFQ. Growth is exploratory either way,
  and mortality/Froese use published growth (GROWTH_FOR_DOWNSTREAM).
"""
import importlib, cbop_config, elefan_py
importlib.reload(cbop_config); importlib.reload(elefan_py)    # always use the latest versions (Jupyter caches modules)
from cbop_config import *
from elefan_py import make_lfq, fit_elefan, Scorer, restructure, cohort_lengths, k_scan, bootstrap_lfq, t0_pauly, fit_many
import time as _time
_T0 = _time.time()

# ------------------------------------------------------------------ settings  [CONFIRM against Chapter 3]
BIN_MAIN, MA_MAIN = BIN_WIDTH, 5          # length classes = recorded 5 cm classes in FL (4.66 cm; cbop_config.py)
BOUNDS = {"Linf": (130, 205), "K": (0.10, 1.50), "t_anchor": (0, 1), "C": (0, 1), "ts": (0, 1)}
# LINF_FIXED comes from cbop_config.py: 177 cm FL (Oman Sea centre), used as published
GA_MAIN = dict(maxiter=150, popsize=30)       # the four main runs A-D
GA_FAST = dict(maxiter=60, popsize=15)        # group, vessel, location and sensitivity runs (indicative)
GA_BOOT = dict(maxiter=60, popsize=15)        # bootstrap fits (many fits; started from the same search space)
MIN_MONTHS, MIN_FISH_MONTH, MIN_FISH = 4, 10, 100
GPS_BLOCK_DEG = 2.0
N_BOOT = 100                 # bootstrap resamples per run (A and D). 100 is enough for 95% intervals of an
                             # exploratory fit; 200 doubles the time. Fits run on several cores (fit_many).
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
    lfq = make_lfq(sub, bin_w, synthetic=synthetic, weight_col=weight_col, origin=CLASS_ORIGIN)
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
print(f"[{(_time.time() - _T0) / 60:.1f} min] " "A  all individuals")
fA, lfqA = run_fit(d, "A", "all individuals", "Aug 2012 - May 2018", ga=GA_MAIN, check=False,
                  note="Linf and K estimated" + (" | used by 09, 10" if GROWTH_FOR_DOWNSTREAM == "free" else ""))
main = pd.DataFrame([{"Linf": fA["Linf"], "K": fA["K"], "t_anchor": fA["t_anchor"], "phi_prime": fA["phi_prime"],
                      "t0_Pauly1979": t0_pauly(fA["Linf"], fA["K"]), "Rn": fA["Rn"], "bin_cm": BIN_MAIN,
                      "MA": MA_MAIN, "n_fish": len(d)}])
main.round(4).to_csv(TAB_DIR / "G00_vbgm_main_parameters.csv", index=False)   # read by scripts 09, 10 and 11

# ================================================================== B, C, D
if RUN["seasonal"]:
    print(f"[{(_time.time() - _T0) / 60:.1f} min] " "B  seasonal VBGM")
    run_fit(d, "B", "all individuals", "seasonal VBGM (C, ts)", seasonal=True, ga=GA_MAIN, check=False)
print(f"[{(_time.time() - _T0) / 60:.1f} min] " "C  months pooled over years")
fC, lfqC = run_fit(d, "C", "all individuals", "months pooled (Aug->May)", synthetic=True, ga=GA_MAIN, check=False)
print(f"[{(_time.time() - _T0) / 60:.1f} min] " "D  Linf fixed")
fD, _ = run_fit(d, "D", "all individuals", f"Linf fixed at {LINF_FIXED:.0f} cm", fixed={"Linf": LINF_FIXED},
                ga=GA_MAIN, check=False, note="used by 09, 10" if GROWTH_FOR_DOWNSTREAM == "linf_fixed" else "")
ks = k_scan(lfqA, LINF_FIXED, MA=MA_MAIN)
save_table(ks.round(4), "G02_K_scan_Linf_fixed", index=False)

# ================================================================== E  fishing season, calendar year
if RUN["groups"]:
    print(f"[{(_time.time() - _T0) / 60:.1f} min] " "E  fishing season / calendar year")
    for s_ in sorted(d["fishing_season"].unique()):
        run_fit(d[d["fishing_season"] == s_], "E", "fishing season", s_)
    for y in sorted(d["year"].unique()):
        run_fit(d[d["year"] == y], "E", "calendar year", int(y))

    print(f"[{(_time.time() - _T0) / 60:.1f} min] " "E  fishing method (indicative)")
    for m in d["Fishing_Method"].astype(str).str.strip().value_counts().index:
        run_fit(d[d["Fishing_Method"].astype(str).str.strip() == m], "E", "fishing method (indicative)", m)

# ================================================================== F, G  vessels
if RUN["vessels"]:
    print(f"[{(_time.time() - _T0) / 60:.1f} min] " "F  by vessel (indicative)")
    for v in sorted(d["Reg_no"].unique()):
        run_fit(d[d["Reg_no"] == v], "F", "vessel (indicative)", v)
if RUN["jackknife"] and d["Reg_no"].nunique() > 2:
    print(f"[{(_time.time() - _T0) / 60:.1f} min] " "G  leave one vessel out")
    for v in sorted(d["Reg_no"].unique()):
        run_fit(d[d["Reg_no"] != v], "G", "leave one vessel out", f"without {v}", check=False)
        run_fit(d[d["Reg_no"] != v], "GD", f"leave one vessel out, Linf fixed {LINF_FIXED:.0f}", f"without {v}",
                check=False, fixed={"Linf": LINF_FIXED})

# ================================================================== L  location (GPS)
if RUN["location"]:
    print(f"[{(_time.time() - _T0) / 60:.1f} min] " "L  location (GPS)")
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
    print(f"[{(_time.time() - _T0) / 60:.1f} min] " "H  sensitivity: class width x MA")
    for bw in [2, 3, 5]:                                  # recorded class widths, converted to FL (class_width)
        for ma in [5, 7, 9]:
            run_fit(d, "H", "sensitivity", f"bin {bw} cm recorded ({class_width(bw):.2f} cm FL), MA {ma}",
                    bin_w=class_width(bw), ma=ma, check=False,
                    note="" if bw == 5 else "lengths rounded to 0/5 fall in alternate classes: unreliable")

    # up to 3 fish measured at random per record: raise each fish to the record's TN_Count (catch-weighted LFQ)
    run_fit(d, "H", "sensitivity", "raised by TN_Count (weighted LFQ)", check=False, weight_col="raise_w")

# ------------------------------------------------------------------ save all runs
cols = ["run", "group", "level", "n_fish", "n_months", "months_with_10_fish", "length_range", "bin_cm", "MA",
        "Linf", "K", "t_anchor", "C", "ts", "phi_prime", "Rn", "note"]
allr = pd.DataFrame(runs).reindex(columns=cols)
# plausibility against published yellowfin growth (phi_prime in straight-FL units, as published)
allr["phi_prime_SFL"] = np.log10(allr["K"]) + 2 * np.log10(allr["Linf"])
allr["plausible"] = np.where(allr["K"].isna(), "",
                             np.where((allr["K"] <= K_MAX_PLAUSIBLE) & allr["phi_prime_SFL"].between(*PHI_PRIME_PLAUSIBLE_SFL),
                                      "yes", f"NO (K > {K_MAX_PLAUSIBLE} or phi_prime outside "
                                             f"{PHI_PRIME_PLAUSIBLE_SFL[0]}-{PHI_PRIME_PLAUSIBLE_SFL[1]}); not used"))
save_table(allr.round(4), "G01_vbgm_all_runs", index=False)
print("   ELEFAN runs judged implausible:", int(allr["plausible"].str.startswith("NO").sum()), "of", int(allr["K"].notna().sum()))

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
def _plaus(f_):
    if f_ is None or not np.isfinite(f_.get("K", np.nan)) or not np.isfinite(f_.get("Linf", np.nan)):
        return False
    ph_ = np.log10(f_["K"]) + 2 * np.log10(f_["Linf"])
    return f_["K"] <= K_MAX_PLAUSIBLE and PHI_PRIME_PLAUSIBLE_SFL[0] <= ph_ <= PHI_PRIME_PLAUSIBLE_SFL[1]
USE_D = (GROWTH_FOR_DOWNSTREAM in ("linf_fixed", "published")) and fD is not None and (_plaus(fD) or not _plaus(fA))
if fD is not None and not _plaus(fD) and _plaus(fA):
    print("   run D is implausible (K or phi_prime); run A is shown as the main ELEFAN fit")
ELEFAN_DOWNSTREAM = GROWTH_FOR_DOWNSTREAM != "published"      # False: 09/10 use published growth
USED_TAG = "used" if ELEFAN_DOWNSTREAM else "exploratory ELEFAN fit"
_GLAB = {"A": "Linf and K estimated", "D": f"Linf fixed at {LINF_FIXED:.0f} cm"}


def _fit_title(f_, run_):
    """Short figure title (fits the on-figure limit, so nothing is cut): run, settings, and whether it is used."""
    if not _plaus(f_):
        return f"ELEFAN run {run_} with {_GLAB.get(run_, '')} gives implausible K {f_['K']:.2f} and is not used"
    return f"ELEFAN run {run_} with {_GLAB.get(run_, '')} on all individuals: Linf {f_['Linf']:.0f} cm, K {f_['K']:.2f}"
fSel, runSel = (fD, "D") if USE_D else (fA, "A")
labSel = f"Linf fixed at {LINF_FIXED:.0f} cm (run D)" if USE_D else "Linf and K estimated (run A)"
fOther, runOther = (fA, "A") if USE_D else (fD, "D")
OMAN = {"Linf": tuple(OMAN_RANGE_SFL["Linf"]), "K": OMAN_RANGE_SFL["K"]}  # Oman Sea range, Linf FL
OMAN["phi_prime"] = (np.log10(OMAN["K"][0]) + 2 * np.log10(OMAN["Linf"][0]),
                     np.log10(OMAN["K"][1]) + 2 * np.log10(OMAN["Linf"][1]))

# ================================================================== I  bootstrap (both runs) + seed stability
bt, btD, ciD = None, None, None
if RUN["bootstrap"]:
    print(f"[{(_time.time() - _T0) / 60:.1f} min] " f"I  bootstrap ({N_BOOT} resamples, run A and run D)")
    rng = np.random.default_rng(2024)
    lbs = [bootstrap_lfq(lfqA, rng) for i in range(N_BOOT)]
    jobs = ([(lb, dict(MA=MA_MAIN, bounds=BOUNDS, seed=i + 1, **GA_BOOT)) for i, lb in enumerate(lbs)] +
            [(lb, dict(MA=MA_MAIN, bounds=BOUNDS, fixed={"Linf": LINF_FIXED}, seed=i + 1, **GA_BOOT))
             for i, lb in enumerate(lbs)])
    res_ = fit_many(jobs, label="bootstrap fits")
    boots = [{k: f[k] for k in ["Linf", "K", "t_anchor", "phi_prime", "Rn"]} for f in res_[:N_BOOT]]
    bootsD = [{k: f[k] for k in ["K", "t_anchor", "phi_prime", "Rn"]} for f in res_[N_BOOT:]]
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
    res_s = fit_many([(lfqA, dict(MA=MA_MAIN, bounds=BOUNDS, seed=s_, **GA_MAIN)) for s_ in range(1, 6)], label="seed fits")
    seeds = pd.DataFrame([{**{"seed": s_}, **{k: v for k, v in f_.items() if k in ["Linf", "K", "t_anchor", "phi_prime", "Rn"]}}
                          for s_, f_ in zip(range(1, 6), res_s)])
    save_table(seeds.round(4), "G03c_vbgm_seed_stability", index=False)

# ================================================================== J  Rn response surface (Linf x K)
print(f"[{(_time.time() - _T0) / 60:.1f} min] " "J  Rn response surface")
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
    a1.set_ylabel("Fork length (cm)"); a1.grid(False)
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
        a2.plot(tt, L, color="#f28e5b", lw=1.4)
    a2.set_ylim(lfq["edges"][0], lfq["edges"][-1]); a2.set_xlim(x0, x1)
    a2.set_ylabel("Fork length (cm)"); a2.grid(False)
    a2.set_title("(b) Restructured frequencies (black = peaks, grey = troughs) and fitted VBGM cohort curves",
                 fontsize=9, loc="left")
    if synthetic:
        a2.set_xticks(t); a2.set_xticklabels(pd.to_datetime(lfq["dates"]).strftime("%b")); a2.set_xlabel("Month (all years pooled)")
    else:
        yrs = np.arange(np.ceil(x0), np.floor(x1) + 1)
        a2.set_xticks(yrs); a2.set_xticklabels([str(int(y)) for y in yrs]); a2.set_xlabel("Year (grey bands: June-July closed season)")
    print(f"   {fname}: Linf = {f['Linf']:.1f} cm, K = {f['K']:.3f} /yr, t_anchor = {f['t_anchor']:.2f}, "
          f"phi' = {f['phi_prime']:.2f}, Rn = {f['Rn']:.3f}")
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    savefig(fig, fname)

plot_lfq_fit(lfqA, fSel, _fit_title(fSel, runSel), "G_F01a_elefan_lfq_used_run")
if fOther is not None:
    plot_lfq_fit(lfqA, fOther, _fit_title(fOther, runOther), "G_F01b_elefan_lfq_comparison_run")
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
for r_, f_ in (("A", fA), ("D", fD)):
    if f_ is not None and not _plaus(f_):
        RUNLAB[r_] += " (implausible)"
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
    H = 0.24 * y + 1.6
    # one panel: K by group (Linf and φ′ by group are in tables G01-G02); K is the parameter in question
    fig, ax0 = plt.subplots(figsize=(7.5, H))
    axes = [ax0]
    for ax, p_, xl in zip(axes, ["K"], ["K (per year)"]):
        ax.axvspan(*OMAN[p_], color="#e4e3df", zorder=0, lw=0)
        ax.axvline(fSel[p_], color="#f28e5b", ls="--", lw=1, zorder=1)
        _Kpub = AGE_GROWTH_SFL[AGE_GROWTH_MAIN][1]               # K of the published growth used in the thesis
        ax.axvline(_Kpub, color=GROWTH_STYLE.get(AGE_GROWTH_MAIN, {}).get("color", "#a07cc5"), lw=1.6, zorder=1)
        for yy, r in rows_:
            used = (r["run"] == runSel)
            lim = isinstance(r["note"], str) and "search limit" in r["note"]
            if not _plaus(dict(K=r["K"], Linf=r["Linf"])):        # K > 1 or φ′ outside 3.80-4.40: marked, never used
                ax.scatter(r[p_], yy, s=30, marker="x", color="#8a8984", zorder=3, linewidth=1.3)
            else:
                ax.scatter(r[p_], yy, s=34 if used else 22, zorder=3,
                           facecolor="white" if lim else ("#f28e5b" if used else C_BAR),
                           edgecolor="#f28e5b" if used else C_BAR, linewidth=1.2)
            src = ci if (r["run"] == "A" and bt is not None) else (ciD if (r["run"] == "D" and ciD is not None) else None)
            if src is not None and p_ in src.index and not (r["run"] == "D" and p_ == "Linf"):
                ax.plot([src.loc[p_, "lower_2.5"], src.loc[p_, "upper_97.5"]], [yy, yy], color=ax.collections[-1].get_edgecolor()[0], lw=1.4, zorder=2)
        ax.set_xlabel(xl); ax.grid(axis="y", visible=False)
    ytk_ = [(a, b) for a, b in ylab] + [(a, n_.upper()) for a, n_ in yhead]
    ax0.set_yticks([a for a, _ in ytk_], [b for _, b in ytk_], fontsize=8)
    heads_ = {n_.upper() for _, n_ in yhead}
    for t_ in ax0.get_yticklabels():                     # group headings in bold capitals
        if t_.get_text() in heads_:
            t_.set_fontweight("bold"); t_.set_fontsize(7.5)
    ax0.set_ylim(y, -1)
    from matplotlib.lines import Line2D as _L
    from matplotlib.patches import Patch as _P
    ax0.legend(handles=[_L([], [], marker="o", ls="", color="#f28e5b", label=f"run {runSel} ({USED_TAG}), 95% CI"),
                        _L([], [], color=GROWTH_STYLE.get(AGE_GROWTH_MAIN, {}).get("color", "#a07cc5"), lw=1.6,
                           label=f"{AGE_GROWTH_MAIN.split(',')[0]}: growth used in this thesis"),
                        _L([], [], marker="o", ls="", color=C_BAR, label="group fits (indicative)"),
                        _L([], [], marker="x", ls="", color="#8a8984", label="implausible (K > 1 or φ′ outside 3.8-4.4)"),
                        _L([], [], marker="o", ls="", mfc="white", mec=C_BAR, label="at search limit"),
                        _P(color="#e4e3df", label="Oman Sea range")],
               loc="upper center", bbox_to_anchor=(0.5, -0.06 * 18 / max(H, 4)), ncol=2, fontsize=8, frameon=False)
    ax0.set_title("ELEFAN estimates of K by group")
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
            color="#0b0b0b", ls="--", lw=1.4, label=f"run {runOther}: Linf {fOther['Linf']:.0f}, K {fOther['K']:.2f}"
            + ("" if _plaus(fOther) else " (implausible, not used)")
            + (" (Linf at search limit)" if fOther.get("at_search_limit") and runOther == "A" else ""), zorder=3)
t0s = t0_pauly(fSel["Linf"], fSel["K"])
ax.plot(age, fSel["Linf"] * (1 - np.exp(-fSel["K"] * (age - t0s))), color="#f28e5b", lw=2.6,
        label=f"run {runSel} ({USED_TAG}): Linf {fSel['Linf']:.0f}, K {fSel['K']:.2f}"
        + (" (Linf at search limit)" if fSel.get("at_search_limit") and runSel == "A" else ""), zorder=4)
# age at L50 from the growth curve used downstream (published, AGE_GROWTH_MAIN), not from the exploratory ELEFAN fit
Lm_, Km_, tm_ = AGE_GROWTH_SFL[AGE_GROWTH_MAIN]
tm_ = tm_ if tm_ is not None else t0_pauly(Lm_, Km_)
if L50_SFL < Lm_:
    aL50 = tm_ - np.log(1 - L50_SFL / Lm_) / Km_
    ax.plot([0, aL50, aL50], [L50, L50, 0], color=C_TEXT2, ls=":", lw=1,
            label=f"L50 ({L50:.1f} cm FL, Zudaire et al. 2022) reached at {aL50:.1f} yr, {AGE_GROWTH_MAIN.split(' et al')[0]} curve")
# published curves used elsewhere (07b, 09, 10), for comparison with the ELEFAN fits (all FL)
for nm_, (Ls_, Ks_, ts_) in AGE_GROWTH_SFL.items():
    if nm_ == AGE_GROWTH_MAIN or "IOTC" in nm_ or "Kaymaram" in nm_:
        ts_ = ts_ if ts_ is not None else t0_pauly(Ls_, Ks_)
        ax.plot(age, np.maximum(Ls_ * (1 - np.exp(-Ks_ * (age - ts_))), 0), lw=1.8,
                **GROWTH_STYLE.get(nm_, dict(color=C_TEXT2, ls="-")),
                label=nm_.split(",")[0] + (": growth used in this thesis" if nm_ == AGE_GROWTH_MAIN and "IOTC" in nm_ else
                                           ": growth used in this thesis" if nm_ == AGE_GROWTH_MAIN else ", IOTC otoliths" if "IOTC" in nm_
                                           else ", Oman Sea"), zorder=5 if nm_ == AGE_GROWTH_MAIN else 3)
pc = np.percentile(d["FL_cm"], [5, 95])
ax.axhspan(*pc, color="#f1f0ec", zorder=0, lw=0, label="5-95% of observed lengths")
ax.set_xlabel("Age (years)"); ax.set_ylabel("Fork length (cm)"); ax.set_xlim(0, 8); ax.set_ylim(0, None)
ax.set_title("von Bertalanffy growth curves")
legend_outside(ax, loc="lower right", fontsize=7.5)          # inside the plot, below the curves
savefig(fig, "G_F04_vbgm_curves")

# ---- G_F05 K-scan (Linf fixed) with Oman Sea K range and bootstrap CI of K
fig, ax = plt.subplots(figsize=(6.5, 3.8))
if ciD is not None:
    ax.axvspan(ciD.loc["K", "lower_2.5"], ciD.loc["K", "upper_97.5"], color="#fbe3d8", lw=0, zorder=0, label="bootstrap 95% CI of K")
ax.axvspan(*OMAN["K"], facecolor="none", edgecolor="#8a8984", hatch="///", lw=0.6, zorder=0.5, label="Oman Sea K range")
ax.plot(ks["K"], ks["Rn"], color=C_BAR, lw=1.8, zorder=2)
kb = ks.loc[ks["Rn"].idxmax()]
ax.scatter([kb.K], [kb.Rn], color="#f28e5b", zorder=3)
ax.annotate(f"highest score: K = {kb.K:.2f}", (kb.K, kb.Rn), xytext=(8, -4), textcoords="offset points", fontsize=8,
            va="top", bbox=TXT_BOX)
ax.set_xlabel("K (per year)"); ax.set_ylabel("Rn (best t_anchor)")
ax.set_title(f"K-scan with Linf fixed at {LINF_FIXED:.0f} cm (run D" + ("" if _plaus(fD) else "; implausible, not used") + ")", fontsize=10); ax.legend(frameon=False, fontsize=8)
savefig(fig, "G_F05_K_scan")

# ---- G_F06 bootstrap: (a) Linf-K for run A with φ′ isolines, (b) K distribution with Linf fixed
if bt is not None:
    # one panel: bootstrap distribution of K with Linf fixed (the Linf-K trade-off of run A is shown by G_F07;
    # the run A bootstrap is in tables G03 and G03b)
    fig, a2 = plt.subplots(figsize=(7, 4))
    a2.hist(btD["K"], bins=20, color="#bcd7f0", edgecolor="white", label=f"bootstrap fits (n = {len(btD)})")
    a2.axvspan(*OMAN["K"], facecolor="none", edgecolor="#8a8984", hatch="///", lw=0.6, zorder=0, label="Oman Sea K range")
    for v_, ls_, lab_ in [(ciD.loc["K", "lower_2.5"], ":", "bootstrap 95% CI"), (ciD.loc["K", "upper_97.5"], ":", None),
                          (fD["K"], "-", f"run D, full data: K = {fD['K']:.2f}")]:
        a2.axvline(v_, color="#f28e5b", ls=ls_, lw=1.4, label=lab_)
    a2.legend(loc="upper right", fontsize=8.5)
    a2.set_xlabel("K (per year)"); a2.set_ylabel("Bootstrap fits")
    a2.set_title(f"Bootstrap distribution of K (Linf fixed at {LINF_FIXED:.0f} cm FL, run D"
                 + ("" if _plaus(fD) else "; implausible, not used") + ")")
    savefig(fig, "G_F06_bootstrap")

# ---- G_F07 Rn response surface
fig, ax = plt.subplots(figsize=(7, 5))
m = ax.pcolormesh(L_grid, K_grid, surf, cmap=light_cmap("Blues"), shading="nearest")
cb = fig.colorbar(m, ax=ax, shrink=0.85); cb.set_label("Rn (best t_anchor)"); cb.outline.set_visible(False)
ax.contour(L_grid, K_grid, surf, levels=[np.nanmax(surf) * 0.95], colors="#f28e5b", linewidths=1)
ax.scatter([fA["Linf"]], [fA["K"]], color="#0b0b0b", s=40, zorder=3, label="run A (Linf, K estimated)")
ax.axvline(LINF_FIXED, color="#0b0b0b", ls="--", lw=1, label=f"run D: Linf fixed {LINF_FIXED:.0f} cm")
ax.add_patch(plt.Rectangle((OMAN["Linf"][0], OMAN["K"][0]), np.diff(OMAN["Linf"])[0], np.diff(OMAN["K"])[0],
                           fill=False, ec="#f28e5b", lw=1.4, ls="-", label="Oman Sea range"))
ax.set_xlabel("Linf (cm FL)"); ax.set_ylabel("K (per year)"); ax.grid(False)
ax.plot([], [], color="#f28e5b", lw=1, label="within 5% of the best score")
ax.set_title("ELEFAN score surface (Rn) over Linf and K")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, fontsize=8, frameon=False)
savefig(fig, "G_F07_Rn_response_surface")

# ---- G_F08 sensitivity: class width x moving average
sens = allr[(allr["run"] == "H") & allr["K"].notna() & allr["level"].astype(str).str.startswith("bin")].copy()
if len(sens):
    sens["bin"] = sens["level"].str.extract(r"bin (\d+)").astype(int)[0]
    sens["ma"] = sens["level"].str.extract(r"MA (\d+)").astype(int)[0]
    fig, ax = plt.subplots(figsize=(5.5, 3.6))          # one panel: K (Linf and φ′ are in table G05)
    tab_ = sens.pivot(index="bin", columns="ma", values="K")
    ax.imshow(tab_.values, cmap=light_cmap("Blues"), aspect="auto")
    for i in range(tab_.shape[0]):
        for j in range(tab_.shape[1]):
            ax.text(j, i, f"{tab_.values[i, j]:.2f}", ha="center", va="center", fontsize=9, color="#0b0b0b")
    ax.set_xticks(range(tab_.shape[1]), [f"{c}" for c in tab_.columns])
    ax.set_yticks(range(tab_.shape[0]), [f"{b}" for b in tab_.index])
    ax.set_xlabel("Moving-average span (length classes)"); ax.set_ylabel("Length-class width (cm, recorded classes)"); ax.grid(False)
    ax.set_title("Sensitivity of the ELEFAN K estimate (per year)")
    savefig(fig, "G_F08_sensitivity_bin_MA")

# ---- G_F09 leave-one-vessel-out: K of the used run (D) and φ′ of run A
jkD = allr[(allr["run"] == "GD") & allr["K"].notna()].copy()
jkA = allr[(allr["run"] == "G") & allr["K"].notna()].copy()
if len(jkD) > 2 and len(jkA) > 2:
    for j_ in (jkD, jkA):
        j_["vessel"] = j_["level"].str.replace("without ", "", regex=False)
    # the run shown everywhere as the ELEFAN result (run A unless run D is plausible and chosen)
    jkU, fU, ciU = (jkD, fD, ciD) if runSel == "D" else (jkA, fA, (ci if bt is not None else None))
    order_ = jkU.sort_values("K")["vessel"].tolist()
    jkU = jkU.set_index("vessel").loc[order_]
    fig, ax = plt.subplots(figsize=(6.5, 0.32 * len(order_) + 1.6))     # one panel: K (Linf and φ′ in table G04/G09)
    if ciU is not None and "K" in ciU.index:
        ax.axvspan(ciU.loc["K", "lower_2.5"], ciU.loc["K", "upper_97.5"], color="#fbe3d8", lw=0, zorder=0, label="bootstrap 95% CI")
    ax.axvline(fU["K"], color="#0b0b0b", ls="--", lw=1, label="all vessels")
    ax.scatter(jkU["K"], range(len(order_)), s=30, color="#f28e5b", zorder=3, label="one vessel left out")
    ax.set_yticks(range(len(order_)), [vessel_code(v) for v in order_], fontsize=8)   # no registration numbers
    ax.set_ylim(-0.7, len(order_) - 0.3); ax.grid(axis="y", visible=False)
    ax.set_xlabel(f"K (per year), run {runSel}: {_GLAB.get(runSel, '')}"); ax.set_ylabel("Vessel left out")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=3, fontsize=8, frameon=False)
    ax.set_title(f"Leave-one-vessel-out estimates of K, ELEFAN run {runSel}")
    savefig(fig, "G_F09_leave_one_vessel_out")

print(f"\nDone in {(_time.time() - _T0) / 60:.1f} min. Main estimate -> tables/G00_vbgm_main_parameters.csv (scripts 09, 10 and 11 read it).")
