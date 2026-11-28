"""
09_mortality_catch_curve.py  -  Section 3.6.5 length-converted catch curve, mortality and exploitation
Run after 07. Growth from get_growth() in cbop_config.py (GROWTH_FOR_DOWNSTREAM; default "published" =
Kaymaram et al. 2014, Linf converted to CFL, because K is not identifiable from the observer data).

Length-converted catch curve (Pauly 1983, 1984):
  relative age at mid-length   t_i  = -(1/K) ln(1 - L_mid / Linf)
  time to grow through class   dt_i = (1/K) ln((Linf - L1) / (Linf - L2))
  ln(N_i / dt_i) = a + b t_i   on the descending (fully selected) limb  ->  Z = -b  (95% CI from the regression)
  Points used: from the class after the highest ln(N/dt) to the last class with fish and L2 < 0.95 Linf.
Natural mortality: M = 4.118 K^0.73 Linf^-0.33 (Then et al. 2015)
  Lengths are curved FL; Linf, L50 and published growth are CFL equivalents (cbop_config.py). Hampton classes are
  straight FL, so fish lengths are converted to SFL for that lookup.
  Sensitivity: Hampton (2000) size-specific M (HAMPTON_M_YFT in cbop_config.py), averaged over the fish in the
  descending limb (only size classes with a value are used; coverage reported)
Fishing mortality F = Z - M; exploitation rate E = F / Z  (E > 0.5 suggests over-exploitation, Gulland 1971)
Probability of capture (selection) from the ascending limb (Pauly 1984): observed / expected numbers, logistic fit
  -> L25, L50, L75 of the catch. NOTE: gillnet selectivity is dome-shaped, which biases Z upwards; stated in outputs.
Runs: all fish (MAIN); by fishing season; sensitivity to class width (2, 3, 5 cm), start point (±1 class),
      raised (TN_Count) weights, ELEFAN run D (07, Linf fixed), the other published Oman Sea growth (Hashemi et al. 2020).
Outputs: tables/H01-H03, figures/H_F01-H_F03
"""
import importlib, cbop_config
importlib.reload(cbop_config)          # always use the latest cbop_config.py (Jupyter caches modules)
from cbop_config import *
from scipy import stats
from scipy.optimize import curve_fit

rec, lng = load_clean()

# ---------------------------------------------------------------- growth parameters
LINF_, K_, src = get_growth()          # GROWTH_FOR_DOWNSTREAM in cbop_config.py
LINF_FIX, K_FIX = get_elefan_run("D")  # ELEFAN run D (Linf fixed) from script 07, sensitivity
print(f"Growth: Linf = {LINF_:.1f} cm, K = {K_:.3f} /yr  [{src}]")

def M_then(Linf, K):
    """Then et al. (2015); Linf is curved FL here, converted to straight FL (the length type of Then's data set)."""
    return 4.118 * K ** 0.73 * float(cfl_to_sfl(Linf)) ** -0.33

def catch_curve(L, Linf, K, bw=BIN_WIDTH, w=None, start_shift=0):
    L = np.asarray(L, float); w = np.ones_like(L) if w is None else np.asarray(w, float)
    edges = np.arange(np.floor(L.min() / bw) * bw, L.max() + bw, bw)
    N, _ = np.histogram(L, bins=edges, weights=w)
    L1, L2 = edges[:-1], edges[1:]; mid = (L1 + L2) / 2
    valid = L2 < Linf
    t = np.full(len(N), np.nan); dt = np.full(len(N), np.nan)
    t[valid] = -np.log(1 - mid[valid] / Linf) / K
    dt[valid] = np.log((Linf - L1[valid]) / (Linf - L2[valid])) / K
    y = np.where((N > 0) & valid, np.log(np.where(N > 0, N, 1) / np.where(valid, dt, 1)), np.nan)
    tab = pd.DataFrame({"L_lower": L1, "L_upper": L2, "L_mid": mid, "N": N, "rel_age_t": t, "dt": dt, "ln_N_dt": y})
    if np.all(np.isnan(y)):
        return None, tab
    i0 = int(np.nanargmax(y)) + 1 + start_shift
    last = np.where((N > 0) & (L2 < 0.95 * Linf))[0]
    i1 = int(last.max()) if len(last) else -1
    sel = np.zeros(len(N), bool)
    if i1 >= i0:
        sel[i0:i1 + 1] = True
    sel &= np.isfinite(y)
    tab["used_in_regression"] = sel
    if sel.sum() < 3:
        return None, tab
    res = stats.linregress(t[sel], y[sel])
    tcrit = stats.t.ppf(0.975, sel.sum() - 2)
    out = {"Z": -res.slope, "Z_SE": res.stderr, "Z_95CI_low": -res.slope - tcrit * res.stderr,
           "Z_95CI_high": -res.slope + tcrit * res.stderr, "intercept": res.intercept, "r2": res.rvalue ** 2,
           "points": int(sel.sum()), "L_from": L1[sel].min(), "L_to": L2[sel].max(), "n_fish_used": N[sel].sum()}
    # probability of capture from the ascending limb
    asc = np.arange(len(N)) < np.argmax(sel)
    expN = np.exp(res.intercept + res.slope * t) * dt
    P = np.where(asc & np.isfinite(expN) & (expN > 0), N / expN, np.nan)
    tab["expected_N"] = expN; tab["P_capture"] = P
    pa = np.isfinite(P) & (P > 0) & (P < 1)
    out.update({"L25_capture": np.nan, "L50_capture": np.nan, "L75_capture": np.nan})
    if pa.sum() >= 3:
        try:
            (S1, S2), _ = curve_fit(lambda l, s1, s2: 1 / (1 + np.exp(s1 - s2 * l)), mid[pa], P[pa],
                                    p0=[5, 5 / np.nanmedian(mid[pa])], maxfev=10000)
            out.update({"L25_capture": (S1 - np.log(3)) / S2, "L50_capture": S1 / S2, "L75_capture": (S1 + np.log(3)) / S2})
        except Exception:
            pass
    return out, tab

def mortality(cc, Linf, K, Lfish):
    M = M_then(Linf, K)
    o = {"Linf": Linf, "K": K, "M_Then2015": M, "F_Then": cc["Z"] - M, "E_Then": (cc["Z"] - M) / cc["Z"]}
    # Hampton (2000) size-specific M over the fish in the descending limb
    f = Lfish[(Lfish >= cc["L_from"]) & (Lfish < cc["L_to"])]
    f = cfl_to_sfl(f)                       # Hampton (2000) classes are straight FL; observer lengths are curved FL
    Ms, cov = [], 0
    for (lo, hi), m in HAMPTON_M_YFT.items():
        n_ = ((f >= lo) & (f < hi + 1)).sum()
        if m is not None and n_:
            Ms.append((m, n_)); cov += n_
    if Ms:
        Mh = sum(m * n for m, n in Ms) / sum(n for _, n in Ms)
        o.update({"M_Hampton2000": Mh, "F_Hampton": cc["Z"] - Mh, "E_Hampton": (cc["Z"] - Mh) / cc["Z"],
                  "Hampton_coverage_%": 100 * cov / max(len(f), 1)})
    else:
        o.update({"M_Hampton2000": np.nan, "F_Hampton": np.nan, "E_Hampton": np.nan, "Hampton_coverage_%": 0.0})
    return o

L_all = lng["FL_cm"].to_numpy()
rows, tabs = [], {}

def run(label, group, L, Linf=LINF_, K=K_, w=None, bw=BIN_WIDTH, shift=0):
    cc, tab = catch_curve(L, Linf, K, bw=bw, w=w, start_shift=shift)
    row = {"analysis": label, "group": group, "n_fish": len(L), "bin_cm": bw}
    if cc is None:
        row["note"] = "too few points on the descending limb"; rows.append(row); return None, tab
    row.update(cc); row.update(mortality(cc, Linf, K, np.asarray(L)))
    row["note"] = "gillnet dome-shaped selectivity can bias Z upwards" if label == "MAIN" else ""
    rows.append(row); return cc, tab

ccA, tabA = run("MAIN", "all fish", L_all)
save_table(tabA.round(4), "H01_catch_curve_points_all_fish", index=False)

for s_ in sorted(lng["fishing_season"].unique()):
    run("by fishing season", s_, lng.loc[lng["fishing_season"] == s_, "FL_cm"].to_numpy())
for bw in [2, 3, 5]:
    run("sensitivity: class width", f"{bw} cm", L_all, bw=bw)
for sh in [-1, 1]:
    run("sensitivity: regression start", f"{sh:+d} class", L_all, shift=sh)
run("sensitivity: raised by TN_Count", "all fish", L_all, w=lng["raise_w"].to_numpy())
if LINF_FIX and not (abs(LINF_FIX - LINF_) < 1e-6 and abs(K_FIX - K_) < 1e-6):
    run("sensitivity: ELEFAN run D (07, Linf fixed)", f"Linf {LINF_FIX:.0f} cm CFL, K {K_FIX:.3f}", L_all, Linf=LINF_FIX, K=K_FIX)
for name_, (Li_, Ki_) in LIT_GROWTH.items():                   # published growth (SFL Linf converted to CFL) as a check
    if abs(Li_ - LINF_) < 1e-6 and abs(Ki_ - K_) < 1e-6:
        continue                                               # already the MAIN run
    run("sensitivity: published growth", f"{name_}: Linf {LIT_GROWTH_SFL[name_][0]:.0f} SFL = {Li_:.0f} cm CFL, K {Ki_:.2f}",
        L_all, Linf=Li_, K=Ki_)

res = pd.DataFrame(rows)
order = ["analysis", "group", "n_fish", "bin_cm", "points", "L_from", "L_to", "n_fish_used", "Z", "Z_SE", "Z_95CI_low",
         "Z_95CI_high", "r2", "Linf", "K", "M_Then2015", "F_Then", "E_Then", "M_Hampton2000", "F_Hampton", "E_Hampton",
         "Hampton_coverage_%", "L25_capture", "L50_capture", "L75_capture", "note"]
res = res.reindex(columns=order)
save_table(res.round(4), "H02_mortality_exploitation_all_runs", index=False)
print(res[["analysis", "group", "Z", "Z_95CI_low", "Z_95CI_high", "M_Then2015", "F_Then", "E_Then", "M_Hampton2000",
           "E_Hampton"]].round(3).to_string(index=False))

main = res[res["analysis"] == "MAIN"].iloc[0]
summary = pd.Series({
    "Linf_cm": main["Linf"], "K_per_yr": main["K"], "growth_source": src,
    "Z_per_yr": main["Z"], "Z_95CI": f"{main['Z_95CI_low']:.2f}-{main['Z_95CI_high']:.2f}",
    "M_Then2015": main["M_Then2015"], "F_Then": main["F_Then"], "E_Then": main["E_Then"],
    "M_Hampton2000": main["M_Hampton2000"], "E_Hampton": main["E_Hampton"],
    "Hampton_M_coverage_%": main["Hampton_coverage_%"],
    "L50_capture_cm": main["L50_capture"], "L50_maturity_cm": L50,
    "status_E_Then": ("E > 0.5: over-exploited (Gulland 1971)" if main["E_Then"] > 0.5 else "E <= 0.5"),
    "lengths_used_cm": f"{main['L_from']:.0f}-{main['L_to']:.0f}",
    "caveat": ("Gillnets have dome-shaped selectivity: large fish are under-caught, which steepens the catch "
               "curve, so Z, F and E are likely OVER-estimated (in simulation a gillnet-type dome doubled Z). "
               "Interpret E together with the Froese indicators (script 10).")})
save_table(summary.to_frame("value"), "H03_mortality_summary")
if (np.array([m for m in HAMPTON_M_YFT.values()]) == None).any():
    print("NOTE: some Hampton (2000) size classes have no M value in cbop_config.py (HAMPTON_M_YFT) - "
          f"coverage of the catch-curve fish: {main['Hampton_coverage_%']:.0f}%")

# ---------------------------------------------------------------- figures
if ccA:
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    u = tabA["used_in_regression"].fillna(False).astype(bool)
    ax.scatter(tabA.loc[~u, "rel_age_t"], tabA.loc[~u, "ln_N_dt"], s=28, facecolor="white", edgecolor=C_BAR, label="not used")
    ax.scatter(tabA.loc[u, "rel_age_t"], tabA.loc[u, "ln_N_dt"], s=28, color=C_BAR, label="descending limb (used)")
    tt = np.linspace(tabA.loc[u, "rel_age_t"].min(), tabA.loc[u, "rel_age_t"].max(), 50)
    ax.plot(tt, ccA["intercept"] - ccA["Z"] * tt, color="#eb6834", lw=1.8)
    ax.set_xlabel("Relative age (years)"); ax.set_ylabel("ln(N / Δt)")
    ax.set_title(f"Length-converted catch curve: Z = {ccA['Z']:.2f} /yr (95% CI {ccA['Z_95CI_low']:.2f}-{ccA['Z_95CI_high']:.2f})\n"
                 f"M = {main['M_Then2015']:.2f}, F = {main['F_Then']:.2f}, E = {main['E_Then']:.2f}", fontsize=10)
    ax.legend(frameon=False, fontsize=8)
    savefig(fig, "H_F01_catch_curve")

    pc = tabA[tabA["P_capture"].notna()]
    if len(pc) and np.isfinite(main["L50_capture"]):
        fig, ax = plt.subplots(figsize=(6, 3.6))
        ax.scatter(pc["L_mid"], pc["P_capture"].clip(upper=1.2), color=C_BAR, s=25)
        S2 = np.log(3) / (main["L75_capture"] - main["L50_capture"]); S1 = S2 * main["L50_capture"]
        xx = np.linspace(tabA["L_mid"].min(), tabA["L_mid"].max(), 200)
        ax.plot(xx, 1 / (1 + np.exp(S1 - S2 * xx)), color="#eb6834", lw=1.8)
        ax.axvline(main["L50_capture"], color=C_TEXT2, ls="--", lw=0.8)
        ax.axvline(L50, color="#0b0b0b", ls=":", lw=1)
        ax.text(main["L50_capture"], 1.05, f" L50c = {main['L50_capture']:.0f} cm", fontsize=8)
        ax.text(L50, 0.1, f" L50 maturity = {L50:.0f} cm CFL", fontsize=8)
        ax.set_xlabel("Curved fork length (cm)"); ax.set_ylabel("Probability of capture"); ax.set_ylim(0, 1.2)
        ax.set_title("Selection (probability of capture) from the catch curve", fontsize=10)
        savefig(fig, "H_F02_probability_of_capture")

seas = res[(res["analysis"] == "by fishing season") & res["Z"].notna()]
if len(seas):
    fig, ax = plt.subplots(figsize=(6.5, 3.6))
    xs = np.arange(len(seas))
    ax.errorbar(xs, seas["Z"], yerr=[seas["Z"] - seas["Z_95CI_low"], seas["Z_95CI_high"] - seas["Z"]],
                fmt="o", color=C_BAR, capsize=3, label="Z (95% CI)")
    ax.axhline(main["M_Then2015"], color="#eb6834", ls="--", lw=1, label=f"M (Then 2015) = {main['M_Then2015']:.2f}")
    ax.set_xticks(xs, seas["group"]); ax.set_ylabel("Mortality (per year)")
    ax.set_title("Total mortality Z by fishing season", fontsize=10); ax.legend(frameon=False, fontsize=8)
    savefig(fig, "H_F03_Z_by_fishing_season")
print("Done.")
