"""
09_mortality_catch_curve.py  -  Section 3.6.5 length-converted catch curve, mortality and exploitation
Run after 07. Growth from get_growth() in cbop_config.py (GROWTH_FOR_DOWNSTREAM; default "published" =
Farley et al. 2023, IOTC otolith growth, Linf in FL as published; K is not identifiable from the observer data).

Length-converted catch curve (Pauly 1983, 1984):
  relative age at mid-length   t_i  = -(1/K) ln(1 - L_mid / Linf)
  time to grow through class   dt_i = (1/K) ln((Linf - L1) / (Linf - L2))
  ln(N_i / dt_i) = a + b t_i   on the descending (fully selected) limb  ->  Z = -b  (95% CI from the regression)
  Points used: from the class after the highest ln(N/dt) to the last class with fish and L2 < 0.95 Linf.
Natural mortality, MAIN (M_MAIN = "IOTC2024" in cbop_config.py): the M-at-age prepared for the 2024 IOTC assessment
  (Artetxe-Arrate et al. 2024; Lorenzen scaling, Farley et al. 2023 growth). Each descending-limb fish gets M at its
  age; M is the catch-weighted mean over those fish (young fish have higher M, so this is the age-appropriate M for a
  catch of 1-3 year olds). Sensitivity: one value from growth, M = 4.118 K^0.73 Linf^-0.33 (Then et al. 2015)
  Lengths are fork length (FL, converted from the recorded curved length in script 01); Linf, L50, published growth
  and the Hampton classes are FL, as published.
  Sensitivity: Hampton (2000) size-specific M (HAMPTON_M_YFT in cbop_config.py), averaged over the fish in the
  descending limb (only size classes with a value are used; coverage reported)
  Size-varying M (sensitivity): Charnov, Gislason, Pope (2013) M(L) = K (L / Linf)^-1.5, averaged over the fish in
  the descending limb (L and Linf both FL). Natural mortality is higher for
  small fish, as in the age-specific M of IOTC assessments.
Fishing mortality F = Z - M; exploitation rate E = F / Z  (E > 0.5 suggests over-exploitation, Gulland 1971)
  Because Z is affected by gillnet selectivity and the steady-state assumption, E is read as RELATIVE evidence
  (is F larger than M?), not as an absolute rate. H02/H03 give F/M and M_breakeven = Z / 2: F > M holds for any
  M below M_breakeven.
Probability of capture (selection) from the ascending limb (Pauly 1984): observed / expected numbers, logistic fit
  -> L25, L50, L75 of the catch. NOTE: gillnet selectivity is dome-shaped, which biases Z upwards; stated in outputs.
Runs: all fish (MAIN); by fishing season; sensitivity to class width (2, 3, 5 cm), start point (±1 class),
      raised (TN_Count) weights, ELEFAN run D (07, Linf fixed), the other published Oman Sea growth (Hashemi et al. 2020).
Outputs: tables/H01-H03, figures/H_F01-H_F04
Weighting: MAIN uses WEIGHTING_MAIN (default catch-weighted catch-at-length: fish raised to the record catch (RAISE_UNIT)
  and scaled to the stratum catch). Sensitivity runs: unweighted, raising factors capped at RAISE_CAP_PCTL, vessel-day raising.
  M options (Hampton, Charnov) are averaged over descending-limb fish with the same weights.
"""
import importlib, cbop_config
importlib.reload(cbop_config)          # always use the latest cbop_config.py (Jupyter caches modules)
from cbop_config import *
from scipy import stats
from scipy.optimize import curve_fit

rec, lng = load_clean()

# ---------------------------------------------------------------- growth parameters
LINF_, K_, src = get_growth()          # GROWTH_FOR_DOWNSTREAM in cbop_config.py
ELEFAN_LAB, LINF_FIX, K_FIX = get_elefan_sensitivity()  # first plausible ELEFAN run (D, else A), sensitivity only
print(f"Growth: Linf = {LINF_:.1f} cm, K = {K_:.3f} /yr  [{src}]")

M_then = m_then                       # Then et al. (2015), from cbop_config.py
M_MAIN_LABEL = M_SOURCE_IOTC2024 if M_MAIN == "IOTC2024" else "Then et al. (2015)"
M_MAIN_SHORT = "IOTC 2024 M-at-age" if M_MAIN == "IOTC2024" else "Then 2015"

def catch_curve(L, Linf, K, bw=BIN_WIDTH, w=None, start_shift=0):
    L = np.asarray(L, float); w = np.ones_like(L) if w is None else np.asarray(w, float)
    edges = class_edges(L.min(), L.max(), bw)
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

def mortality(cc, Linf, K, Lfish, w=None):
    """M options averaged over the fish in the descending limb; fish weighted by w (catch weights) if given."""
    Lfish = np.asarray(Lfish, float)
    w = np.ones(len(Lfish)) if w is None else np.asarray(w, float)
    M = M_then(Linf, K)
    o = {"Linf": Linf, "K": K, "M_Then2015": M, "F_Then": cc["Z"] - M, "E_Then": (cc["Z"] - M) / cc["Z"]}
    # Hampton (2000) size-specific M over the fish in the descending limb
    inlimb = (Lfish >= cc["L_from"]) & (Lfish < cc["L_to"])
    f = Lfish[inlimb]                       # Hampton (2000) classes are FL, as the observer lengths
    wf = w[inlimb]
    Ms, cov = [], 0
    for (lo, hi), m in HAMPTON_M_YFT.items():
        n_ = wf[(f >= lo) & (f < hi + 1)].sum()
        if m is not None and n_:
            Ms.append((m, n_)); cov += n_
    # Charnov et al. (2013) size-varying M over the same fish (FL / Linf in FL)
    mc_ = inlimb & (Lfish < Linf)
    if mc_.any():
        Mc = float(np.average(K * (Lfish[mc_] / Linf) ** -1.5, weights=w[mc_]))
        o.update({"M_Charnov2013": Mc, "F_Charnov": cc["Z"] - Mc, "E_Charnov": (cc["Z"] - Mc) / cc["Z"]})
    o.update({"F_over_M_Then": (cc["Z"] - M) / M, "M_breakeven_Z_half": cc["Z"] / 2})
    # IOTC 2024 M-at-age (Lorenzen) over the same descending-limb fish
    if inlimb.any():
        Mi = float(np.average(m_iotc2024_at_length(Lfish[inlimb]), weights=w[inlimb]))
        o.update({"M_IOTC2024": Mi, "F_IOTC2024": cc["Z"] - Mi, "E_IOTC2024": (cc["Z"] - Mi) / cc["Z"]})
    else:
        o.update({"M_IOTC2024": np.nan, "F_IOTC2024": np.nan, "E_IOTC2024": np.nan})
    key_ = "IOTC2024" if M_MAIN == "IOTC2024" else "Then"
    Mm = o["M_IOTC2024"] if key_ == "IOTC2024" else M
    o.update({"M_main": Mm, "F_main": cc["Z"] - Mm, "E_main": (cc["Z"] - Mm) / cc["Z"], "F_over_M_main": (cc["Z"] - Mm) / Mm,
              "M_main_source": M_MAIN_LABEL})
    if Ms:
        Mh = sum(m * n for m, n in Ms) / sum(n for _, n in Ms)
        o.update({"M_Hampton2000": Mh, "F_Hampton": cc["Z"] - Mh, "E_Hampton": (cc["Z"] - Mh) / cc["Z"],
                  "Hampton_coverage_%": 100 * cov / max(wf.sum(), 1e-9)})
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
    row.update(cc); row.update(mortality(cc, Linf, K, np.asarray(L), w))
    row["weighting"] = "unweighted" if w is None else ("capped catch weights" if w is W_CAP else "catch-weighted")
    row["note"] = "gillnet dome-shaped selectivity can bias Z upwards" if label == "MAIN" else ""
    rows.append(row); return cc, tab

# MAIN weighting from cbop_config.py (WEIGHTING_MAIN): catch-weighted = catch-at-length (raised to record (RAISE_UNIT) and
# stratum catch); the other weighting and capped raising factors are sensitivity runs.
W_CATCH = lng["w_catch"].to_numpy(float)
W_CAP = lng["w_catch_capped"].to_numpy(float)
W_MAIN = W_CATCH if WEIGHTING_MAIN == "catch" else None
ccA, tabA = run("MAIN", f"all fish, {WEIGHT_LABEL}", L_all, w=W_MAIN)
save_table(tabA.round(4), "H01_catch_curve_points_all_fish", index=False)

for s_ in sorted(lng["fishing_season"].unique()):
    m_ = (lng["fishing_season"] == s_).to_numpy()
    run("by fishing season", s_, L_all[m_], w=None if W_MAIN is None else W_MAIN[m_])
for bw in [2, 3]:                                             # main run uses BIN_WIDTH (recorded 5 cm classes in FL)
    run("sensitivity: class width", f"{bw} cm recorded ({class_width(bw):.2f} cm FL)", L_all, bw=class_width(bw), w=W_MAIN)
for sh in [-1, 1]:
    run("sensitivity: regression start", f"{sh:+d} class", L_all, shift=sh, w=W_MAIN)
if WEIGHTING_MAIN == "catch":
    run("sensitivity: unweighted", "all fish, each measured fish once", L_all)
else:
    run("sensitivity: raised by TN_Count", "all fish", L_all, w=W_CATCH)
run("sensitivity: capped raising factors", f"raising factor capped at P{RAISE_CAP_PCTL}", L_all, w=W_CAP)
run(f"sensitivity: raised to {ALT_UNIT.replace('_', '-')}", ALT_LABEL, L_all, w=lng["w_catch_alt"].to_numpy(float))
if LINF_FIX and not (abs(LINF_FIX - LINF_) < 1e-6 and abs(K_FIX - K_) < 1e-6):
    run(f"sensitivity: {ELEFAN_LAB}", f"Linf {LINF_FIX:.0f} cm FL, K {K_FIX:.3f}", L_all, Linf=LINF_FIX, K=K_FIX, w=W_MAIN)
for name_, (Li_, Ki_) in LIT_GROWTH.items():                   # published growth (Linf FL) as a check
    if abs(Li_ - LINF_) < 1e-6 and abs(Ki_ - K_) < 1e-6:
        continue                                               # already the MAIN run
    run("sensitivity: published growth", f"{name_}: Linf {Li_:.0f} cm FL, K {Ki_:.2f}",
        L_all, Linf=Li_, K=Ki_, w=W_MAIN)

res = pd.DataFrame(rows)
order = ["analysis", "group", "weighting", "n_fish", "bin_cm", "points", "L_from", "L_to", "n_fish_used", "Z", "Z_SE", "Z_95CI_low",
         "Z_95CI_high", "r2", "Linf", "K", "M_main", "F_main", "E_main", "F_over_M_main", "M_main_source",
         "M_IOTC2024", "F_IOTC2024", "E_IOTC2024", "M_Then2015", "F_Then", "E_Then", "F_over_M_Then", "M_breakeven_Z_half",
         "M_Hampton2000", "F_Hampton", "E_Hampton", "Hampton_coverage_%", "M_Charnov2013", "F_Charnov", "E_Charnov",
         "L25_capture", "L50_capture", "L75_capture", "note"]
res = res.reindex(columns=order)
save_table(res.round(4), "H02_mortality_exploitation_all_runs", index=False)
print(res[["analysis", "group", "Z", "Z_95CI_low", "Z_95CI_high", "M_main", "F_main", "E_main", "E_Then",
           "E_Hampton"]].round(3).to_string(index=False))

main = res[res["analysis"] == "MAIN"].iloc[0]
summary = pd.Series({
    "Linf_cm": main["Linf"], "K_per_yr": main["K"], "growth_source": src,
    "Z_per_yr": main["Z"], "Z_95CI": f"{main['Z_95CI_low']:.2f}-{main['Z_95CI_high']:.2f}",
    "M_main_source": M_MAIN_LABEL, "M_main": main["M_main"], "F_main": main["F_main"], "E_main": main["E_main"],
    "F_over_M_main": main["F_over_M_main"],
    "M_Then2015": main["M_Then2015"], "F_Then": main["F_Then"], "E_Then": main["E_Then"],
    "F_over_M_Then": main["F_over_M_Then"],
    "M_breakeven_Z_half": main["M_breakeven_Z_half"],
    "F_gt_M_holds_if": f"M < {main['M_breakeven_Z_half']:.2f} per year (= Z / 2)",
    "M_Hampton2000": main["M_Hampton2000"], "E_Hampton": main["E_Hampton"],
    "Hampton_M_coverage_%": main["Hampton_coverage_%"],
    "M_Charnov2013_size_varying": main.get("M_Charnov2013", np.nan), "E_Charnov": main.get("E_Charnov", np.nan),
    "descending_limb": f"{main['L_from']:.0f}-{main['L_to']:.0f} cm FL, {int(main['points'])} length classes, "
                       f"{main['n_fish_used']:.0f} {'raised ' if WEIGHTING_MAIN == 'catch' else ''}fish (classes after the highest ln(N/dt) up to the last class < 0.95 Linf)",
    "L50_capture_cm": main["L50_capture"], "L50_maturity_cm": L50,
    "interpretation_E_main": ("F > M on the descending limb (E > 0.5): consistent with high fishing pressure on the "
                              "juvenile and young-adult fish this fishery catches; not a stock-status determination"
                              if main["E_main"] > 0.5 else "F <= M on the descending limb (E <= 0.5)"),
    "E_range_over_M_options": f"{np.nanmin([main['E_main'], main['E_Then'], main['E_Hampton'], main.get('E_Charnov', np.nan)]):.2f}-"
                              f"{np.nanmax([main['E_main'], main['E_Then'], main['E_Hampton'], main.get('E_Charnov', np.nan)]):.2f}",
    "lengths_used_cm": f"{main['L_from']:.0f}-{main['L_to']:.0f}",
    "caveat": ("Gillnets have dome-shaped selectivity: large fish are under-caught, which steepens the catch "
               "curve, so Z, F and E are likely OVER-estimated (in simulation a gillnet-type dome doubled Z). "
               "E is therefore relative evidence (F > M), not an absolute exploitation rate; interpret it together "
               "with the Froese indicators (script 10). Methods that model selectivity (LB-SPR, LBB) are the next step.")})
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
    ax.plot(tt, ccA["intercept"] - ccA["Z"] * tt, color="#f28e5b", lw=1.8)
    ax.set_xlabel("Relative age (years)"); ax.set_ylabel("ln(N / Δt)")
    ax.set_title(f"Length-converted catch curve: Z = {ccA['Z']:.2f} /yr (95% CI {ccA['Z_95CI_low']:.2f}-{ccA['Z_95CI_high']:.2f})\n"
                 f"M = {main['M_main']:.2f}, F = {main['F_main']:.2f}, E = {main['E_main']:.2f}", fontsize=10)
    ax.text(0.98, 0.70, f"Z = {ccA['Z']:.2f} per year (95% CI {ccA['Z_95CI_low']:.2f}-{ccA['Z_95CI_high']:.2f})\n"
            f"M = {main['M_main']:.2f}, F = {main['F_main']:.2f}, E = {main['E_main']:.2f}",
            transform=ax.transAxes, ha="right", va="top", fontsize=8, bbox=TXT_BOX)
    ax.legend(frameon=False, fontsize=8)
    savefig(fig, "H_F01_catch_curve")

    pc = tabA[tabA["P_capture"].notna()]
    if len(pc) and np.isfinite(main["L50_capture"]):
        fig, ax = plt.subplots(figsize=(6, 3.6))
        # 5 Dec 2026 review: classes with P >= 1 are not used in the fit and were drawn clipped at 1 like the others;
        # they are now open symbols at 1 with a note, so the reader sees which points the curve ignores
        _hi = pc["P_capture"] >= 1
        ax.scatter(pc.loc[~_hi, "L_mid"], pc.loc[~_hi, "P_capture"], color=C_BAR, s=25, zorder=3, label="used in the fit")
        if _hi.any():
            ax.scatter(pc.loc[_hi, "L_mid"], np.ones(int(_hi.sum())), facecolor="white", edgecolor=C_BAR, s=25, zorder=3,
                       label=f"P ≥ 1 (shown at 1, not used: {int(_hi.sum())} classes)")
            ax.legend(frameon=False, fontsize=7.5, loc="lower right")
        S2 = np.log(3) / (main["L75_capture"] - main["L50_capture"]); S1 = S2 * main["L50_capture"]
        xx = np.linspace(tabA["L_mid"].min(), tabA["L_mid"].max(), 200)
        ax.plot(xx, 1 / (1 + np.exp(S1 - S2 * xx)), color="#f28e5b", lw=1.8)
        ax.axvline(main["L50_capture"], color=C_TEXT2, ls="--", lw=0.8)
        ax.axvline(L50, color="#0b0b0b", ls=":", lw=1)
        ax.text(main["L50_capture"] + 6, 0.62, f"Lc50 = {main['L50_capture']:.0f} cm FL\n(50% retained)", fontsize=8,
                ha="left", va="center", bbox=TXT_BOX)
        ax.text(L50 + 1, 0.35, L50_LABEL.replace(" (", "\n("), fontsize=8, ha="left", va="center", bbox=TXT_BOX)
        ax.set_xlabel("Fork length (cm)"); ax.set_ylabel("Proportion retained"); ax.set_ylim(0, 1.08)
        # gillnets are dome-shaped: only the ascending limb is estimated here (length at first capture), not a full
        # selection curve; the descending side (large fish escaping the mesh) cannot be seen in a catch curve
        ax.set_title("Length at first capture (ascending limb of the catch curve)", fontsize=10)
        savefig(fig, "H_F02_probability_of_capture")

seas = res[(res["analysis"] == "by fishing season") & res["Z"].notna()]
if len(seas):
    fig, ax = plt.subplots(figsize=(6.5, 3.6))
    xs = np.arange(len(seas))
    ax.errorbar(xs, seas["Z"], yerr=[seas["Z"] - seas["Z_95CI_low"], seas["Z_95CI_high"] - seas["Z"]],
                fmt="o", color=C_BAR, capsize=3, label="Z (95% CI)")
    ax.axhline(main["M_main"], color="#f28e5b", ls="--", lw=1, label=f"M ({M_MAIN_SHORT}) = {main['M_main']:.2f}")
    if M_MAIN != "Then2015":
        ax.axhline(main["M_Then2015"], color="#8a8984", ls=":", lw=1, label=f"M (Then 2015) = {main['M_Then2015']:.2f}")
    ax.set_xticks(xs, seas["group"]); ax.set_ylabel("Mortality (per year)")
    ax.set_title("Total mortality Z by fishing season", fontsize=10); ax.legend(frameon=False, fontsize=8)
    savefig(fig, "H_F03_Z_by_fishing_season")

# H_F04: Z and E across MAIN and sensitivity runs (forest plot), with the break-even M
fr = res[(res["analysis"] != "by fishing season") & res["Z"].notna()].copy()
# 5 Dec 2026 decision: Python ELEFAN growth is not shown in thesis figures (TropFishR, R07, replaces it); the ELEFAN
# sensitivity rows stay in tables H02/H03
fr = fr[~(fr["analysis"].astype(str) + " " + fr["group"].astype(str)).str.contains("ELEFAN", case=False)]
import textwrap as _tw
fr["label"] = [_tw.fill(a_.replace("sensitivity: ", ""), 40) + "\n" + _tw.fill(str(g_), 46)   # wrapped, never cut
               for a_, g_ in zip(fr["analysis"], fr["group"])]
_nl = fr["label"].str.count("\n") + 1
# one panel: Z with 95% CI for each run; the exploitation rate E of each run is written at the right
# (E with size-varying M, and all values, are in table H03)
fig, ax = plt.subplots(figsize=(8.5, 0.24 * _nl.sum() + 1.4))
yy = np.arange(len(fr))[::-1]
cols_ = np.where(fr["analysis"] == "MAIN", "#f28e5b", C_BAR)
ax.errorbar(fr["Z"], yy, xerr=[fr["Z"] - fr["Z_95CI_low"], fr["Z_95CI_high"] - fr["Z"]], fmt="none", ecolor="#999999",
            capsize=2.5)
ax.scatter(fr["Z"], yy, c=cols_, s=36, zorder=3)
ax.set_yticks(yy, fr["label"], fontsize=8); ax.grid(axis="y", visible=False)
ax.set_xlabel("Total mortality Z (per year, 95% CI)")
xr_ = ax.get_xlim(); ax.set_xlim(xr_[0], xr_[1] + 0.25 * (xr_[1] - xr_[0]))
for y_, e_ in zip(yy, fr["E_main"]):
    ax.text(1.0, y_, f"E = {e_:.2f}", transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=8,
            color=C_TEXT2)
ax.set_ylim(-0.7, len(fr) - 0.3)
ax.set_title("Total mortality Z and exploitation rate E across runs (orange = main run)")
savefig(fig, "H_F04_Z_and_E_across_runs")
print("Done.")
