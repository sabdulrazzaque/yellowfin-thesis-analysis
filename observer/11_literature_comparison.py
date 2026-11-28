"""
11_literature_comparison.py  -  compare this study with published yellowfin studies (for Chapter 5, Discussion)
Run after 07-10. Uses growth (07), length-weight (08), mortality (09) and indicator (10) results.

Published values below were checked against the original documents (Nov 2026). Values a paper does not report
are left empty - never estimated. Add more studies by appending rows to LIT (same keys), or edit
Output/data/literature_yellowfin.csv after the first run and set READ_LIT_FROM_CSV = True.

Outputs
  tables/L01_comparison_with_literature.csv   this study next to published values: ELEFAN runs A and D (growth, bootstrap
                                              CIs), catch curve (Z, M, F, E with the growth used in 09), lab and observer b
  figures/L_F01_auximetric_plot.png           log10 K vs log10 Linf with φ′ isolines (Pauly & Munro 1984)
  figures/L_F02_growth_curves_literature.png  VBGM curves: this study vs published curves
  figures/L_F03_mortality_comparison.png      Z, M, F, E: this study vs published
  figures/L_F04_length_weight_b_comparison.png  length-weight exponent b: this study vs published

Length type: observer lengths are CURVED fork length; published studies use straight fork length (or TL).
For the comparison, this study's Linf, its CI and Lc50 are converted to straight FL with the laboratory equation
(cbop_config.py; Linf is an extrapolation of that equation) and φ′ is recomputed from the converted Linf.
The CFL values are kept in column Linf_CFL.

Caveat for the Discussion: tagging and otolith studies show TWO-STANZA growth for Indian Ocean yellowfin
(slow growth to ~65-70 cm FL, then faster; Dortel et al. 2015, Eveson et al. 2015, Farley et al. 2021, 2023);
single-curve VBGM estimates from length frequencies (this study and the studies below) are approximations.
"""
import importlib, cbop_config
importlib.reload(cbop_config)          # always use the latest cbop_config.py (Jupyter caches modules)
from cbop_config import *

READ_LIT_FROM_CSV = False
LIT_CSV = DAT_DIR / "literature_yellowfin.csv"

LIT = [
    dict(study="Kaymaram, Emadi & Kiabi (2000)", area="Oman Sea (Iran)", gear="gillnet", years="1998-1999",
         length_type="FL", method="length frequency (FiSAT)", Linf=189.0, K=0.42, t0=-0.23, Z=1.85, M=0.60, F=1.25,
         E=0.68, b=3.083, Lc50=np.nan, note="",
         source="IOTC Proceedings 3 (2000): 283-285, IOTC-2000-WPTT-06"),
    dict(study="Kaymaram, Hosseini & Darvishi (2014)", area="Oman Sea (Iran)", gear="drift gillnet", years="2007-2009",
         length_type="FL", method="ELEFAN I", Linf=183.3, K=0.45, t0=-0.184, Z=2.04, M=0.48, F=1.56, E=0.76,
         b=2.838, Lc50=np.nan, note="LWR sexes combined (W kg, L cm); fish 37-172 cm FL",
         source="Turk. J. Fish. Aquat. Sci. 14: 101-111, doi:10.4194/1303-2712-v14_1_12"),
    dict(study="Hashemi et al. (2020)", area="northern Oman Sea (Iran)", gear="commercial landings", years="2017-2018",
         length_type="FL", method="ELEFAN (Linf from Lmax)", Linf=171.0, K=0.54, t0=-0.18, Z=2.28, M=0.71, F=1.57,
         E=0.68, b=np.nan, Lc50=61.0, note="",
         source="Iranian J. Fish. Sci. 19(6): 2790-2803"),
    dict(study="Rohit, Syda Rao & Rammohan (2012)", area="east coast of India", gear="hook and line, longline",
         years="2003-2009", length_type="FL", method="ELEFAN I (FiSAT)", Linf=197.42, K=0.30, t0=-0.1157, Z=0.71,
         M=0.48, F=0.23, E=0.32, b=2.976, Lc50=np.nan, note="M = 0.48 in abstract, 0.4 in results",
         source="Indian J. Fish. 59(1): 1-6"),
    dict(study="Somvanshi et al. (2003)", area="Indian EEZ (NW Arabian waters)", gear="longline surveys",
         years="1994-2002", length_type="TL", method="length frequency", Linf=193.93, K=0.20, t0=np.nan, Z=np.nan,
         M=np.nan, F=np.nan, E=np.nan, b=np.nan, Lc50=np.nan, note="total length, not fork length",
         source="IOTC Proceedings 6 (2003): 191-193, IOTC-2003-WPTT-21"),
    dict(study="Ghofar et al. (2021)", area="Indonesia, FMA 573 (Indian Ocean)", gear="longline", years="2013-2017",
         length_type="FL", method="ELEFAN", Linf=194.25, K=0.51, t0=-0.1889, Z=2.27, M=0.69, F=1.58, E=0.70,
         b=2.78, Lc50=137.5, note="Z, F from Results (abstract: Z 2.32, F 1.63)",
         source="Croatian Journal of Fisheries 79: 53-60, doi:10.2478/cjf-2021-0006"),
]

if READ_LIT_FROM_CSV and LIT_CSV.exists():
    lit = pd.read_csv(LIT_CSV)
else:
    lit = pd.DataFrame(LIT)
    lit.to_csv(LIT_CSV, index=False, encoding="utf-8-sig")
lit["phi_prime"] = np.log10(lit["K"]) + 2 * np.log10(lit["Linf"])

# ---------------------------------------------------------------- this study
def rd(name, **kw):
    p = TAB_DIR / f"{name}.csv"
    return pd.read_csv(p, **kw) if p.exists() else None

G01 = rd("G01_vbgm_all_runs"); G03 = rd("G03_vbgm_bootstrap_CI", index_col=0)
G03d = rd("G03d_vbgm_bootstrap_CI_Linf_fixed", index_col=0); H02 = rd("H02_mortality_exploitation_all_runs")
W02 = rd("W02_length_weight_relationship"); T11 = rd("T11_froese_indicators", index_col=0)
if G01 is None:
    raise SystemExit("Run 07_growth_vbgm.py first.")
LINF_USED_CFL, K_USED, SRC_USED = get_growth()          # growth behind 09 and 10 (default: Kaymaram et al. 2014)
LINF_USED = float(cfl_to_sfl(LINF_USED_CFL))          # straight FL, comparable with published studies
rec, lng = load_clean()

AREA, GEAR = "Pakistan (Sindh, Balochistan, offshore)", "tuna gillnet (crew-based observers)"
own = []
# (1) growth: ELEFAN runs A and D (curved FL converted to straight FL) - growth rows only
for run_, lab_ in [("A", "This study, ELEFAN run A (Linf and K estimated)"),
                   ("D", f"This study, ELEFAN run D (Linf fixed {LINF_FIXED_SFL:.0f} SFL)")]:
    r = G01[(G01["run"] == run_) & G01["K"].notna()]
    if not len(r):
        continue
    r = r.iloc[0]
    row = dict(study=lab_, area=AREA, gear=GEAR, years="2012-2018", length_type="CFL converted to FL",
               method="ELEFAN (Python)", Linf=float(cfl_to_sfl(r["Linf"])), Linf_CFL=r["Linf"], K=r["K"], t0=np.nan,
               phi_prime=np.log10(r["K"]) + 2 * np.log10(float(cfl_to_sfl(r["Linf"]))),
               note="K not identifiable from these length frequencies (exploratory)", source="this thesis")
    ci = G03 if run_ == "A" else G03d
    if ci is not None:
        for p_ in ["Linf", "K", "phi_prime"]:
            if p_ in ci.index:
                lo_, hi_ = ci.loc[p_, "lower_2.5"], ci.loc[p_, "upper_97.5"]
                if p_ == "Linf":
                    lo_, hi_ = float(cfl_to_sfl(lo_)), float(cfl_to_sfl(hi_))
                if p_ == "phi_prime":                      # shift by the change in log10 Linf (CFL -> SFL)
                    d_ = 2 * (np.log10(float(cfl_to_sfl(r["Linf"]))) - np.log10(r["Linf"]))
                    lo_, hi_ = lo_ + d_, hi_ + d_
                row[f"{p_}_CI"] = f"{lo_:.3g}-{hi_:.3g}"
    own.append(row)
# (2) mortality and exploitation: catch curve (script 09, MAIN) with the growth in GROWTH_FOR_DOWNSTREAM
if H02 is not None and (H02["analysis"] == "MAIN").any():
    h = H02[H02["analysis"] == "MAIN"].iloc[0]
    own.append(dict(study="This study, catch curve (Z, M, F, E)", area=AREA, gear=GEAR, years="2012-2018",
                    length_type="CFL (Lc50 converted to FL)", method="length-converted catch curve; M Then et al. (2015)",
                    Z=h["Z"], M=h["M_Then2015"], F=h["F_Then"], E=h["E_Then"],
                    Lc50=float(cfl_to_sfl(h["L50_capture"])) if pd.notna(h["L50_capture"]) else np.nan,
                    note=f"growth: {SRC_USED}; gillnet dome selectivity may inflate Z, F, E", source="this thesis (H02)"))
# (3) length-weight exponent b: laboratory LWR (biological) and observer recorded weights (data quality)
own.append(dict(study="This study, laboratory (individually weighed)", area="Karachi Fish Harbour landings", gear=GEAR,
                years="2025-2026", length_type="FL (straight)", method="log-log OLS, outliers removed",
                b=LAB_LWR_SFL["b"], b_CI=f"{LAB_LWR_SFL['b_ci'][0]:.3f}-{LAB_LWR_SFL['b_ci'][1]:.3f}",
                note=f"n {LAB_LWR_SFL['n']}, SFL {LAB_LWR_SFL['range_cm'][0]:.1f}-{LAB_LWR_SFL['range_cm'][1]:.1f} cm (small fish only)",
                source="this thesis, lab Table L4"))
if W02 is not None and len(W02):
    own.append(dict(study="This study, observer recorded weights", area=AREA, gear=GEAR, years="2012-2018",
                    length_type="CFL", method="log-log OLS, single-fish records",
                    b=W02.iloc[0]["b"], b_CI=f"{W02.iloc[0]['b_95CI_low']:.3f}-{W02.iloc[0]['b_95CI_high']:.3f}",
                    note="rounded recorded weights (W08): data-quality result, not a biological LWR",
                    source="this thesis (W02)"))
own = pd.DataFrame(own)
cols = ["study", "area", "gear", "years", "length_type", "method", "Linf", "Linf_CI", "Linf_CFL", "K", "K_CI", "t0", "phi_prime",
        "phi_prime_CI", "Z", "M", "F", "E", "b", "b_CI", "Lc50", "note", "source"]
L01 = pd.concat([own, lit], ignore_index=True).reindex(columns=cols)
save_table(L01.round(3), "L01_comparison_with_literature", index=False)
print(L01[["study", "Linf", "K", "phi_prime", "Z", "M", "F", "E", "b"]].round(3).to_string(index=False))

# φ′ of this study vs published range
pp = lit["phi_prime"].dropna()
own_g = own[own["K"].notna()] if "K" in own else own.iloc[0:0]
summary = {"published phi_prime range": f"{pp.min():.2f}-{pp.max():.2f} (n = {len(pp)})"}
for _, r in own_g.iterrows():
    summary[f"phi_prime, {r['study'].replace('This study, ', 'this study ')}"] = (
        f"{r['phi_prime']:.2f} ({'inside' if pp.min() <= r['phi_prime'] <= pp.max() else 'outside'} published range)")
summary["growth used for mortality and Froese"] = f"{SRC_USED}: Linf {LINF_USED:.1f} SFL, K {K_USED:.2f}, phi_prime {np.log10(K_USED) + 2 * np.log10(LINF_USED):.2f}"
summary["published E range"] = f"{lit['E'].min():.2f}-{lit['E'].max():.2f}"
if "E" in own and own["E"].notna().any():
    summary["this study E (catch curve)"] = f"{own['E'].dropna().iloc[0]:.2f}"
summary["caveat"] = "Indian Ocean yellowfin show two-stanza growth in tagging/otolith studies; single VBGM curves are approximations"
save_table(pd.Series(summary).to_frame("value"), "L02_comparison_summary")

# ---------------------------------------------------------------- L_F01 auximetric plot
C_LIT = "#8a8984"
fig, ax = plt.subplots(figsize=(7, 5))
allL = L01["Linf"].dropna()
Lg = np.linspace(allL.min() * 0.9, allL.max() * 1.1, 100)
for ph in np.arange(3.8, 4.45, 0.1):
    ax.plot(np.log10(Lg), ph - 2 * np.log10(Lg), color="#e4e3df", lw=1, zorder=0)
    ax.text(np.log10(Lg[-1]), ph - 2 * np.log10(Lg[-1]), f" φ′={ph:.1f}", fontsize=7, color=C_TEXT2, va="center")
gl = lit.dropna(subset=["Linf", "K"])
fl_, tl_ = gl[gl["length_type"] != "TL"], gl[gl["length_type"] == "TL"]
ax.scatter(np.log10(fl_["Linf"]), np.log10(fl_["K"]), color=C_LIT, s=40, zorder=3, label="published studies (FL)")
if len(tl_):
    ax.scatter(np.log10(tl_["Linf"]), np.log10(tl_["K"]), facecolor="white", edgecolor=C_LIT, s=40, zorder=3,
               label="published studies (total length)")
for _, r in gl.iterrows():
    ax.annotate(r["study"].split(" (")[0].split(",")[0] + f" ({r['study'].split('(')[-1]}", (np.log10(r["Linf"]), np.log10(r["K"])),
                xytext=(5, 4), textcoords="offset points", fontsize=7, color=C_TEXT2)
for _, r in own_g.iterrows():
    used = "run D" in r["study"]
    col = "#eb6834" if used else C_BAR
    x, y = np.log10(r["Linf"]), np.log10(r["K"])
    if isinstance(r.get("K_CI"), str):
        lo, hi = [float(v) for v in r["K_CI"].split("-")]
        ax.plot([x, x], [np.log10(lo), np.log10(hi)], color=col, lw=1.5, zorder=4)
    if isinstance(r.get("Linf_CI"), str):
        lo, hi = [float(v) for v in r["Linf_CI"].split("-")]
        ax.plot([np.log10(lo), np.log10(hi)], [y, y], color=col, lw=1.5, zorder=4)
    ax.scatter([x], [y], color=col, s=70 if used else 50, zorder=5, edgecolor="white",
               label=r["study"].replace("This study, ", "this study: "))
ax.set_xlabel("log10 Linf (cm FL)"); ax.set_ylabel("log10 K (per year)")
ax.set_title("Auximetric plot: growth of yellowfin tuna, this study vs published (lines: φ′)", fontsize=10)
ax.legend(frameon=False, fontsize=7, loc="lower left")
savefig(fig, "L_F01_auximetric_plot")

# ---------------------------------------------------------------- L_F02 growth curves
age = np.linspace(0, 8, 300)
fig, ax = plt.subplots(figsize=(8, 4.8))
ramp = plt.get_cmap("Greys")(np.linspace(0.35, 0.75, max(len(gl), 1)))
for (_, r), c in zip(gl.iterrows(), ramp):
    t0 = r["t0"] if pd.notna(r["t0"]) else -10 ** (-0.3922 - 0.2752 * np.log10(r["Linf"]) - 1.038 * np.log10(r["K"]))
    ax.plot(age, r["Linf"] * (1 - np.exp(-r["K"] * (age - t0))), color=c, lw=1.2,
            ls="--" if r["length_type"] == "TL" else "-",
            label=f"{r['study']} (Linf {r['Linf']:.0f}, K {r['K']:.2f}{', TL' if r['length_type'] == 'TL' else ''})")
for (_, r), col_, lw_ in zip(own_g.iterrows(), [C_BAR, "#eb6834"], [1.8, 2.6]):
    t0u = -10 ** (-0.3922 - 0.2752 * np.log10(r["Linf"]) - 1.038 * np.log10(r["K"]))
    ax.plot(age, r["Linf"] * (1 - np.exp(-r["K"] * (age - t0u))), color=col_, lw=lw_,
            label=f"{r['study'].replace('This study, ', 'this study: ')} (Linf {r['Linf']:.0f} SFL, K {r['K']:.2f})", zorder=5)
ax.axhline(L50_SFL, color=C_TEXT2, ls=":", lw=1)
ax.text(0.1, L50_SFL + 2, f"L50 = {L50_SFL:.0f} cm FL", fontsize=7, color=C_TEXT2)
ax.set_xlabel("Age (years)"); ax.set_ylabel("Fork length (cm)"); ax.set_xlim(0, 8); ax.set_ylim(0, None)
ax.set_title("VBGM growth curves: this study vs published studies\n(t0 from each paper, Pauly 1979 if not given; dashed = total length)", fontsize=9)
ax.legend(frameon=False, fontsize=7, loc="lower right")
savefig(fig, "L_F02_growth_curves_literature")

# ---------------------------------------------------------------- L_F03 mortality comparison
mrows = L01.dropna(subset=["Z"]).reset_index(drop=True)
if len(mrows):
    fig, axes = plt.subplots(1, 4, figsize=(12, 0.45 * len(mrows) + 1.6), sharey=True)
    y = np.arange(len(mrows))[::-1]
    for ax, p_ in zip(axes, ["Z", "M", "F", "E"]):
        col = ["#eb6834" if str(s).startswith("This study") else C_LIT for s in mrows["study"]]
        ax.scatter(mrows[p_], y, color=col, s=40, zorder=3)
        if p_ == "E":
            ax.axvline(0.5, color="#0b0b0b", ls="--", lw=1)
            ax.set_ylim(y.min() - 0.6, y.max() + 0.9)
            ax.text(0.5, y.max() + 0.5, " E = 0.5", fontsize=7, va="center")
        ax.set_xlabel(p_ + (" (per year)" if p_ != "E" else " (F/Z)")); ax.grid(axis="y", visible=False)
    axes[0].set_yticks(y, mrows["study"], fontsize=7)
    fig.suptitle("Mortality and exploitation: this study (orange) vs published yellowfin studies\n"
                 "(this study: gillnet dome selectivity may inflate Z, F and E)", fontsize=9)
    fig.tight_layout()
    savefig(fig, "L_F03_mortality_comparison")
# ---------------------------------------------------------------- L_F04 length-weight exponent b
brows = L01.dropna(subset=["b"]).reset_index(drop=True)
if len(brows):
    fig, ax = plt.subplots(figsize=(7, 0.45 * len(brows) + 1.6))
    y = np.arange(len(brows))[::-1]
    for yy, (_, r) in zip(y, brows.iterrows()):
        own_ = str(r["study"]).startswith("This study")
        col = "#eb6834" if own_ else C_LIT
        if isinstance(r.get("b_CI"), str):
            lo, hi = [float(v) for v in r["b_CI"].split("-")]
            ax.plot([lo, hi], [yy, yy], color=col, lw=1.5)
        ax.scatter(r["b"], yy, color=col, s=45, zorder=3)
    ax.axvline(3, color="#0b0b0b", ls="--", lw=1)
    ax.set_ylim(y.min() - 0.6, y.max() + 0.9)
    ax.text(3, y.max() + 0.5, " b = 3 (isometric)", fontsize=7, va="center")
    ax.set_yticks(y, [str(s_) for s_ in brows["study"]], fontsize=8)
    ax.set_xlabel("Length-weight exponent b (W = a FL^b)"); ax.grid(axis="y", visible=False)
    ax.set_title("Length-weight exponent b: published studies vs this study (orange, 95% CI)\n"
                 "laboratory = biological LWR; observer = rounded recorded weights (data-quality check)", fontsize=8)
    savefig(fig, "L_F04_length_weight_b_comparison")
print("Done.")
