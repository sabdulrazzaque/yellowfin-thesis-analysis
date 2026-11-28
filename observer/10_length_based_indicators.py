"""
10_length_based_indicators.py  -  Section 3.6.6 Froese (2004) length-based indicators
Pmat (% fish >= L50), Popt (% within Lopt ± 10%), Pmega (% > 1.1·Lopt)
Lopt = Linf · 3 / (3 + M/K), with M from Then et al. (2015): M = 4.118 K^0.73 Linf^-0.33
Observer lengths are curved FL (CFL): Linf, L50 and published growth are CFL equivalents (cbop_config.py);
M uses Linf converted to straight FL (the length type of Then et al.'s data); Lopt = Linf(CFL)·3/(3+M/K).
Growth from get_growth() (GROWTH_FOR_DOWNSTREAM in cbop_config.py; default "published" = Kaymaram et al. 2014).
T11c repeats Popt / Pmega with the other published growth (Hashemi et al. 2020) and ELEFAN run D (script 07).
"""
import importlib, cbop_config
importlib.reload(cbop_config)          # always use the latest cbop_config.py (Jupyter caches modules)
from cbop_config import *

rec, lng = load_clean()

LINF_G, K_G, src = get_growth()
M = 4.118 * K_G ** 0.73 * float(cfl_to_sfl(LINF_G)) ** -0.33
Lopt = LINF_G * 3 / (3 + M / K_G)
print(f"Growth used: Linf = {LINF_G:.1f} cm, K = {K_G:.3f} /yr  [{src}]")
print(f"  -> M = {M:.3f} /yr, M/K = {M / K_G:.2f}, Lopt = {Lopt:.1f} cm")


def indicators(x, w=None, l50=L50):
    x = np.asarray(x, float); w = np.ones_like(x) if w is None else np.asarray(w, float)
    tot = w.sum()
    return pd.Series({
        "n": len(x),
        "Pmat_%": 100 * w[x >= l50].sum() / tot,
        "Popt_%": 100 * w[(x >= 0.9 * Lopt) & (x <= 1.1 * Lopt)].sum() / tot,
        "Pmega_%": 100 * w[x > 1.1 * Lopt].sum() / tot,
        "Lmean": np.average(x, weights=w)})


rows = {"overall": indicators(lng["FL_cm"])}
rows["overall (L50 = %.0f cm)" % L50_SENS] = indicators(lng["FL_cm"], l50=L50_SENS)
rows["overall (raised by TN_Count)"] = indicators(lng["FL_cm"], lng["raise_w"])
for g, s in lng.groupby("fishing_season"):
    rows[f"season {g}"] = indicators(s["FL_cm"])
for g in SEASON_ORDER:
    s = lng[lng["monsoon_season"] == g]
    if len(s):
        rows[g] = indicators(s["FL_cm"])
for g in ["Sindh", "Balochistan"]:
    s = lng[lng["province"] == g]
    if len(s):
        rows[g] = indicators(s["FL_cm"])
if "maritime_zone" in lng and lng["maritime_zone"].notna().any():
    for g in ZONE_ORDER[:-1]:
        s = lng[lng["maritime_zone"] == g]
        if len(s):
            rows[g] = indicators(s["FL_cm"])
if "Fishing_Method" in lng:
    for g, s in lng.groupby(lng["Fishing_Method"].astype(str).str.strip()):
        if len(s) >= 30:
            rows[f"method {g}"] = indicators(s["FL_cm"])
# Sensitivity: indicators with published growth (Lopt depends on Linf and M/K)
lit_rows = []
sens_growth = dict(LIT_GROWTH)
_LD, _KD = get_elefan_run("D")
if _LD:
    sens_growth["ELEFAN run D (script 07, Linf fixed)"] = (_LD, _KD)
for name_, (Li_, Ki_) in sens_growth.items():
    if abs(Li_ - LINF_G) < 1e-6 and abs(Ki_ - K_G) < 1e-6:
        continue                                    # already the main row
    M_ = 4.118 * Ki_ ** 0.73 * float(cfl_to_sfl(Li_)) ** -0.33
    Lo_ = Li_ * 3 / (3 + M_ / Ki_)
    x_ = lng["FL_cm"].to_numpy(float)
    lit_rows.append({"growth": name_, "Linf_cm": Li_, "Linf_SFL_published": LIT_GROWTH_SFL[name_][0] if name_ in LIT_GROWTH_SFL else np.nan, "K_per_yr": Ki_, "M_Then2015": M_, "Lopt_cm": Lo_,
                     "Pmat_%": 100 * (x_ >= L50).mean(),
                     "Popt_%": 100 * ((x_ >= 0.9 * Lo_) & (x_ <= 1.1 * Lo_)).mean(),
                     "Pmega_%": 100 * (x_ > 1.1 * Lo_).mean()})
lit_rows.insert(0, {"growth": f"MAIN: {src}", "Linf_cm": LINF_G, "Linf_SFL_published": float(np.round(cfl_to_sfl(LINF_G), 1)), "K_per_yr": K_G, "M_Then2015": M, "Lopt_cm": Lopt,
                    "Pmat_%": 100 * (lng["FL_cm"] >= L50).mean(),
                    "Popt_%": 100 * ((lng["FL_cm"] >= 0.9 * Lopt) & (lng["FL_cm"] <= 1.1 * Lopt)).mean(),
                    "Pmega_%": 100 * (lng["FL_cm"] > 1.1 * Lopt).mean()})
save_table(pd.DataFrame(lit_rows).round(2), "T11c_froese_growth_sensitivity", index=False)
tab = pd.DataFrame(rows).T
tab["Pobj_%"] = tab["Pmat_%"] + tab["Popt_%"] + tab["Pmega_%"]     # Cope & Punt (2009) decision variable
save_table(tab.round(1), "T11_froese_indicators")
params = pd.Series({"growth_source": src, "Linf_cm": LINF_G, "K_per_yr": K_G, "M_Then2015": M, "M_over_K": M / K_G,
                    "Lopt_cm": Lopt, "Popt_lower_cm": 0.9 * Lopt, "Popt_upper_cm": 1.1 * Lopt,
                    "Pmega_threshold_cm": 1.1 * Lopt, "L50_cm": L50, "L50_sensitivity_cm": L50_SENS,
                    "L50_SFL_published": L50_SFL, "L50_sensitivity_SFL_published": L50_SENS_SFL,
                    "length_type": "curved fork length (CFL); SFL values converted with the lab equation"})
save_table(params.to_frame("value"), "T11b_froese_parameters")
print(tab.round(1))

# Figure: LF with indicator zones
edges = np.arange(np.floor(lng["FL_cm"].min() / BIN_WIDTH) * BIN_WIDTH, lng["FL_cm"].max() + BIN_WIDTH, BIN_WIDTH)
fig, ax = plt.subplots(figsize=(7, 3.8))
ax.axvspan(0.9 * Lopt, 1.1 * Lopt, color="#e4e3df", zorder=0, label=f"Lopt ± 10% ({0.9*Lopt:.0f}-{1.1*Lopt:.0f} cm)")
ax.hist(lng["FL_cm"], bins=edges, color=C_BAR, edgecolor="white", linewidth=0.8, zorder=2)
ax.axvline(L50, color="#0b0b0b", ls="--", lw=1, zorder=3, label=f"L50 = {L50:.0f} cm CFL ({L50_SFL:.0f} SFL)")
ax.axvline(1.1 * Lopt, color=C_TEXT2, ls=":", lw=1.2, zorder=3, label=f"Mega-spawner > {1.1*Lopt:.0f} cm")
ax.set_xlabel("Curved fork length (cm)"); ax.set_ylabel("Number of fish")
ov = tab.loc["overall"]
ax.set_title(f"Pmat {ov['Pmat_%']:.0f}%  ·  Popt {ov['Popt_%']:.0f}%  ·  Pmega {ov['Pmega_%']:.0f}%", fontsize=10)
ax.legend(frameon=False, fontsize=8)
savefig(fig, "F10_froese_indicators")

# Trend of Pmat (share of mature fish) over fishing seasons - a simple exploitation signal
ps = tab[tab.index.str.startswith("season ")]
if len(ps) > 1:
    fig, ax = plt.subplots(figsize=(6.5, 3.4))
    ax.plot(ps.index.str.replace("season ", ""), ps["Pmat_%"], "o-", color=C_BAR, lw=1.8, ms=5)
    ax.set_ylabel("Fish ≥ L50 (%)"); ax.set_ylim(0, max(100, ps["Pmat_%"].max() + 5))
    ax.set_title(f"Share of mature fish (≥ {L50:.0f} cm CFL) by fishing season", fontsize=10)
    savefig(fig, "F10b_Pmat_by_fishing_season")
