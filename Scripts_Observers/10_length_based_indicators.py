"""
10_length_based_indicators.py  -  Section 3.6.6 Froese (2004) length-based indicators
Pmat (% fish >= L50), Popt (% within Lopt ± 10%), Pmega (% > 1.1·Lopt)
Lopt = Linf · 3 / (3 + M/K). MAIN: M = 0.45 /yr, the composite adult M of the 2024 IOTC assessment (Artetxe-Arrate et
al. 2024; M_MAIN in cbop_config.py), with Farley et al. (2023) growth. Sensitivity rows (T11c) use Then et al. (2015):
M = 4.118 K^0.73 Linf^-0.33 for each published growth.
Observer lengths are fork length (FL, converted from the recorded curved length in script 01): Linf, L50 and
published growth are FL, as published; Lopt = Linf·3/(3+M/K).
Growth from get_growth() (GROWTH_FOR_DOWNSTREAM in cbop_config.py; default "published" = Farley et al. 2023, IOTC).
T11c repeats Popt / Pmega with the Oman Sea growth (Kaymaram et al. 2014, Hashemi et al. 2020) and ELEFAN run D (07).
GEAR NOTE: gillnets catch few large fish (dome-shaped mesh selectivity), so Pmega, Lmax5%/Linf and Lmean/Lopt partly
describe the gear, not only the stock; the ICES WKLIFE rules assume asymptotic (trawl/longline-type) selectivity. T11e
says which indicators are affected; read the table as a description of THIS fishery's catch.
T11d: bootstrap 95% confidence intervals of Pmat, Popt, Pmega and Pobj (N_BOOT resamples). Fish from the same record
  are not independent, so whole VESSEL-DAYS (one set per day) are resampled, and, as a stricter check, whole VESSELS.
  Given catch-weighted (catch-at-length, MAIN) and unweighted, for L50 = 101.7 (main) and 75 cm FL.
Weighting: MAIN rows use WEIGHTING_MAIN (default catch-weighted); T11 also has unweighted and capped-raising rows.
Pobj = Pmat + Popt + Pmega (Cope and Punt 2009).
T11e: ICES WKLIFE length-based indicators (Lc/Lmat, L25%/Lmat, Lmax5%/Linf, Pmega, Lmean/Lopt, Lmean/L_F=M) with status.
T11f: juvenile share by fishing season with bootstrap 95% CI.
Outputs: tables/T11, T11b (parameters), T11c, T11d, T11e, T11f; figures/F10 (indicators), F10b (Pmat by fishing season),
  F10c (CIs), F10d (juvenile share by season), F10e (indicator traffic-light table)
"""
N_BOOT = 1000            # bootstrap resamples for T11d
BOOT_SEED = 2026
import importlib, cbop_config
importlib.reload(cbop_config)          # always use the latest cbop_config.py (Jupyter caches modules)
from cbop_config import *

rec, lng = load_clean()

LINF_G, K_G, src = get_growth()
M = m_for_lopt(LINF_G, K_G, main=True)       # IOTC 2024 composite adult M (or Then 2015 if M_MAIN = "Then2015")
M_SRC = "IOTC 2024 composite M (Artetxe-Arrate et al. 2024)" if M_MAIN == "IOTC2024" else "Then et al. (2015)"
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


# MAIN rows use w_main (WEIGHTING_MAIN: default catch-weighted catch-at-length); comparison rows below.
rows = {"overall": indicators(lng["FL_cm"], lng["w_main"])}
rows["overall, L50 sensitivity = %.0f cm FL" % L50_SENS] = indicators(lng["FL_cm"], lng["w_main"], l50=L50_SENS)
if WEIGHTING_MAIN == "catch":
    rows["overall (unweighted)"] = indicators(lng["FL_cm"])
    rows["overall (unweighted), L50 sensitivity = %.0f cm FL" % L50_SENS] = indicators(lng["FL_cm"], l50=L50_SENS)
else:
    rows["overall (catch-weighted)"] = indicators(lng["FL_cm"], lng["w_catch"])
rows[f"overall (capped raising factors, P{RAISE_CAP_PCTL})"] = indicators(lng["FL_cm"], lng["w_catch_capped"])
rows[f"overall (raised to {ALT_UNIT.replace('_', '-')} instead)"] = indicators(lng["FL_cm"], lng["w_catch_alt"])
for g, s in lng.groupby("fishing_season"):
    rows[f"season {g}"] = indicators(s["FL_cm"], s["w_main"])
for g in SEASON_ORDER:
    s = lng[lng["monsoon_season"] == g]
    if len(s):
        rows[g] = indicators(s["FL_cm"], s["w_main"])
for g in ["Sindh", "Balochistan"]:
    s = lng[lng["province"] == g]
    if len(s):
        rows[g] = indicators(s["FL_cm"], s["w_main"])
if "maritime_zone" in lng and lng["maritime_zone"].notna().any():
    for g in ZONE_ORDER[:-1]:
        s = lng[lng["maritime_zone"] == g]
        if len(s):
            rows[g] = indicators(s["FL_cm"], s["w_main"])
if "Fishing_Method" in lng:
    for g, s in lng.groupby(lng["Fishing_Method"].astype(str).str.strip()):
        if len(s) >= 30:
            rows[f"method {g}"] = indicators(s["FL_cm"], s["w_main"])
# Sensitivity: indicators with published growth (Lopt depends on Linf and M/K)
lit_rows = []
sens_growth = dict(LIT_GROWTH)
_ELAB, _LD, _KD = get_elefan_sensitivity()     # implausible ELEFAN runs are not used
if _LD:
    sens_growth[_ELAB] = (_LD, _KD)
for name_, (Li_, Ki_) in sens_growth.items():
    if abs(Li_ - LINF_G) < 1e-6 and abs(Ki_ - K_G) < 1e-6:
        continue                                    # already the main row
    M_ = m_then(Li_, Ki_)
    Lo_ = Li_ * 3 / (3 + M_ / Ki_)
    x_ = lng["FL_cm"].to_numpy(float); w_ = lng["w_main"].to_numpy(float)
    lit_rows.append({"growth": name_, "Linf_cm": Li_, "K_per_yr": Ki_, "M_per_yr": M_, "M_source": "Then et al. (2015)", "Lopt_cm": Lo_,
                     "Pmat_%": wshare(x_ >= L50, w_),
                     "Popt_%": wshare((x_ >= 0.9 * Lo_) & (x_ <= 1.1 * Lo_), w_),
                     "Pmega_%": wshare(x_ > 1.1 * Lo_, w_)})
_x, _w = lng["FL_cm"].to_numpy(float), lng["w_main"].to_numpy(float)
lit_rows.insert(0, {"growth": f"MAIN: {src}", "Linf_cm": LINF_G, "K_per_yr": K_G, "M_per_yr": M, "M_source": M_SRC, "Lopt_cm": Lopt,
                    "Pmat_%": wshare(_x >= L50, _w),
                    "Popt_%": wshare((_x >= 0.9 * Lopt) & (_x <= 1.1 * Lopt), _w),
                    "Pmega_%": wshare(_x > 1.1 * Lopt, _w)})
save_table(pd.DataFrame(lit_rows).round(2), "T11c_froese_growth_sensitivity", index=False)
tab = pd.DataFrame(rows).T
tab["Pobj_%"] = tab["Pmat_%"] + tab["Popt_%"] + tab["Pmega_%"]     # Cope & Punt (2009) decision variable
save_table(tab.round(1), "T11_froese_indicators")
params = pd.Series({"growth_source": src, "Linf_cm": LINF_G, "K_per_yr": K_G, "M_per_yr": M, "M_source": M_SRC,
                    "M_Then2015_sensitivity": m_then(LINF_G, K_G), "M_over_K": M / K_G,
                    "Lopt_cm": Lopt, "Popt_lower_cm": 0.9 * Lopt, "Popt_upper_cm": 1.1 * Lopt,
                    "Pmega_threshold_cm": 1.1 * Lopt, "L50_cm": L50, "L50_sensitivity_cm": L50_SENS,
                    "L50_source": L50_SOURCE, "L50_sensitivity_source": L50_SENS_SOURCE, "weighting_main": WEIGHT_LABEL,
                    "length_type": "fork length (FL; recorded curved lengths converted with the lab equation)"})
save_table(params.to_frame("value"), "T11b_froese_parameters")

# ---------------------------------------------------------------- T11d bootstrap CIs (cluster = record or vessel)
def boot_ci(cluster_col, l50, weighted):
    d_ = lng[["FL_cm", "w_catch", cluster_col]].dropna(subset=["FL_cm", cluster_col]).copy()
    w_ = d_["w_catch"].to_numpy(float) if weighted else np.ones(len(d_))
    x_ = d_["FL_cm"].to_numpy(float)
    d_["w_all"] = w_
    d_["w_mat"] = w_ * (x_ >= l50)
    d_["w_opt"] = w_ * ((x_ >= 0.9 * Lopt) & (x_ <= 1.1 * Lopt))
    d_["w_mega"] = w_ * (x_ > 1.1 * Lopt)
    g_ = d_.groupby(cluster_col)[["w_all", "w_mat", "w_opt", "w_mega"]].sum().to_numpy()
    rng_ = np.random.default_rng(BOOT_SEED)
    idx_ = rng_.integers(0, len(g_), size=(N_BOOT, len(g_)))
    S_ = g_[idx_].sum(axis=1)                                   # N_BOOT x 4
    P_ = 100 * S_[:, 1:] / S_[:, [0]]
    P_ = np.column_stack([P_, P_.sum(axis=1)])                  # + Pobj
    est = 100 * g_[:, 1:].sum(0) / g_[:, 0].sum()
    est = np.append(est, est.sum())
    out_ = {}
    for j_, nm in enumerate(["Pmat_%", "Popt_%", "Pmega_%", "Pobj_%"]):
        lo_, hi_ = np.percentile(P_[:, j_], [2.5, 97.5])
        out_[nm] = round(float(est[j_]), 1)
        out_[nm.replace("_%", "_95CI")] = f"{lo_:.1f}-{hi_:.1f}"
    return out_

boot_rows = []
for l50_, l50lab in [(L50, f"L50 {L50:.1f} cm FL"), (L50_SENS, f"L50 {L50_SENS:.0f} cm FL")]:
    for wtd in [True, False] if WEIGHTING_MAIN == "catch" else [False, True]:
        for cl_, cllab in [("fishing_day_id", "vessel-days (sets)"), ("Reg_no", "vessels")]:
            if cl_ not in lng:
                continue
            main_ = (wtd == (WEIGHTING_MAIN == "catch")) and (l50_ == L50)   # MAIN = main weighting AND main L50
            r_ = {"L50": l50lab, "weighting": ("catch-weighted (catch-at-length)" if wtd else "unweighted") + (" - MAIN" if main_ else ""),
                  "role": "MAIN" if main_ else "sensitivity",
                  "resampling_unit": cllab, "units": int(lng[cl_].nunique()), "N_BOOT": N_BOOT}
            r_.update(boot_ci(cl_, l50_, wtd))
            boot_rows.append(r_)
T11d = pd.DataFrame(boot_rows)
save_table(T11d, "T11d_froese_indicators_bootstrap_CI", index=False)
t_ = T11d[T11d["resampling_unit"] == "vessels"].copy()
# one panel: the three Froese indicators for the main run (L50 101.7 cm FL, main weighting), with bootstrap
# 95% CI and their targets; the other runs are in table T11c
m_ = t_[t_["weighting"].str.contains("MAIN") & t_["L50"].str.contains(f"{L50_SFL:g}")]
m_ = m_.iloc[0] if len(m_) else t_.iloc[0]
fig, ax = plt.subplots(figsize=(7, 3.2))
inds_ = ["Pmat", "Popt", "Pmega"]; tg_ = {"Pmat": 100, "Popt": 100, "Pmega": 30}
for i_, ind in enumerate(inds_):
    lo_, hi_ = [float(v_) for v_ in str(m_[f"{ind}_95CI"]).split("-")]
    e_ = float(m_[f"{ind}_%"])
    ax.errorbar(e_, i_, xerr=[[e_ - lo_], [hi_ - e_]], fmt="o", color=C_BAR, ms=7, capsize=4, lw=1.5,
                label="estimate, 95% CI" if i_ == 0 else None)
    ax.text(hi_ + 2, i_, f"{e_:.1f}%", va="center", fontsize=8.5)
    ax.plot(tg_[ind], i_, marker="|", ms=16, mew=2.2, ls="none", color=C_MET, label="target (Froese 2004)" if i_ == 0 else None)
ax.set_yticks(range(3), ["Pmat (% mature)", "Popt (% at optimum length)", "Pmega (% mega-spawners)"])
ax.set_ylim(2.6, -0.6); ax.set_xlim(-2, 108); ax.grid(axis="y", visible=False)
ax.set_xlabel("Share of the catch (%)")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=2, fontsize=8.5, frameon=False)
ax.set_title("Froese length indicators with bootstrap 95% CI")
savefig(fig, "F10c_froese_indicators_CI")
print(T11d.to_string(index=False))
print(tab.round(1))

# Figure: LF with indicator zones
edges = class_edges(lng["FL_cm"].min(), lng["FL_cm"].max())
fig, ax = plt.subplots(figsize=(7.5, 4.2))
ax.axvspan(0.9 * Lopt, 1.1 * Lopt, color=C_MET, alpha=0.10, lw=0, zorder=0, label=f"Lopt ± 10% ({0.9*Lopt:.0f}-{1.1*Lopt:.0f} cm)")
wf_ = lng["w_main"].to_numpy(float)
h_, e_ = np.histogram(lng["FL_cm"], bins=edges, weights=100 * wf_ / wf_.sum()); m_ = e_[:-1] + np.diff(e_) / 2
ax.bar(m_, h_, width=0.92 * np.diff(e_), color=np.where(m_ < L50, C_JUV, C_MAT), zorder=2)
from matplotlib.patches import Patch as _P
_hj = [_P(color=C_JUV, label=f"juvenile (< L50): {100 - tab.loc['overall', 'Pmat_%']:.0f}% of catch"),
       _P(color=C_MAT, label=f"mature (≥ L50): {tab.loc['overall', 'Pmat_%']:.0f}%")]
ax.axvline(L50, color="black", ls="-", lw=1.1, zorder=3, label=L50_LABEL)
ax.axvline(L50_SENS, color="black", ls=":", lw=1.1, zorder=3, label=L50_SENS_LABEL)
ax.axvline(1.1 * Lopt, color=C_TEXT2, ls="--", lw=1, zorder=3, label=f"mega-spawner > {1.1*Lopt:.0f} cm")
ax.set_xlabel("Fork length (cm)"); ax.set_xlim(edges[0], LF_PLOT_XMAX)
ov = tab.loc["overall"]
ax.set_title(f"Catch length composition and Froese indicators: Pmat {ov['Pmat_%']:.1f}%, Popt {ov['Popt_%']:.1f}%, "
             f"Pmega {ov['Pmega_%']:.1f}%")
ax.set_ylabel("Catch (%, catch-weighted)")
ax.legend(handles=_hj + ax.get_legend_handles_labels()[0], frameon=False, fontsize=7.5, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.15))
savefig(fig, "F10_froese_indicators")

# Trend of Pmat (share of mature fish) over fishing seasons - a simple exploitation signal
ps = tab[tab.index.str.startswith("season ")]
if len(ps) > 1:
    fig, ax = plt.subplots(figsize=(6.5, 3.4))
    ax.plot(ps.index.str.replace("season ", ""), ps["Pmat_%"], "o-", color=C_BAR, lw=1.8, ms=5)
    ax.set_ylabel("Fish ≥ L50 (% of catch)"); ax.set_ylim(0, max(10, 1.3 * ps["Pmat_%"].max()))
    ax.set_title(f"Share of mature fish (≥ {L50:.0f} cm FL) by fishing season", fontsize=10)
    savefig(fig, "F10b_Pmat_by_fishing_season")

# ---------------------------------------------------------------- F10d juvenile share by fishing season, 95% CI
# CI: whole VESSELS resampled within each season (fish and sets of one vessel are not independent; resampling
# vessel-days gives intervals that are too narrow - see T11d). Seasons with few vessels get wide intervals.
jrows = []
rng_j = np.random.default_rng(BOOT_SEED)
for s_, d_ in lng.groupby("fishing_season"):
    g_ = d_.assign(_w=d_["w_main"], _wj=d_["w_main"] * (d_["FL_cm"] < L50)).groupby("Reg_no")[["_w", "_wj"]].sum().to_numpy()
    idx_ = rng_j.integers(0, len(g_), size=(min(N_BOOT, 500), len(g_)))
    S_ = g_[idx_].sum(axis=1)
    bs_ = 100 * S_[:, 1] / S_[:, 0]
    jrows.append({"fishing_season": s_, "juveniles_%": 100 * g_[:, 1].sum() / g_[:, 0].sum(),
                  "CI95_low": np.percentile(bs_, 2.5), "CI95_high": np.percentile(bs_, 97.5),
                  "fish_measured": len(d_), "vessels": len(g_), "vessel_days": int(d_["fishing_day_id"].nunique())})
T11f = pd.DataFrame(jrows)
save_table(T11f.round(2), "T11f_juvenile_share_by_fishing_season", index=False)
if len(T11f) > 1:
    fig, ax = plt.subplots(figsize=(7, 3.8))
    xs_ = np.arange(len(T11f))
    ax.fill_between(xs_, T11f["CI95_low"], T11f["CI95_high"], color=C_JUV, alpha=0.2, lw=0, label="95% CI (vessels resampled)")
    ax.plot(xs_, T11f["juveniles_%"], "o-", color=C_JUV, lw=1.8, label=f"juveniles (< {L50:.1f} cm FL) in the catch")
    ax.axhline(50, color=C_TEXT2, ls="--", lw=0.9, label="50% of the catch")
    ax.set_xticks(xs_, T11f["fishing_season"]); ax.set_ylim(0, 100)
    ax.set_ylabel("Juveniles (% of catch, catch-weighted)")
    ax.set_title("Juvenile share of the yellowfin catch by fishing season")
    ax.legend(loc="lower left", fontsize=8)
    savefig(fig, "F10d_juvenile_share_by_fishing_season")

# ---------------------------------------------------------------- T11e / F10e length-based indicators (ICES WKLIFE)
# Ratios against reference points used in ICES data-limited stock advice (ICES 2015, WKLIFE V):
#   Lc / Lmat > 1, L25% / Lmat > 1 (immatures conserved); Lmax5% / Linf > 0.8, Pmega > 30% (large fish conserved);
#   Lmean / Lopt > 0.9 (optimal yield); Lmean / L_F=M >= 1 (MSY proxy), L_F=M = 0.75 Lc + 0.25 Linf.
#   Lc = first length class with >= 50% of the modal frequency; Lmean = mean length of fish >= Lc.
def lbi(x, w):
    x = np.asarray(x, float); w = np.asarray(w, float)
    h_, e_ = np.histogram(x, bins=edges, weights=w)
    Lc_ = e_[np.argmax(h_ >= 0.5 * h_.max())]
    sel_ = x >= Lc_
    o_ = np.argsort(x)[::-1]; cw_ = np.cumsum(w[o_]) / w.sum()
    Lmax5_ = np.average(x[o_][cw_ <= 0.05], weights=w[o_][cw_ <= 0.05]) if (cw_ <= 0.05).any() else x.max()
    Lmean_ = np.average(x[sel_], weights=w[sel_]); LFM_ = 0.75 * Lc_ + 0.25 * LINF_G
    return [("Lc / Lmat", Lc_ / L50, 1.0, "> 1", "immatures conserved"),
            ("L25% / Lmat", wquantile(x, w, 0.25) / L50, 1.0, "> 1", "immatures conserved"),
            ("Lmax5% / Linf", Lmax5_ / LINF_G, 0.8, "> 0.8", "large fish conserved"),
            ("Pmega", 100 * w[x > 1.1 * Lopt].sum() / w.sum(), 30.0, "> 30%", "large fish conserved"),
            ("Lmean / Lopt", Lmean_ / Lopt, 0.9, "> 0.9", "optimal yield"),
            ("Lmean / L_F=M", Lmean_ / LFM_, 1.0, ">= 1", "MSY proxy")]
T11e = pd.DataFrame(lbi(lng["FL_cm"], lng["w_main"]), columns=["indicator", "value", "reference", "rule", "purpose"])
T11e["status"] = np.where(T11e["value"] >= T11e["reference"], "met", "not met")
# indicators that also reflect gillnet mesh selectivity (few large fish caught whatever the stock state)
T11e["affected_by_gillnet_selectivity"] = T11e["indicator"].map(
    {"Lc / Lmat": "partly (mesh size sets Lc)", "L25% / Lmat": "partly (mesh size)", "Lmax5% / Linf": "yes (dome-shaped)",
     "Pmega": "yes (dome-shaped)", "Lmean / Lopt": "yes", "Lmean / L_F=M": "yes (assumes asymptotic selectivity)"})
for s_, d_ in lng.groupby("fishing_season"):              # the same indicators by season, for the thesis table
    T11e[s_] = [v_ for _, v_, *_r in lbi(d_["FL_cm"], d_["w_main"])]
T11e["note"] = (f"Linf {LINF_G:.1f} cm FL ({src}), M {M:.2f} ({M_SRC}), Lopt {Lopt:.1f} cm, Lmat = L50 {L50:.1f} cm FL; "
                f"{WEIGHT_LABEL}; ICES (2015) WKLIFE V; Froese (2004). The WKLIFE rules assume asymptotic selectivity: "
                "for a gillnet fishery the 'not met' status of the large-fish indicators partly reflects the gear.")
save_table(T11e.round(3), "T11e_length_based_indicators_ICES", index=False)
fig, ax = plt.subplots(figsize=(7.5, 0.42 * len(T11e) + 1.3)); ax.axis("off")
ax.set_title("Length-based indicators against reference points (ICES WKLIFE; Froese 2004)")
hx_ = [0.01, 0.22, 0.40, 0.55, 0.70]
for j_, c_ in enumerate(["Indicator", "Value", "Reference", "Status", "Purpose"]):
    ax.text(hx_[j_], 0.95, c_, fontweight="bold", transform=ax.transAxes, va="center")
step_ = 0.85 / len(T11e)
for i_, r_ in T11e.reset_index(drop=True).iterrows():
    y_ = 0.86 - i_ * step_
    if i_ % 2:
        ax.add_patch(plt.Rectangle((0, y_ - step_ / 2), 1, step_, transform=ax.transAxes, color="#f5f5f5", lw=0))
    v_ = f"{r_['value']:.1f}%" if r_["indicator"] == "Pmega" else f"{r_['value']:.2f}"
    for j_, t_ in enumerate([r_["indicator"], v_, r_["rule"]]):
        ax.text(hx_[j_], y_, t_, transform=ax.transAxes, va="center")
    ok_ = r_["status"] == "met"
    ax.text(hx_[3], y_, "●", color=C_MET if ok_ else C_NOTMET, fontsize=14, transform=ax.transAxes, va="center")
    ax.text(hx_[3] + 0.04, y_, r_["status"], transform=ax.transAxes, va="center")
    ax.text(hx_[4], y_, r_["purpose"] + (" *" if str(r_["affected_by_gillnet_selectivity"]).startswith("yes") else ""),
            transform=ax.transAxes, va="center", color=C_TEXT2)
ax.text(0.01, 0.86 - len(T11e) * step_ + step_ / 2 - 0.035,
        "* also reflects gillnet mesh selectivity (few large fish are caught whatever the stock state)",
        transform=ax.transAxes, va="top", fontsize=8, color=C_TEXT2)
savefig(fig, "F10e_length_based_indicators_traffic_light")
