"""
14_thesis_figures.py  -  final thesis figure set (run LAST: after the R checks and after scripts 11 and 13 again)

What it does
  1. H_F05  BLICC sensitivity runs in one figure (F/K and SPR; MAIN with 90% credible interval, the other runs as
            posterior modes), from Output_R/tables/R14_BLICC_vs_catch_curve.csv. Replaces the 24 per-run BLICC plots.
  2. TH01   the natural mortality (M) values used in each method, side by side (one table for the Methods chapter).
  3. TH02   check: indicators with and without the few fish above the BLICC maximum length (195.3 cm FL).
  4. Thesis_figures folder (next to Output_Observers): the figures chosen for the thesis, copied and renamed in thesis
     order (Fig_3.01_..., Fig_4.01_..., Fig_5.01_..., Fig_A.01_... for the appendix), with
     Thesis_figure_list.csv / .xlsx: number, section, source file, draft caption, why it is in the thesis.
     Files not chosen are listed as "not used" with the reason (duplicates, R validation copies, crew-weight figures).

The selection follows the fisheries-science review of 7 Dec 2026 (claude/fisheries-science-review-7dec.md):
  main text = figures that carry a result or a method choice; appendix = supporting checks and sensitivity;
  not used = duplicates, R copies of Python figures, figures based on crew-estimated weights.
"""
import shutil
import numpy as np
import pandas as pd
import importlib, cbop_config
importlib.reload(cbop_config)
from cbop_config import *

LAB_FIG = Path(os.environ.get("LAB_OUT_DIR", str(OUT_DIR.parent / "Output_Lab"))) / "Figures"
R_FIG = R_OUT_DIR / "figures"
R_TAB = R_OUT_DIR / "tables"
THESIS_DIR = Path(os.environ.get("CBOP_THESIS_FIG", str(OUT_DIR.parent / "Thesis_figures")))
THESIS_DIR.mkdir(parents=True, exist_ok=True)


def rd(path):
    try:
        return pd.read_csv(path, encoding="utf-8-sig")
    except Exception:
        return None


# =================================================================== 1  H_F05 BLICC sensitivity runs
cmp_ = rd(R_TAB / "R14_BLICC_vs_catch_curve.csv")
if cmp_ is not None and len(cmp_):
    LBL = {"MAIN": "MAIN (logistic, catch-weighted)", "S1_dome": "dome-shaped selectivity",
           "S2_unweighted": "unweighted length frequency", "S3_Linf_Oman": "Oman growth (Linf 183 cm)",
           "S4_Mk_low": "M/K -25%", "S5_Mk_high": "M/K +25%", "S6_L50_75": "L50 = 75 cm FL",
           "S7_period1": "2012/13-2014/15", "S8_period2": "2015/16-2017/18"}
    d_ = cmp_.copy()
    d_["label"] = d_["run"].map(LBL).fillna(d_["description"])
    d_ = d_.iloc[::-1].reset_index(drop=True)                       # MAIN on top
    ys = np.arange(len(d_))
    main_ = d_["run"].eq("MAIN").to_numpy()
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.6), sharey=True)
    for a, (col, lo, hi, lab, sc) in zip(axes, [("Fk_median", "Fk_q05", "Fk_q95", "F/K (fishing mortality / K)", 1),
                                                 ("SPR_median", "SPR_q05", "SPR_q95", "SPR (% of unfished)", 100)]):
        v = d_[col].to_numpy(float) * sc
        a.axvline(v[main_][0], color=C_TEXT2, lw=0.8, ls=":", zorder=1)
        a.errorbar(v[main_], ys[main_], xerr=[v[main_] - d_.loc[main_, lo].to_numpy(float) * sc,
                                              d_.loc[main_, hi].to_numpy(float) * sc - v[main_]],
                   fmt="o", color=C_ACCENT, ms=7, capsize=3, zorder=3, label="MAIN: median, 90% credible interval")
        a.plot(v[~main_], ys[~main_], "o", color=C_BAR, ms=6, zorder=3, label="sensitivity: posterior mode")
        hi_main = float(d_.loc[main_, hi].iloc[0]) * sc
        for y_, x_, m_ in zip(ys, v, main_):           # MAIN value beside its interval, others above the point
            if m_:
                a.text(hi_main, y_, f"  {x_:.1f}", ha="left", va="center", fontsize=7.5, color=C_TEXT2)
            else:
                a.text(x_, y_ + 0.22, f"{x_:.1f}", ha="center", va="bottom", fontsize=7, color=C_TEXT2)
        a.set_xlabel(lab); a.set_xlim(left=0)
        a.grid(axis="y", visible=False)
    axes[0].set_yticks(ys, d_["label"], fontsize=8)
    axes[0].set_ylim(-0.6, len(d_) - 0.2)
    axes[1].legend(loc="lower right", fontsize=7.5, frameon=True, facecolor="white", edgecolor="none")
    fig.suptitle("BLICC: fishing pressure and SPR of the observed catch across model runs", fontsize=11)
    fig.tight_layout()
    savefig(fig, "H_F05_BLICC_sensitivity_runs")
else:
    print("H_F05 skipped: run R14_blicc.R first (Output_R/tables/R14_BLICC_vs_catch_curve.csv)")


# =================================================================== 2  TH01 natural mortality values
h03 = rd(TAB_DIR / "H03_mortality_summary.csv"); t11b = rd(TAB_DIR / "T11b_froese_parameters.csv")
getv = lambda t, k: (pd.to_numeric(t.set_index(t.columns[0]).loc[k].iloc[0], errors="coerce") if t is not None
                     and k in set(t[t.columns[0]]) else np.nan)
K_ = getv(h03, "K_per_yr")
rows = [
    ("Length-converted catch curve (script 09): F = Z - M, E = F/Z", getv(h03, "M_main"),
     "IOTC 2024 M-at-age (Lorenzen), averaged over the lengths used in the regression (71-159 cm FL)",
     "M must match the fish whose decline gives Z"),
    ("Froese / ICES indicators (script 10): Lopt, L_F=M", getv(t11b, "M_per_yr"),
     "IOTC 2024 composite (age-aggregated) M",
     "Lopt depends on adult M/K; a single composite value is the usual input"),
    ("BLICC prior (R14): M/K at the reference length 101.7 cm", 1.6347 * K_ if np.isfinite(K_) else np.nan,
     "IOTC 2024 M at the reference length, as M/K = 1.63 with K = 0.35",
     "BLICC scales M with length (Lorenzen) from this reference value"),
]
cc_ = rd(R_TAB / "R14_BLICC_summary.csv")
if cc_ is not None:
    mk_ = cc_[(cc_["run"] == "MAIN") & (cc_["variable"] == "Mk") & (cc_["source"] == "dr_df")]
    if len(mk_) and np.isfinite(K_):
        rows.append(("BLICC posterior (R14 MAIN)", float(mk_["median"].iloc[0]) * K_,
                     "posterior median of M/K x K", "the data moved M/K little from the prior (SD 0.1)"))
rows.append(("Break-even M for F > M (catch curve)", getv(h03, "M_breakeven_Z_half"),
             "Z / 2", "F > M (E > 0.5) holds only if M is below this value"))
TH01 = pd.DataFrame(rows, columns=["used in", "M per year", "source", "why this value"])
TH01["M per year"] = TH01["M per year"].round(3)
save_table(TH01, "TH01_natural_mortality_values", index=False)
print(TH01.to_string(index=False))


# =================================================================== 3  TH02 fish above the BLICC maximum length
_, lng_ = load_clean()
LOPT_ = getv(t11b, "Lopt_cm") if np.isfinite(getv(t11b, "Lopt_cm")) else 118.86
w_, L_ = lng_["w_catch"], lng_["FL_cm"]
def _ind(m):
    ww, LL = w_[m], L_[m]
    return {"fish": int(m.sum()), "Pmat_%": 100 * ww[LL >= L50].sum() / ww.sum(),
            "Pmega_%": 100 * ww[LL >= 1.1 * LOPT_].sum() / ww.sum(),
            "Lmean_cm": (ww * LL).sum() / ww.sum(), "Pmat_unweighted_%": 100 * (LL >= L50).mean()}
TH02 = pd.DataFrame([dict(set="all measured fish", **_ind(L_ > 0)),
                     dict(set="without fish > 195.3 cm FL (BLICC maximum)", **_ind(L_ <= 195.3))]).round(2)
save_table(TH02, "TH02_check_fish_above_195cm", index=False)
print(TH02.to_string(index=False))


# =================================================================== 3b TH_F01 observer catch vs laboratory sample lengths
# The lab fish were sampled at Karachi Fish Harbour (port sampling): on each sampling day the SMALLEST yellowfin landed
# were selected and measured in the laboratory, so the lab sample is size-targeted, not random. This figure shows
#   - which part of the observed catch the lab LWR covers (lab length range; outside it the LWR is extrapolated),
#   - that the lab sample has (almost) no fish at L50 = 101.7 cm FL, so lab maturity cannot estimate L50.
LAB_CLEAN = LAB_FIG.parent / "Data" / "L01_lab_clean.csv"
lab_ = rd(LAB_CLEAN)
if lab_ is not None and "sfl" in lab_:
    from matplotlib.patches import Patch
    Ll_ = pd.to_numeric(lab_["sfl"], errors="coerce").dropna()
    Ll_ = Ll_[Ll_ > 0]
    ed_ = class_edges(min(L_.min(), Ll_.min()), LF_PLOT_XMAX)
    ho_, _ = np.histogram(L_, bins=ed_, weights=w_)
    ho_ = 100 * ho_ / w_.sum()                                    # % of the observed catch (catch-weighted)
    hl_, _ = np.histogram(Ll_, bins=ed_)
    hl_ = 100 * hl_ / len(Ll_)                                    # % of the lab fish
    lo_, hi_ = float(Ll_.min()), float(Ll_.max())
    in_ = 100 * w_[(L_ >= lo_) & (L_ <= hi_)].sum() / w_.sum()
    above_ = 100 * w_[L_ > hi_].sum() / w_.sum()
    n_mat_ = int((Ll_ >= L50).sum())
    fig, ax = plt.subplots(figsize=(8.5, 4.4))
    ax.axvspan(lo_, hi_, color="#e6e6e6", zorder=0)
    mid_ = (ed_[:-1] + ed_[1:]) / 2
    ax.bar(mid_, ho_, width=np.diff(ed_) * 0.95, color=np.where(mid_ < L50, C_JUV, C_MAT), zorder=2)
    ax.step(ed_, np.r_[hl_, hl_[-1]], where="post", color="#333333", lw=1.4, zorder=3)
    ax.axvline(L50, color="black", lw=1.1, zorder=4)
    ax.axvline(L50_SENS, color="black", lw=1.1, ls=":", zorder=4)
    ax.set_xlim(ed_[0], LF_PLOT_XMAX); ax.set_ylim(0, 1.12 * max(ho_.max(), hl_.max()))
    ax.set_xlabel("Fork length (cm)"); ax.set_ylabel("% of fish")
    ax.set_title("Fork length: observed catch and laboratory sample")
    ax.legend(handles=[Patch(color=C_JUV, label="observed catch, juvenile (< L50)"),
                       Patch(color=C_MAT, label="observed catch, mature (≥ L50)"),
                       plt.Line2D([], [], color="#333333", lw=1.4, label=f"laboratory sample (n = {len(Ll_):,})"),
                       Patch(color="#e6e6e6", label=f"laboratory length range ({lo_:.1f}-{hi_:.1f} cm FL)"),
                       plt.Line2D([], [], color="black", lw=1.1, label=L50_LABEL),
                       plt.Line2D([], [], color="black", ls=":", lw=1.1, label=L50_SENS_LABEL)],
              loc="upper right", fontsize=7.5, frameon=True, facecolor="white", edgecolor="#dddddd")
    ax.text(0.99, 0.40, f"{in_:.0f}% of the observed catch lies in the laboratory range\n"
                        f"{above_:.1f}% is larger (lab LWR extrapolated)\n"
                        f"laboratory fish ≥ L50: {n_mat_} of {len(Ll_):,}",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.5, color=C_TEXT2)
    savefig(fig, "TH_F01_observed_catch_vs_lab_sample_lengths")
    TH03 = pd.DataFrame([{"lab_fish": len(Ll_), "lab_FL_min_cm": round(lo_, 1), "lab_FL_max_cm": round(hi_, 1),
                          "lab_FL_median_cm": round(float(Ll_.median()), 1), "lab_fish_at_or_above_L50": n_mat_,
                          "pct_observed_catch_in_lab_range": round(in_, 1),
                          "pct_observed_catch_above_lab_range": round(above_, 1),
                          "pct_observed_catch_below_lab_range": round(100 - in_ - above_, 1),
                          "note": "lab = port sampling at Karachi Fish Harbour, smallest yellowfin landed each day "
                                  "(size-targeted, not random); observed catch catch-weighted"}])
    save_table(TH03, "TH03_observed_catch_vs_lab_length_range", index=False)
    print(TH03.T.to_string())
else:
    print(f"TH_F01 skipped: lab file not found ({LAB_CLEAN}); run the lab scripts first")


# =================================================================== 4  thesis figure set
# (section, source folder, file stem, draft caption, why)   folders: obs = figures, map = maps, R = Output_R, lab = lab
MAIN = [
    # ---- Chapter 3 Materials and methods
    ("3", "map", "M00c_study_area", "Study area, maritime zones and fishing positions of the observed gillnet vessels with yellowfin, 2012/13-2017/18.", "study area"),
    ("3", "map", "M08_landing_ports", "Main landing ports of the observed fleet.", "fleet and landings"),
    ("3", "lab", "L02_F01_SFL_CFL", "Straight fork length vs curved fork length (laboratory): the conversion applied to all crew-recorded lengths.", "length conversion used everywhere"),
    # ---- 4.1 Coverage, sampling and data quality
    ("4.1", "obs", "F11_effort_by_fishing_season", "Observed vessels, trips and fishing days by fishing season (Aug-May).", "observer coverage"),
    ("4.1", "obs", "F12_fishing_days_season_month", "Observed fishing days by fishing season and month (June-July closed).", "seasonal coverage"),
    ("4.1", "map", "M05_fishing_days_grid", "Observed fishing days per 0.5° cell (log scale).", "spatial effort"),
    ("4.1", "obs", "C_F07_catch_by_calendar_year", "Yellowfin caught (numbers) by the observed vessels per calendar year; hatched = part-year. Not raised to the fleet.", "yearly catch for comparison with IOTC"),
    ("4.1", "map", "C_M11_catch_by_calendar_year_1deg", "Yellowfin caught (numbers) by the observed vessels per 1° cell and calendar year.", "where the catch came from each year"),
    ("4.1", "obs", "F18_sampling_intensity_fish_per_1000kg", "Fish measured per 1,000 kg of yellowfin catch by season and quarter, against the IOTC minimum (1 fish per 1,000 kg).", "sampling intensity behind the raising"),
    ("4.1", "obs", "W_F05_reported_vs_length_based_catch", "Crew-reported catch weight vs weight calculated from length (laboratory LWR), kg.", "crew weights biased low: why numbers are used"),
    # ---- 4.2 Length frequency (objective 1)
    ("4.2", "obs", "F01_LF_overall", "Fork length frequency, all seasons: catch-weighted (bars) and unweighted (outline); dashed line L50 = 101.7 cm FL.", "objective 1"),
    ("4.2", "obs", "F19_weighting_comparison", "Juvenile share of the catch by fishing season under the three weightings.", "weighting choice is a main result"),
    ("4.2", "obs", "F02b_catch_at_length_by_fishing_season", "Catch-at-length by fishing season, split at L50.", "objective 1 by season"),
    ("4.2", "obs", "F03_LF_by_monsoon_season", "Fork length frequency by monsoon season.", "seasonal pattern"),
    ("4.2", "obs", "F14_LF_by_month_all_years", "Fork length frequency by month, all seasons pooled.", "monthly modes (recruitment of small fish)"),
    # ---- 4.3 Temporal and spatial variation (objective 3)
    ("4.3", "obs", "F21_length_model_adjusted_means", "Length model: raw and adjusted mean FL by fishing season, month and maritime zone.", "objective 3, effects separated"),
    ("4.3", "obs", "F22_length_model_effects_and_trend", "Length model: partial R² of each factor and the season trend with and without vessel (CR1 95% CI; wild cluster bootstrap p in T09g).", "trend inference"),
    ("4.3", "map", "M03_mean_FL_grid", "Catch-weighted mean fork length per 0.5° cell.", "spatial size pattern"),
    ("4.3", "map", "M04_pct_below_L50_grid", "Juveniles (< L50) as % of the catch per 0.5° cell.", "juvenile grounds"),
    ("4.3", "obs", "C_F06_size_categories_by_maritime_zone", "Size categories of the catch by maritime zone (catch-weighted).", "management zones (EEZ, territorial sea, high seas)"),
    # ---- 4.4 Growth and age (objective 2)
    ("4.4", "R", "R07_F02_Rn_response_surface_TropFishR", "ELEFAN score surface over Linf and K (TropFishR) with published growth parameters: growth is not identifiable from these data.", "why published growth is used"),
    ("4.4", "obs", "A_F03_modal_progression", "Monthly length modes and the growth predicted by each published curve.", "check of Farley et al. (2023) growth"),
    ("4.4", "obs", "A_F04_age_composition_by_curve", "Age composition of the catch by growth curve and weighting (cohort slicing).", "age depends on the growth curve"),
    # ---- 4.5 Length-weight
    ("4.5", "lab", "L03_F01_LWR", "Length-weight relationship of laboratory yellowfin (SFL 38-96.5 cm).", "LWR used for all weights"),
    ("4.5", "lab", "L05_F01_LWR_vs_published", "Laboratory LWR compared with published Indian Ocean relationships.", "validation of the LWR"),
    ("4.5", "obs", "TH_F01_observed_catch_vs_lab_sample_lengths", "Fork length of the observed catch (catch-weighted, bars) and of the laboratory sample (line; port sampling at Karachi Fish Harbour, the smallest yellowfin landed on each sampling day). Grey band = laboratory length range, where the laboratory LWR applies; almost no laboratory fish reach L50, so laboratory maturity cannot estimate L50.", "links the lab sample to the catch"),
    ("4.5", "lab", "L05_F03_observer_weight_ratio", "Crew-recorded catch weight divided by predicted weight, by number of fish per catch record (blue: laboratory LWR, fully measured records inside the laboratory length range; grey: Kaymaram et al. 2014, all records). Recorded weights are close to predicted for single fish and fall further below it as records hold more fish.", "why catch rates are given in numbers"),
    # ---- 4.6 Mortality and exploitation
    ("4.6", "obs", "H_F01_catch_curve", "Length-converted catch curve (catch-weighted, Farley growth): Z, M, F and E.", "total mortality"),
    ("4.6", "obs", "H_F04_Z_and_E_across_runs", "Z (95% CI) and E across the main and sensitivity runs.", "robustness of Z and E"),
    ("4.6", "R", "R14_BLICC_MAIN_fit", "BLICC main run: observed and expected length frequency.", "model fit"),
    ("4.6", "R", "R14_BLICC_MAIN_selectivity", "BLICC main run: estimated gillnet selectivity.", "selectivity"),
    ("4.6", "obs", "H_F05_BLICC_sensitivity_runs", "BLICC F/K and SPR of the observed catch across runs (MAIN with 90% credible interval; others posterior modes). Local, equilibrium values: not stock status.", "sensitivity in one figure"),
    # ---- 4.7 Length-based indicators
    ("4.7", "obs", "F10c_froese_indicators_CI", "Froese indicators (Pmat, Popt, Pmega) with bootstrap 95% CI and targets.", "indicators"),
    ("4.7", "obs", "F10d_juvenile_share_by_fishing_season", "Juvenile share of the catch by fishing season with 95% CI.", "juvenile catch over time"),
    ("4.7", "obs", "F10e_length_based_indicators_traffic_light", "Length-based indicators against reference points (ICES WKLIFE; Froese 2004).", "summary for management"),
    # ---- 4.8 Catch rates
    ("4.8", "obs", "C_F05_nominal_vs_standardised_cpue", "Nominal and standardised (delta-lognormal) CPUE in numbers per set, relative to the mean; open points: < 6 vessels.", "catch rate of the observed fleet"),
    ("4.8", "map", "C_M03_cpue_numbers_1deg", "Yellowfin per set (numbers) per 1° cell.", "where catch rates are high"),
    # ---- 4.9 Laboratory biology
    ("4.9", "lab", "L01_F02_length_range", "Length distribution of laboratory yellowfin (port sampling at Karachi Fish Harbour; the smallest yellowfin landed on each sampling day were selected, so the sample is size-targeted, not random).", "lab sample"),
    ("4.9", "lab", "L03_F03_Kn_by_month", "Relative condition (Kn) of laboratory yellowfin by month.", "condition"),
    ("4.9", "lab", "L04_F01_sex_ratio_month", "Sex ratio by month (95% CI).", "reproduction"),
    ("4.9", "lab", "L04_F02_maturity_month", "Maturity stages by month (macroscopic).", "reproduction"),
    ("4.9", "lab", "L04_F03_GSI_month", "Gonadosomatic index by month.", "spawning season"),
    # ---- Chapter 5 Discussion
    ("5", "obs", "L_F02_growth_curves_literature", "Growth curves: published studies and this study.", "growth in context"),
    ("5", "obs", "L_F03_mortality_comparison", "Z and E: this study and published studies.", "mortality in context"),
    ("5", "lab", "L05_F02_b_comparison", "Length-weight exponent b: laboratory vs published studies.", "LWR in context"),
]
APPENDIX = [
    ("obs", "QC_digit_preference", "Digit preference in recorded lengths."),
    ("obs", "QC_F02_within_day_records_and_raising", "Records per vessel-day and raising factors."),
    ("obs", "F13_trip_timeline_by_vessel", "Observed trips per vessel."),
    ("map", "M06_fishing_days_by_season", "Fishing positions by fishing season."),
    ("map", "M07_fishing_days_by_maritime_zone", "Fishing positions by maritime zone."),
    ("map", "M_QC_position_checks_and_corrections", "Position checks and corrections."),
    ("map", "C_M01_effort_sets_1deg", "Observed sets per 1° cell (IOTC grid)."),
    ("map", "C_M07_size_sampling_5deg", "Fish measured per 5° cell (IOTC size grid)."),
    ("map", "C_M10_catch_by_quarter_1deg", "Yellowfin caught (numbers) by the observed vessels per 1° cell and calendar quarter."),
    ("obs", "F02_LF_by_fishing_season", "Fork length frequency by fishing season (panels)."),
    ("obs", "F05_bhattacharya_overall", "Bhattacharya plot: length modes."),
    ("obs", "F06_box_fishing_season", "Fork length by fishing season (boxes)."),
    ("obs", "F07_box_monsoon_season", "Fork length by monsoon season (boxes)."),
    ("obs", "F04_LF_by_province", "Fork length frequency by province."),
    ("obs", "F08_box_province", "Fork length by province."),
    ("obs", "F09_ecdf_province", "Cumulative length distributions by province."),
    ("obs", "F15_LF_by_fishing_method", "Fork length by fishing method."),
    ("obs", "F16_method_share_by_season", "Fishing method share by season."),
    ("obs", "F20_trend_vessel_turnover", "Mean length by season: all vessels, core vessels and within-vessel trend."),
    ("map", "M01_positions_by_size_class", "Positions of measured yellowfin by size category."),
    ("map", "M02_hotspot_records", "Yellowfin catch records per 0.5° cell."),
    ("map", "M02b_hotspot_records_without_uncertain_positions", "As M02 without uncertain positions."),
    ("map", "C_M05_mean_FL_1deg", "Mean fork length per 1° cell (IOTC grid)."),
    ("map", "C_M06_pct_juveniles_1deg", "Juvenile % per 1° cell (IOTC grid)."),
    ("map", "C_M08_size_categories_5deg", "Size categories per 5° cell (IOTC size grid)."),
    ("R", "R07_F01_K_scan_TropFishR", "ELEFAN K-scan (TropFishR)."),
    ("R", "R07_F04_restructured_LFQ_Farley_growth", "Restructured length frequencies with Farley growth."),
    ("obs", "A_F01_growth_curves_age", "Published growth curves used for ageing."),
    ("obs", "A_F02_catch_at_age_by_fishing_season", "Catch-at-age by fishing season."),
    ("map", "A_M01_mean_age_1deg", "Mean age per 1° cell."),
    ("map", "A_M02_pct_age0_1deg", "Age-0 % per 1° cell."),
    ("obs", "H_F02_probability_of_capture", "Probability of capture by length."),
    ("obs", "H_F03_Z_by_fishing_season", "Z by fishing season (steady state assumed within each season)."),
    ("R", "R14_BLICC_MAIN_residuals", "BLICC main run residuals."),
    ("obs", "F10_froese_indicators", "Froese indicators on the length frequency."),
    ("obs", "C_F01_cpue_by_fishing_season", "Nominal CPUE by fishing season."),
    ("obs", "C_F02_cpue_by_month", "Nominal CPUE by month."),
    ("obs", "C_F04_juveniles_and_mature_per_set_by_season", "Juveniles and mature fish per set by season."),
    ("map", "C_M04_juveniles_per_1000_sets_1deg", "Juveniles per set per 1° cell."),
    ("obs", "W_F01_length_weight", "Crew-recorded weight vs length (data-quality check)."),
    ("obs", "W_F02_weight_crosscheck", "Recorded vs predicted weight per fish."),
    ("obs", "W_F04_length_and_weight_by_record_size", "Length and weight by number of fish per record."),
    ("lab", "L01_F01_samples_per_month", "Laboratory samples per month."),
    ("lab", "L02_F02_girth_height", "Girth and body height vs length."),
    ("lab", "L03_F02_LWR_by_sex", "Laboratory LWR by sex."),
    ("lab", "L03_F04_FultonK_by_month", "Fulton's K by month."),
    ("lab", "L04_F04_gonad_length_index_month", "Gonad length index by month."),
    ("lab", "L04_F05_maturity_ogive", "Maturity ogive (indicative: 14 mature fish)."),
    ("lab", "L04_F06_age_of_lab_fish", "Age of laboratory fish (Farley growth)."),
    ("obs", "L_F01_auximetric_plot", "Auximetric plot."),
]
NOT_USED = {
    "F17_nominal_cpue_by_fishing_season": "duplicate of C_F01 (script 12)",
    "C_M02_cpue_kg_1deg": "crew-estimated weights (biased low); C_M03 numbers used",
    "W_F03_condition_by_month": "crew-estimated weights: not biological condition",
    "L_F04_length_weight_b_comparison": "observer b from crew weights; L05_F02 (laboratory) used",
    "A_M03_mean_age_comparison_growth_1deg": "growth sensitivity: A_F04 covers it",
    "L02_F03_body_shape_by_month": "morphometrics detail (table only)",
    "R07_F03_K_sensitivity_bin_MA_TropFishR": "ELEFAN detail; R07_F02 shows the point",
    "R07b_F01_catch_at_age_by_growth_curve": "R copy of A_F04",
}
R_COPY = ("R04_", "R05_", "R06_", "R08_", "R09_", "R10_", "R12_", "RL_")
FOLD = {"obs": FIG_DIR, "map": MAP_DIR, "R": R_FIG, "lab": LAB_FIG}

for old_ in THESIS_DIR.glob("Fig_*.png"):              # no stale numbering from an earlier run
    old_.unlink()
rows, used = [], set()
num_ = {}
for sec, fold, stem, cap, why in MAIN:
    ch = sec.split(".")[0]
    num_[ch] = num_.get(ch, 0) + 1
    n_ = f"{ch}.{num_[ch]}"
    src = FOLD[fold] / f"{stem}.png"
    ok = src.exists()
    if ok:
        shutil.copy2(src, THESIS_DIR / f"Fig_{ch}.{num_[ch]:02d}_{stem}.png")
    rows.append({"figure": f"Figure {n_}", "use": "main text", "section": sec, "file": stem, "folder": str(src.parent),
                 "draft caption": cap, "why in the thesis": why, "status": "copied" if ok else "MISSING: run its script"})
    used.add(stem)
for k_, (fold, stem, cap) in enumerate(APPENDIX, 1):
    src = FOLD[fold] / f"{stem}.png"
    ok = src.exists()
    if ok:
        shutil.copy2(src, THESIS_DIR / f"Fig_A.{k_:02d}_{stem}.png")
    rows.append({"figure": f"Figure A.{k_}", "use": "appendix", "section": "Appendix", "file": stem,
                 "folder": str(src.parent), "draft caption": cap, "why in the thesis": "supporting check / sensitivity",
                 "status": "copied" if ok else "MISSING: run its script"})
    used.add(stem)
for fold, dir_ in FOLD.items():                       # everything else that exists: listed as not used, with the reason
    for p_ in sorted(Path(dir_).glob("*.png")) if Path(dir_).exists() else []:
        st_ = p_.stem
        if st_ in used or st_.startswith("_"):
            continue
        why_ = NOT_USED.get(st_) or ("R validation copy of a Python figure" if st_.startswith(R_COPY) else
                                     "summarised in H_F05" if st_.startswith("R14_BLICC_S") else
                                     "retired or superseded" if st_ in RETIRED_FIGURES else "not selected")
        rows.append({"figure": "", "use": "not used", "section": "", "file": st_, "folder": str(p_.parent),
                     "draft caption": "", "why in the thesis": why_, "status": ""})
        used.add(st_)
FL_ = pd.DataFrame(rows)
FL_.to_csv(THESIS_DIR / "Thesis_figure_list.csv", index=False, encoding="utf-8-sig")
with pd.ExcelWriter(THESIS_DIR / "Thesis_figure_list.xlsx", engine="openpyxl") as w:
    FL_.to_excel(w, sheet_name="figures", index=False)
    TH01.to_excel(w, sheet_name="M values (Methods)", index=False)
    TH02.to_excel(w, sheet_name="fish above 195 cm", index=False)
    for ws in w.book.worksheets:
        for col in ws.columns:
            ws.column_dimensions[col[0].column_letter].width = min(80, max(len(str(c.value or "")) for c in col) + 2)
save_table(FL_, "S04_thesis_figure_list", index=False)
n_main = int((FL_["use"] == "main text").sum()); n_app = int((FL_["use"] == "appendix").sum())
miss = FL_[FL_["status"].str.startswith("MISSING")]
print(f"\nThesis figures: {n_main} main text, {n_app} appendix, {int((FL_['use'] == 'not used').sum())} not used "
      f"-> {THESIS_DIR}")
if len(miss):
    print("MISSING (run the script that makes them):", ", ".join(miss["file"]))
