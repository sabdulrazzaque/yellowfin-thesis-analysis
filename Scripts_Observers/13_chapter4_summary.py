"""
13_chapter4_summary.py  -  one workbook for writing Chapter 4 (run LAST)
Collects the results of scripts 01-12 (including 07b) into  Output/Chapter4_summary.xlsx  (and CSV copies tables/S01, S02):
  1 Data quality     assessment of the crew-based (third-party) observations: what was removed and why,
                     GPS quality, length-recording quality (digit preference), repeated records, weight consistency
  2 Coverage         years, vessels, trips, fishing days observed
  3 Key results      one line per thesis result: length frequency, temporal / spatial tests, growth, LWR,
                     mortality and exploitation, Froese indicators, fishing-method check, length model (T09e-T09g),
                     nominal and standardised CPUE (C01, C13), IOTC reference points (L03)
  4 Output guide     which table / figure answers which thesis objective and section
  5 Figure index     every figure and map in thesis order, with its section, file and a draft caption (also S03)
Anything not yet run shows "not available (run script NN)".
"""
import importlib, cbop_config
importlib.reload(cbop_config)          # always use the latest cbop_config.py (Jupyter caches modules)
from cbop_config import *

NA = "not available (run script {})"

def rd(name, script, **kw):
    p = TAB_DIR / f"{name}.csv"
    if p.exists():
        try:
            return pd.read_csv(p, **kw)
        except Exception:
            return None
    return None

def val(df, row_col, row_val, col, script, fmt="{:.2f}"):
    try:
        v = df.loc[df[row_col].astype(str) == str(row_val), col].iloc[0]
        return fmt.format(v) if isinstance(v, (int, float, np.floating, np.integer)) and pd.notna(v) else str(v)
    except Exception:
        return NA.format(script)

rec, lng = load_clean()
allrec = load_all() if CLEAN_ALL.exists() else None

# =================================================================== 1 DATA QUALITY
dq = []
def q(area, item, value, note=""):
    dq.append({"area": area, "check": item, "result": value, "note": note})

log = rd("QC_01_filter_log", "01")
if log is not None:
    for _, r in log.iterrows():
        q("Records retained", r["step"].strip(), int(r["records"]))
for name, label in [("QC_00_records_in_closed_season", "records dated in closed season (Jun-Jul), removed"),
                    ("QC_01b_exact_duplicates_removed", "exact duplicate records removed"),
                    ("QC_01c_lengths_out_of_range", f"recorded lengths outside {FL_MIN_RECORDED}-{FL_MAX_RECORDED} cm, removed"),
                    ("QC_03_repeated_catch_signatures", "yellowfin records repeated identically on another trip (check sheets)")]:
    d = rd(name, "01")
    q("Records removed / flagged", label, len(d) if d is not None else NA.format("01"))
v8 = rd("QC_08_vessel_list_check", "01")
if v8 is not None:
    q("Vessels", f"listed vessels found in {START_DATE[:7]} to {END_DATE[:7]}",
      f"{int(v8['found_in_period'].astype(str).str.lower().eq('true').sum())} of {len(v8)}")
g = rd("QC_02_gps_flags", "01", index_col=0)
if g is not None:
    tot = g.sum()
    for col in g.columns:
        ok_ = g.loc["ok", col] if "ok" in g.index else 0
        q("GPS", f"{col}: valid 'DD.MM.mmm' values", f"{100 * ok_ / tot[col]:.1f}% ({int(ok_)} of {int(tot[col])})")
    for flag in ["invalid_minutes", "two_part_as_deg_min", "two_part_as_decimal", "two_part_unresolved", "missing"]:
        if flag in g.index:
            q("GPS", f"values flagged '{flag}' (all 4 columns)", int(g.loc[flag].sum()))
ps = rd("QC_02b_position_source", "01", index_col=0)
if ps is not None:
    n = ps.loc[[i for i in ps.index if i in ("SNS", "HNS", "none", "on_land")], "records"].sum()
    for i, r in ps.iterrows():
        q("GPS", f"position used / flag: {i}", f"{int(r['records'])}" + (f" ({100 * r['records'] / n:.1f}%)" if i in ("SNS", "HNS", "none", "on_land") else ""))
dp = rd("QC_05_digit_preference", "01", index_col=0)
if dp is not None:
    q("Length recording", "share of lengths ending in 0 or 5 (expected 20%)", f"{dp.loc['share_0_or_5_%', 'percent']:.1f}%")
    q("Length recording", "binomial test: more 0/5 endings than expected, p", f"{dp.loc['binomial_0/5_>20% (p)', 'percent']:.3g}")
    q("Length recording", "chi-square: all 10 end digits equally used, p", f"{dp.loc['chi2_uniform_10_digits (stat, p)', 'percent']:.3g}")
if len(rec):
    nl = rec[["Length_1_cm", "Length_2_cm", "Length_3_cm"]].notna().sum(axis=1)
    q("Length recording", "yellowfin records with at least one length", f"{100 * (nl > 0).mean():.1f}%")
    q("Length recording", "fish measured / fish counted (TN_Count)", f"{len(lng)} / {int(rec['TN_Count'].sum())} "
      f"({100 * len(lng) / max(rec['TN_Count'].sum(), 1):.1f}%)")
w5 = rd("W05_weight_crosscheck_by_season", "08", index_col=0)
if w5 is not None and "all" in w5.index:
    q("Length type", "observer fork length", "fork length (FL), converted from the recorded curved length",
      f"FL = {SFL_FROM_CFL[0]} + {SFL_FROM_CFL[1]}·CFL (lab Table L2); published values used as published (FL)")
    q("Weight consistency", "median recorded / predicted weight per fish (lab LWR on FL)", f"{w5.loc['all', '50%']:.2f}", "1.00 = consistent")
    if "median_ratio_vs_Kaymaram2014" in w5:
        q("Weight consistency", "same, Kaymaram et al. 2014 (FL)", f"{w5.loc['all', 'median_ratio_vs_Kaymaram2014']:.2f}")
    q("Weight consistency", "records with recorded weight < half or > double predicted", f"{w5.loc['all', 'pct_flagged']:.1f}%")
else:
    q("Weight consistency", "TW_kg / TN_Count vs lengths", NA.format("08"))
gm = rd("QC_09_gear_method_status", "01")
if gm is not None:
    for _, r in gm.iterrows():
        q("Gear / method / fate", f"{r.iloc[0]} / {r.iloc[1]} / {r.iloc[2]}", f"{int(r['records'])} records, {int(r['fish_measured'])} fish measured")
W08 = rd("W08_weight_recording_precision", "08", index_col=0)
if W08 is not None:
    for i_ in W08.index:
        q("Weight recording", i_.replace("_", " "), W08.loc[i_, "value"])
W5c = rd("W05c_weight_crosscheck_by_record_size", "08", index_col=0)
if W5c is not None:
    for i_ in W5c.index:
        q("Weight consistency", f"median recorded/predicted, records of {i_}", f"{W5c.loc[i_, '50%']:.2f}",
          f"{W5c.loc[i_, 'pct_flagged']:.0f}% flagged")
W5e = rd("W05e_weight_crosscheck_by_record_size_and_lab_range", "08", index_col=[0, 1])
if W5e is not None:
    for (rt_, lr_), rr_ in W5e.iterrows():
        if lr_ not in ("some lengths outside lab range",):
            q("Weight consistency", f"median recorded/predicted, records of {rt_}, {lr_}",
              f"{rr_['50%']:.2f}", f"n = {int(rr_['count'])} records")
Q1d = rd("QC_01d_lengths_above_known_maximum", "01")
if Q1d is not None:
    q("Length recording", f"lengths kept (recorded range {FL_MIN_RECORDED}-{FL_MAX_RECORDED} cm) but above {FL_FLAG_MAX} cm FL, larger than any yellowfin on record",
      len(Q1d), "QC_01d: check against the original sheets")
Q1e = rd("QC_01e_length_filter_IOTC", "01")
if Q1e is not None:
    for _, r_ in Q1e.iterrows():
        v_ = (r_["fish_kept"] if pd.notna(r_.get("fish_kept", np.nan)) else
              r_["fish_not_raised"] if pd.notna(r_.get("fish_not_raised", np.nan)) else r_["fish_removed"])
        q("Length filter (IOTC yellowfin size standard)", r_["rule"], v_, "QC_01e / QC_01c; " + str(r_["source"]))
Q2K = rd("QC_02k_position_checks_and_corrections", "01")
if Q2K is not None and len(Q2K):
    for d_, n_ in Q2K["decision"].value_counts().items():
        q("Position typing errors (rule in ANALYSIS_GUIDE; QC_02k)", d_, int(n_), "QC_02k (private: vessel numbers)")
    if "rule" in Q2K:
        for r_, n_ in Q2K.loc[Q2K["decision"].astype(str).str.startswith("corrected"), "rule"].value_counts().items():
            q("Position typing errors (rule in ANALYSIS_GUIDE; QC_02k)", f"corrections by type: {r_}", int(n_), "QC_02k")
Q12 = rd("QC_12_records_to_check_on_sheets", "01")
if Q12 is not None:
    for is_, n_ in Q12["issue"].value_counts().items():
        q("Records to check on the datasheets (nothing removed)", is_, int(n_), "QC_12 (private: vessel numbers)")
QC9 = rd("QC_09_vessel_day_sampling", "01", index_col=0)
if QC9 is not None:
    for i_, r_ in QC9.iterrows():
        q("Sampling design (one set per vessel-day)", i_, r_["value"], "QC_09 (days to check: QC_09b)")
T15 = rd("T15_sampling_intensity_fish_per_tonne", "04", index_col=[0, 1])
if T15 is not None:
    fpt = T15.drop(index=("all", "all"), errors="ignore")
    q("Sampling design (one set per vessel-day)", "fish measured per 1,000 kg of observed catch, overall (IOTC target >= 1)",
      f"{T15.loc[('all', 'all'), 'fish_per_tonne']:.1f}" if ("all", "all") in T15.index else "", "T15")
    q("Sampling design (one set per vessel-day)", "fish per 1,000 kg by season x quarter: min - max; strata below 1 fish per 1,000 kg",
      f"{fpt['fish_per_tonne'].min():.1f} - {fpt['fish_per_tonne'].max():.1f}; {int((fpt['fish_per_tonne'] < 1).sum())} of {len(fpt)}", "T15")
QC10 = rd("QC_10_strata_catch_and_sampling", "01", index_col=0)
if QC10 is not None:
    uns_ = QC10[~QC10["sampled"].astype(bool)]
    q("Sampling design (one set per vessel-day)", "strata (season x quarter x 5° cell): total / with lengths",
      f"{len(QC10)} / {int(QC10['sampled'].astype(bool).sum())}", "QC_10")
    q("Sampling design (one set per vessel-day)", "yellowfin catch in strata without lengths (not represented in catch-at-length)",
      f"{int(uns_['catch_fish'].sum())} fish ({100 * uns_['catch_fish'].sum() / max(QC10['catch_fish'].sum(), 1):.1f}%)", "QC_10")
T17 = rd("T17_catch_at_length_to_weight", "04", index_col=0)
if T17 is not None and "all" in T17.index:
    for _, r17 in T17[T17.index == "all"].iterrows():
        q("Weight consistency", f"catch-at-length converted to weight: recorded / predicted catch, {r17.get('weighting', '')}",
          f"{r17['recorded_over_predicted']:.2f}", "T17 (1.00 = raised lengths reproduce recorded catch weight)")
QC9c = rd("QC_09c_records_within_vessel_day", "01", index_col=0)
if QC9c is not None:
    for i_, r_ in QC9c.iterrows():
        q("Sampling design (one set per vessel-day)", f"days with > 1 record: {i_.strip()}", r_["value"], "QC_09c")
W9 = rd("W09_measured_length_and_weight_by_record_size", "08", index_col=0)
if W9 is not None:
    for i_ in ["1 fish", "2-3 fish", "4-10 fish", "> 10 fish"]:
        if i_ in W9.index:
            q("Weight consistency", f"records of {i_}: mean measured FL, median recorded/predicted",
              f"{W9.loc[i_, 'mean_measured_FL_cm']:.1f} cm, {W9.loc[i_, 'median_ratio_recorded_predicted']:.2f}",
              f"n = {int(W9.loc[i_, 'records'])} records (W09)")
    if "Spearman vs TN_Count (all records)" in W9.index:
        q("Weight consistency", "Spearman rho: TN_Count vs mean measured FL / vs recorded-predicted ratio",
          f"{W9.loc['Spearman vs TN_Count (all records)', 'mean_measured_FL_cm']:.3f} / "
          f"{W9.loc['Spearman vs TN_Count (all records)', 'median_ratio_recorded_predicted']:.3f}",
          f"p = {W9.loc['p value', 'mean_measured_FL_cm']:.3g} / {W9.loc['p value', 'median_ratio_recorded_predicted']:.3g}")
W5f = rd("W05f_weight_crosscheck_as_lab_L05", "08")
if W5f is not None:
    for _, rr_ in W5f.iterrows():
        q("Weight consistency", f"lab LWR on FL, {rr_['subset']} (same subset as lab L05 / Table L12)",
          f"{rr_.get('median_ratio_lab_LWR', rr_.get('median_ratio_lab_CFL_LWR', np.nan)):.3f}", f"n = {int(rr_['records'])} records")
g8d = rd("QC_08d_missing_vessels_in_full_database", "01")
if g8d is not None:
    # registration numbers are not printed in the summary (they are in QC_08d, which stays private)
    for i_, (_, rr) in enumerate(g8d.iterrows(), 1):
        q("Vessels", f"listed vessel not found: vessel {i_} of {len(g8d)} (number in QC_08d)",
          f"{int(rr['records_any_date'])} records in whole database", rr["explanation"])
g2h = rd("QC_02h_gps_one_dot_resolution_summary", "01", index_col=0)
if g2h is not None and "All" in g2h.index:
    for c_ in [c for c in g2h.columns if c != "All"]:
        q("GPS", f"one-dot values: {c_}", int(g2h.loc["All", c_]))
t7b = rd("T07b_spatial_tests_gps_sensitivity", "05")
if t7b is not None and len(t7b) and "p" in t7b:
    nx = int(t7b["fish_excluded"].max())
    pv = t7b.pivot_table(index=["comparison", "test"], columns="positions", values="p", aggfunc="first")
    if pv.shape[1] == 2:
        same = bool(((pv.iloc[:, 0] < ALPHA) == (pv.iloc[:, 1] < ALPHA)).all())
        q("GPS", "spatial tests without uncertain positions (sensitivity)",
          f"{nx} fish excluded; conclusions {'unchanged' if same else 'CHANGE'}", "T07b, T12b, T10b/c, M02b")
t10c = rd("T10c_hotspot_gps_sensitivity_summary", "06", index_col=0)
if t10c is not None:
    q("GPS", "hotspot cells without uncertain positions",
      f"top-10 cells shared: {int(t10c.loc[[i for i in t10c.index if i.startswith('top_')][0], 'value'])} of 10; "
      f"Spearman rho {t10c.loc['spearman_rho_cell_counts', 'value']:.3f}", "T10c")
DQ = pd.DataFrame(dq)

# =================================================================== 2 COVERAGE
E01 = rd("E01_effort_by_fishing_season", "02", index_col=0)
COV = E01[["vessels", "trips", "fishing_days", "sets", "yft_fishing_days", "yft_records", "yft_fish_counted",
           "yft_catch_kg", "yft_fish_measured", "pct_fishing_days_with_yft"]].round(1) if E01 is not None else \
      pd.DataFrame({"note": [NA.format("02")]})
E11 = rd("E11_nominal_cpue_by_fishing_season", "02")
if E01 is not None and E11 is not None:
    e_ = E11[E11["vessels_used"] == "all vessels"].set_index("fishing_season")
    COV["nominal_yft_kg_per_fishing_day"] = e_["pooled_kg_per_fishing_day"].reindex(COV.index).round(1)
    COV["nominal_yft_fish_per_fishing_day"] = e_["pooled_fish_per_fishing_day"].reindex(COV.index).round(2)
if E01 is not None:
    vm_ = lng.groupby("fishing_season")["Reg_no"].nunique()
    COV["vessels_with_measured_yft"] = vm_.reindex(COV.index)
    if "Total" in COV.index:
        COV.loc["Total", "vessels_with_measured_yft"] = lng["Reg_no"].nunique()
    COV["note"] = np.where(COV["vessels"] < 6, "few vessels: season results less reliable", "")

# =================================================================== 3 KEY RESULTS
kr = []
def k(section, result, value, source):
    kr.append({"thesis section": section, "result": result, "value": value, "source table": source})

T02 = rd("T02_descriptives_overall", "04")
if T02 is not None:
    r = T02.iloc[0]
    k("4.2 Length frequency", "measured fish (n)", int(r["n"]), "T02_descriptives_overall")
    k("4.2 Length frequency", "fork length mean ± SD (cm), unweighted (each measured fish once)", f"{r['mean']:.1f} ± {r['SD']:.1f}", "T02_descriptives_overall")
    k("4.2 Length frequency", "median (P5-P95), range (cm), unweighted (each measured fish once)", f"{r['median']:.0f} ({r['P5']:.0f}-{r['P95']:.0f}), {r['min']:.0f}-{r['max']:.0f}", "T02_descriptives_overall")
k("4.2 Length frequency", f"fish below L50 = {L50:.1f} cm FL ({L50_SOURCE}) (juveniles), {WEIGHT_LABEL} (MAIN)",
  f"{wshare(lng['FL_cm'] < L50, lng['w_main']):.1f}%", "computed / T03")
k("4.2 Length frequency", f"fish below L50, {OTHER_LABEL}",
  f"{wshare(lng['FL_cm'] < L50, np.ones(len(lng)) if WEIGHTING_MAIN == 'catch' else lng['w_catch']):.1f}%", "T03")
k("4.2 Length frequency", f"fish below L50, capped raising factors (P{RAISE_CAP_PCTL})",
  f"{wshare(lng['FL_cm'] < L50, lng['w_catch_capped']):.1f}%", "T03")
k("4.2 Length frequency", f"fish below L50, {ALT_LABEL}", f"{wshare(lng['FL_cm'] < L50, lng['w_catch_alt']):.1f}%", "T03")
k("4.2 Length frequency", f"fish below L50 = {L50_SENS:.1f} cm FL ({L50_SENS_SOURCE}), {WEIGHT_LABEL}",
  f"{wshare(lng['FL_cm'] < L50_SENS, lng['w_main']):.1f}%", "computed")
k("4.2 Length frequency", f"mean / median FL, {WEIGHT_LABEL}",
  f"{wmean(lng['FL_cm'], lng['w_main']):.1f} / {wquantile(lng['FL_cm'], lng['w_main'], 0.5):.1f} cm FL", "T02w")
bh = rd("T06_bhattacharya_overall", "04")
if bh is not None and len(bh):
    for wlab_, sub_ in bh.groupby("weighting", sort=False):
        rel_ = sub_["reliable"] if "reliable" in sub_ else pd.Series("yes", index=sub_.index)
        k("4.2 Length frequency", f"Bhattacharya modes, {wlab_} (cm; * = poorly separated, SI < 2)",
          ", ".join(f"{m:.0f}" + ("" if str(r).startswith("yes") else "*")
                    for m, r in sorted(zip(sub_["mean_cm"], rel_))), "T06_bhattacharya_overall")
m0 = rd("M00_fishing_method_recommendation", "03")
k("4.2 Length frequency", "fishing methods: recommendation", m0["recommendation"].iloc[0] if m0 is not None else NA.format("03"), "M00")

T07 = rd("T07_statistical_tests", "05")
for comp, label in [("FL among fishing seasons (fish)", "difference among fishing seasons"),
                    ("FL among monsoon seasons (fish)", "difference among monsoon seasons"),
                    ("FL among months (fish)", "difference among months"),
                    ("Sindh vs Balochistan (fish)", "Sindh vs Balochistan"),
                    ("FL among maritime zones (fish)", "difference among maritime zones"),
                    ("Trend in FL over fishing seasons (fish)", "trend in FL over fishing seasons (Spearman rho)"),
                    (f"Trend in share of fish < L50 ({L50:.0f} cm) over fishing seasons", "trend in share of juveniles")]:
    if T07 is not None and (T07["comparison"] == comp).any():
        r = T07[T07["comparison"] == comp].iloc[0]
        pv_ = "< 0.001" if r["p"] < 0.001 else f"{r['p']:.3g}"
        es_ = (f"; effect size {r['effect_type']} = {r['effect_size']:.3f}" if "effect_size" in r and pd.notna(r.get("effect_size")) else "")
        k("4.3 Temporal and spatial variation", label, f"{r['test']}: stat = {r['statistic']:.3g}, p {'' if pv_.startswith('<') else '= '}{pv_}{es_}",
          "T07_statistical_tests")
    else:
        k("4.3 Temporal and spatial variation", label, NA.format("05"), "T07_statistical_tests")
T09c = rd("T09c_trend_vessel_adjusted", "05")
if T09c is not None:
    for _, r9 in T09c.iterrows():
        ci_ = (f" (95% CI {r9['CI95_low']:.3g} to {r9['CI95_high']:.3g})" if "CI95_low" in r9 and pd.notna(r9.get("CI95_low")) else "")
        k("4.3 Temporal and spatial variation", f"trend check for vessel turnover: {r9['analysis']}, {r9['outcome']}",
          f"{r9['slope_per_season']:.3g}{ci_}, p {('< 0.001' if r9['p'] < 0.001 else '= ' + format(r9['p'], '.3g'))}; {int(r9['vessels'])} vessels, {int(r9['fish'])} fish",
          "T09c_trend_vessel_adjusted")

G01 = rd("G01_vbgm_all_runs", "07")
if G01 is not None:
    for run, label in [("A", "VBGM, Linf and K estimated (run A)"), ("D", "VBGM, Linf fixed (run D)"),
                       ("C", "VBGM, months pooled (run C)")]:
        d = G01[(G01["run"] == run) & G01["K"].notna()]
        if len(d):
            r = d.iloc[0]
            pl_ = r.get("plausible", "")
            k("4.4 Growth (ELEFAN, exploratory; main growth is published)", label,
              f"Linf = {r['Linf']:.1f} cm FL, K = {r['K']:.3f} /yr, φ′ = {r['phi_prime']:.2f} (FL), Rn = {r['Rn']:.3f}"
              + (f"  [{r['note']}]" if isinstance(r["note"], str) and r["note"] else "")
              + (f"  [plausible: {pl_}]" if isinstance(pl_, str) and pl_ else ""), "G01_vbgm_all_runs")
else:
    k("4.4 Growth", "VBGM", NA.format("07"), "G01")
G03 = rd("G03_vbgm_bootstrap_CI", "07", index_col=0)
if G03 is not None:
    for p_ in ["Linf", "K", "phi_prime"]:
        if p_ in G03.index:
            k("4.4 Growth", f"bootstrap 95% CI {p_}", f"{G03.loc[p_, 'lower_2.5']:.3f} - {G03.loc[p_, 'upper_97.5']:.3f}", "G03_vbgm_bootstrap_CI")
G03d = rd("G03d_vbgm_bootstrap_CI_Linf_fixed", "07", index_col=0)
if G03d is not None and "K" in G03d.index:
    k("4.4 Growth", "bootstrap 95% CI K, Linf fixed (run D)", f"{G03d.loc['K', 'lower_2.5']:.3f} - {G03d.loc['K', 'upper_97.5']:.3f}",
      "G03d_vbgm_bootstrap_CI_Linf_fixed")
G04 = rd("G04_jackknife_vessel_summary", "07")
if G04 is not None:
    for _, r in G04[G04["parameter"].isin(["K", "phi_prime"])].iterrows():
        k("4.4 Growth", f"leave-one-vessel-out {r['parameter']} ({r['fit']})",
          f"SE = {r['jackknife_SE']:.3f}, range {r['min']:.3f}-{r['max']:.3f}; one vessel has the largest effect (number in G04)", "G04")
G09 = rd("G09_length_at_age", "07", index_col=0)
if G09 is not None:
    for row in [i for i in G09.index if str(i).startswith("age at")]:
        k("4.4 Growth", f"{row} (years, {G09.columns[0]}; ELEFAN, exploratory)", f"{G09.loc[row].iloc[0]:.2f}", "G09_length_at_age")
C14 = rd("C14_size_categories_by_maritime_zone", "12", index_col=0)
if C14 is not None:
    for z_, r_ in C14.iterrows():
        k("4.3 Size categories by maritime zone (catch-weighted)", z_,
          f"{r_['% juveniles (< L50, catch-weighted)']:.1f}% juveniles; mean {r_['mean FL (catch-weighted)']:.1f} cm FL; "
          f"n = {int(r_['fish_measured'])} fish, {int(r_['vessels'])} vessels", "C14")
A02 = rd("A02_catch_at_age_overall", "07b")
if A02 is not None:
    for _, r_ in A02[A02["weighting"].str.contains("MAIN")].iterrows():
        ages_ = " / ".join(f"{r_[c]:.1f}%" for c in A02.columns if c.startswith("age "))
        k("4.4 Age (cohort slicing)", f"catch-at-age 0 / 1 / 2 / 3 / 4+, {r_['growth curve']}",
          f"{ages_}; mean age {r_['mean age']:.2f} yr, median {r_['median age']:.2f}", "A02_catch_at_age_overall")
else:
    k("4.4 Age (cohort slicing)", "catch-at-age", NA.format("07b"), "A02")
A08 = rd("A08_age_at_key_lengths", "07b")
if A08 is not None:
    for _, r_ in A08[A08["length"].str.startswith("L50") | A08["length"].str.contains("mean")].iterrows():
        k("4.4 Age (cohort slicing)", f"age at {r_['length']} (years)",
          "; ".join(f"{c.replace('age (yr), ', '')} {r_[c]:.2f}" for c in A08.columns if c.startswith("age (yr)")), "A08")
A10 = rd("A10_modal_growth_vs_growth_curves", "07b")
if A10 is not None and len(A10):
    for _, r_ in A10.iterrows():
        k("4.4 Modal growth check", f"main length mode, fishing season {r_['fishing_season']} (cm per month)",
          f"{r_['observed_cm_per_month']:+.2f} (95% CI {r_['CI95_low']:+.2f} to {r_['CI95_high']:+.2f}); expected "
          + ", ".join(f"{c.replace('expected cm/month, ', '')} {r_[c]:.1f}" for c in A10.columns if c.startswith("expected"))
          + (f"; consistent with: {r_['consistent with']}" if "consistent with" in A10 else ""), "A10")
Lg, Kg, srcg = get_growth()
# relative age (t0 = 0) with the growth used downstream, for comparison with the ELEFAN ages above
for lab_, L_ in [(f"L50 = {L50:.0f} cm FL", L50), (f"catch-weighted mean length {wmean(lng['FL_cm'], lng['w_main']):.0f} cm FL",
                                                        wmean(lng["FL_cm"], lng["w_main"]))]:
    if L_ < Lg:
        k("4.4 Growth", f"relative age at {lab_} (years, t0 = 0), growth used downstream",
          f"{-np.log(1 - L_ / Lg) / Kg:.2f}", f"{srcg}; t = -ln(1 - L/Linf)/K")
k("4.4 Growth", "growth used for mortality and Froese (GROWTH_FOR_DOWNSTREAM)", f"{srcg}: Linf {Lg:.1f} cm FL, K {Kg:.3f}",
  "cbop_config.py" + ("; K not identifiable from the observer data (G_F05, G_F06, G_F09)" if GROWTH_FOR_DOWNSTREAM == "published" else ""))

W02 = rd("W02_length_weight_relationship", "08")
if W02 is not None and len(W02):
    r = W02.iloc[0]
    k("4.5 Length-weight", "W = a FL^b, single-fish records (rounded recorded weights: data-quality result; conversions use the lab LWR on FL)", f"a = {r['a_kg']:.3e} kg, b = {r['b']:.3f} "
      f"(95% CI {r['b_95CI_low']:.3f}-{r['b_95CI_high']:.3f}), r² = {r['r2']:.3f}, n = {int(r['n'])}, {r['growth_type']}",
      "W02_length_weight_relationship")
else:
    k("4.5 Length-weight", "W = a FL^b", NA.format("08"), "W02")
k("4.5 Length-weight", "laboratory LWR (biological; individually weighed fish, small sizes only)",
  f"FL (used for all observer weights): a = {LAB_LWR_SFL['a_kg']:.3e} kg, b = {LAB_LWR_SFL['b']:.3f} ({LAB_LWR_SFL['b_ci'][0]:.3f}-{LAB_LWR_SFL['b_ci'][1]:.3f}); "
  f"curved FL (check only): a = {LAB_LWR_CFL['a_kg']:.3e} kg, b = {LAB_LWR_CFL['b']:.3f} ({LAB_LWR_CFL['b_ci'][0]:.3f}-{LAB_LWR_CFL['b_ci'][1]:.3f})",
  "lab Table L4 (cbop_config.py)")
W10 = rd("W10_reported_vs_length_based_catch_weight_by_season", "08", index_col=0)
if W10 is not None and "all seasons" in W10.index:
    r = W10.loc["all seasons"]
    k("4.5 Length-weight", "catch weight: reported TW_kg vs length-based (TN_Count x lab-predicted mean weight)",
      f"reported {1000 * r['reported_t']:,.0f} kg, length-based {1000 * r['calculated_t']:,.0f} kg; length-based / reported = "
      f"{r['calculated_over_reported']:.2f} (95% CI {r['CI95_low']:.2f}-{r['CI95_high']:.2f}, fishing days resampled); "
      f"{int(r['records'])} records", "W10 (by catch size W10b, sensitivity W10c)")
W10b = rd("W10b_reported_vs_length_based_by_catch_size", "08", index_col=0)
if W10b is not None:
    for i_, r in W10b.iterrows():
        k("4.5 Length-weight", f"length-based / reported catch weight, catches of {i_} fish",
          f"{r['calculated_over_reported']:.2f} ({int(r['records'])} records; {r['share_of_total_difference_pct']:.0f}% of the "
          f"total difference)", "W10b")

H02 = rd("H02_mortality_exploitation_all_runs", "09")
if H02 is not None and (H02["analysis"] == "MAIN").any():
    r = H02[H02["analysis"] == "MAIN"].iloc[0]
    k("4.6 Mortality and exploitation", "Z (95% CI) per year", f"{r['Z']:.2f} ({r['Z_95CI_low']:.2f}-{r['Z_95CI_high']:.2f})", "H02")
    k("4.6 Mortality and exploitation", f"M ({r['M_main_source']}), F, E", f"M = {r['M_main']:.2f}, F = {r['F_main']:.2f}, E = {r['E_main']:.2f}", "H02")
    k("4.6 Mortality and exploitation", "sensitivity: M (Then et al. 2015, one value), F, E", f"M = {r['M_Then2015']:.2f}, F = {r['F_Then']:.2f}, E = {r['E_Then']:.2f}", "H02")
    if pd.notna(r["M_Hampton2000"]):
        k("4.6 Mortality and exploitation", "M (Hampton 2000, 51-80 cm), E", f"M = {r['M_Hampton2000']:.2f}, E = {r['E_Hampton']:.2f} "
          f"(covers {r['Hampton_coverage_%']:.0f}% of fish)", "H02")
    if pd.notna(r["L50_capture"]):
        k("4.6 Mortality and exploitation", "length at 50% capture (L50c)", f"{r['L50_capture']:.0f} cm FL (L50 maturity {L50:.0f} cm FL)", "H02")
    k("4.6 Mortality and exploitation", "growth used (GROWTH_FOR_DOWNSTREAM)", f"Linf {r['Linf']:.1f} cm FL, K {r['K']:.3f}", "H02 / cbop_config.py")
    for _, rr in H02[H02["analysis"].isin(["sensitivity: published growth", "sensitivity: ELEFAN run D (07, Linf fixed)"])].iterrows():
        if pd.notna(rr["Z"]):
            k("4.6 Mortality and exploitation", f"{rr['analysis'].replace('sensitivity: ', 'sensitivity, ')}: {rr['group']}", f"Z = {rr['Z']:.2f}, M = {rr['M_main']:.2f}, "
              f"F = {rr['F_main']:.2f}, E = {rr['E_main']:.2f}", "H02")
    if "M_breakeven_Z_half" in r and pd.notna(r["M_breakeven_Z_half"]):
        k("4.6 Mortality and exploitation", "F / M; F > M holds for any M below Z / 2",
          f"F/M = {r['F_over_M_main']:.2f}; F > M while M < {r['M_breakeven_Z_half']:.2f} per year", "H02 / H03")
    if "M_Charnov2013" in r and pd.notna(r["M_Charnov2013"]):
        k("4.6 Mortality and exploitation", "size-varying M (Charnov et al. 2013), averaged over descending-limb fish",
          f"M = {r['M_Charnov2013']:.2f}, F = {r['F_Charnov']:.2f}, E = {r['E_Charnov']:.2f}", "H02")
    k("4.6 Mortality and exploitation", "descending limb used for Z",
      f"{r['L_from']:.0f}-{r['L_to']:.0f} cm FL, {int(r['points'])} length classes, {r['n_fish_used']:.0f} {'raised ' if WEIGHTING_MAIN == 'catch' else ''}fish, r² = {r['r2']:.3f}", "H01 / H02")
    k("4.6 Mortality and exploitation", "weighting of the MAIN catch curve", WEIGHT_LABEL, "H02")
    for an_ in ["sensitivity: unweighted", "sensitivity: raised by TN_Count", "sensitivity: capped raising factors",
                "sensitivity: raised to vessel-day", "sensitivity: raised to record"]:
        rr_ = H02[H02["analysis"] == an_]
        if len(rr_) and pd.notna(rr_["Z"].iloc[0]):
            rr_ = rr_.iloc[0]
            k("4.6 Mortality and exploitation", an_.replace("sensitivity: ", "sensitivity, "),
              f"Z = {rr_['Z']:.2f} ({rr_['Z_95CI_low']:.2f}-{rr_['Z_95CI_high']:.2f}), M = {rr_['M_main']:.2f}, "
              f"F = {rr_['F_main']:.2f}, E = {rr_['E_main']:.2f}", "H02")
    k("4.6 Mortality and exploitation", "caveat", "gillnet dome-shaped selectivity and non-equilibrium: Z, F, E likely over-estimated; "
      "read E as relative evidence (F > M), not an absolute rate", "H03")
else:
    k("4.6 Mortality and exploitation", "catch curve", NA.format("09"), "H02")

T11 = rd("T11_froese_indicators", "10", index_col=0)
if T11 is not None and "overall" in T11.index:
    r = T11.loc["overall"]
    k("4.7 Length-based indicators", f"Pmat / Popt / Pmega (Froese 2004), {WEIGHT_LABEL} (MAIN)", f"{r['Pmat_%']:.1f}% / {r['Popt_%']:.1f}% / {r['Pmega_%']:.1f}%", "T11_froese_indicators")
    for i_ in [i_ for i_ in T11.index if i_.startswith("overall (")]:
        k("4.7 Length-based indicators", f"Pmat / Popt / Pmega / Pobj, {i_}",
          f"{T11.loc[i_, 'Pmat_%']:.1f}% / {T11.loc[i_, 'Popt_%']:.1f}% / {T11.loc[i_, 'Pmega_%']:.1f}% / {T11.loc[i_, 'Pobj_%']:.1f}%", "T11_froese_indicators")
    if "Pobj_%" in T11.columns:
        k("4.7 Length-based indicators", "Pobj = Pmat + Popt + Pmega (Cope and Punt 2009)", f"{r['Pobj_%']:.1f}%", "T11_froese_indicators")
T11d = rd("T11d_froese_indicators_bootstrap_CI", "10")
if T11d is not None:
    for _, rb in T11d.iterrows():
        tag_ = ("  <- REPORT THIS CI (vessels are the independent units)" if rb["resampling_unit"] == "vessels"
                else "  (too narrow: sets of one vessel are not independent)")
        k("4.7 Length-based indicators", f"{rb['L50']}, {rb['weighting']}, bootstrap over {rb['resampling_unit']}{tag_}",
          f"Pmat {rb['Pmat_%']:.1f}% ({rb['Pmat_95CI']}), Popt {rb['Popt_%']:.1f}% ({rb['Popt_95CI']}), "
          f"Pmega {rb['Pmega_%']:.1f}% ({rb['Pmega_95CI']}), Pobj {rb['Pobj_%']:.1f}% ({rb['Pobj_95CI']})",
          "T11d_froese_indicators_bootstrap_CI")
else:
    k("4.7 Length-based indicators", "Froese indicators", NA.format("10"), "T11")
C01 = rd("C01_cpue_by_fishing_season", "12", index_col=0)
if C01 is not None:
    for s_, r_ in C01.iterrows():
        k("4.1 Nominal CPUE (not standardised)", f"fishing season {s_}: yellowfin per 1,000 sets / kg per 1,000 sets",
          f"{r_['yft_n_per_1000_sets']:.0f} ({r_.get('yft_n_per_1000_sets_CI95', '')}) / {r_['yft_kg_per_1000_sets']:.0f} "
          f"({r_.get('yft_kg_per_1000_sets_CI95', '')}); juveniles per 1,000 sets {r_['juveniles_per_1000_sets']:.0f}; "
          f"{int(r_['sets'])} sets, {int(r_['vessels'])} vessels", "C01")
T9e = rd("T09e_length_model_factor_tests", "05")
if T9e is None:
    k("4.3 Length model (season + month + area + vessel)", "factor tests", NA.format("05"), "T09e")
elif (T9e["weighting"] == "failed").any():
    k("4.3 Length model (season + month + area + vessel)", "factor tests",
      "length model failed in script 05: " + str(T9e["error"].iloc[0]), "T09e")
else:
    for _, r_ in T9e[T9e["weighting"].str.contains("MAIN")].iterrows():
        k("4.3 Length model (season + month + area + vessel)", f"{r_['term']}: {r_['test']}",
          f"F = {r_['F']:.2f} (df {int(r_['df1'])}, {int(r_['df2'])}), p = {r_['p']:.4f}, partial R² = {r_['partial_R2']:.3f}",
          "T09e")
T9g = rd("T09g_length_model_trend", "05")
if T9g is not None:
    for _, r_ in T9g.iterrows():          # MAIN and the comparison weighting, to show robustness
        k("4.3 Length model trend", f"{r_['model']} [{r_['weighting']}]", f"{r_['slope_cm_per_season']:+.2f} cm per season "
          f"(95% CI {r_['CI95_low']:+.2f} to {r_['CI95_high']:+.2f}), p = {r_['p']:.4f} (CR1)"
          + (f", wild cluster bootstrap p = {r_['p_wild_cluster_bootstrap']:.4f}" if "p_wild_cluster_bootstrap" in r_ else "")
          + f"; {int(r_['vessels'])} vessels", "T09g")
C13 = rd("C13_standardised_cpue_by_fishing_season", "12")
if C13 is not None:
    for _, r_ in C13.iterrows():
        k("4.1 Standardised CPUE (delta-lognormal)", f"{r_['catch_unit']}, fishing season {r_['fishing_season']}",
          f"{r_['standardised_per_1000_sets']:.0f} per 1,000 sets (95% CI {r_['std_CI95_low']:.0f}-{r_['std_CI95_high']:.0f}); "
          f"nominal {r_['nominal_per_1000_sets']:.0f} (modelled sets only: need net length; C01 uses all sets); "
          f"{int(r_['vessels'])} vessels; {r_.get('reliability', '')}", "C13")
L02 = rd("L02_comparison_summary", "11", index_col=0)
if L02 is not None:
    for i_ in [i_ for i_ in L02.index if i_ != "caveat"]:
        k("5 Comparison with literature", i_, str(L02.loc[i_, "value"]), "L02_comparison_summary")
L03 = rd("L03_IOTC_reference_points", "11")
if L03 is not None:
    for _, r_ in L03.iterrows():
        k("5 Comparison with IOTC standards", r_["item"], f"IOTC: {r_['IOTC_reference']} | this study: {r_['this_study']}",
          "L03_IOTC_reference_points")
KR = pd.DataFrame(kr)

# =================================================================== 4 OUTPUT GUIDE
GUIDE = pd.DataFrame([
    ("Assessment of the third-party (crew) observations", "4.1", "00, 01, 08", "QC_*, W05, workbook sheet 1", "QC_digit_preference, W_F02, M00a/b"),
    ("Observer coverage (vessels, trips, fishing days)", "4.1", "02", "E01-E11", "F11-F13, M05-M07"),
    ("Fishing methods (mixed in the data)", "4.1 / 4.2", "03", "M00-M05", "F15, F16"),
    ("Objective 1: length-frequency distribution", "4.2", "04", "T01-T06, T13 (T02w, T05w catch-weighted), T15-T17", "F01-F05, F14, F18, F19"),
    ("Objective 3a: temporal variation (year, month, season, trend)", "4.3", "04, 05", "T02_*, T07-T09 (T09e-T09g length model)", "F02, F03, F06, F07, F20, F21, F22"),
    ("Objective 3b: spatial variation (province, zones, grounds)", "4.3", "05, 06, 12", "T07, T10, T12, C14, C15", "F04, F08, F09, C_F06, maps M01-M04, C_M08, C_M09"),
    ("Objective 2: growth from length frequency", "4.4", "07", "G00-G10", "G_F01a-G_F09"),
    ("Age of each fish, catch-at-age (cohort slicing), modal growth check", "4.4", "07b", "A01-A11", "A_F01-A_F04, maps A_M01-A_M03"),
    ("Length-weight relationship and condition", "4.5", "08", "W01-W10 (W05f = lab L05 check; W10 = length-based catch weight)", "W_F01-W_F05"),
    ("Mortality and exploitation", "4.6", "09", "H01-H03", "H_F01-H_F04"),
    ("Length-based indicators (Froese, ICES WKLIFE) and juvenile share", "4.7", "10", "T11, T11b-T11f", "F10, F10b-F10e"),
    ("Nominal CPUE and IOTC grid maps", "4.1 / appendix", "12", "C01-C12; C13 standardised CPUE; C14-C15 size categories by zone / 5° cell",
     "C_F01-C_F06, maps C_M01-C_M10"),
    ("Comparison with published studies (Discussion)", "5", "11", "L01-L03 (L03 IOTC reference points)", "L_F01-L_F04"),
], columns=["thesis question", "Chapter 4 section", "script(s)", "tables (Output/tables)", "figures (Output/figures, Output/maps)"])

# =================================================================== 5 FIGURE AND MAP INDEX
# Every figure and map in thesis order, with the Chapter 4 section and a draft caption. Files that are not found
# (script not run, or no data for that figure) are listed as "not produced"; PNGs with no entry are listed at the end.
FIG_INDEX = [
    # 4.1 data quality and coverage
    ("M00b_all_layers", "maps", "4.1", "Map layers used (Marine Regions maritime zones, land); check of the layer files."),
    ("M00c_study_area", "maps", "3.1", "Study area: fishing positions of the observed gillnet vessels with yellowfin, maritime zones and a locator map of the western Indian Ocean."),
    ("QC_digit_preference", "figures", "4.1", "Last digit of recorded fork lengths (digit preference; 10% expected per digit)."),
    ("QC_F02_within_day_records_and_raising", "figures", "4.1", "Records within the same vessel-day and record-level raising factors."),
    ("W_F02_weight_crosscheck", "figures", "4.1", "Recorded weight per fish vs weight predicted from length (laboratory LWR); 1:1, x2 and x0.5 lines."),
    ("W_F04_length_and_weight_by_record_size", "figures", "4.1", "Mean measured length and recorded/predicted weight by number of fish in the record."),
    ("F11_effort_by_fishing_season", "figures", "4.1", "Observed fishing days by fishing season (vessels and trips under each bar)."),
    ("F12_fishing_days_season_month", "figures", "4.1", "Fishing days observed by fishing season and month (June-July closed season)."),
    ("F13_trip_timeline_by_vessel", "figures", "4.1", "Observed trips per vessel over time (vessel codes V01-V08)."),
    ("M05_fishing_days_grid", "maps", "4.1", "Observed fishing days per 0.5° cell."),
    ("M06_fishing_days_by_season", "maps", "4.1", "Positions of observed fishing days by fishing season."),
    ("M07_fishing_days_by_maritime_zone", "maps", "4.1", "Observed fishing days by maritime zone (internal waters to high seas)."),
    ("M08_landing_ports", "maps", "3.x", "Main landing ports of the observed gillnet fleet (approximate positions), trips by recorded home port, and recorded positions that were port positions."),
    ("M_QC_position_checks_and_corrections", "maps", "Appendix", "Position checks against each vessel's own fishing-day track: recorded typing errors, corrected positions, positions kept and port positions set to missing (QC_02k)."),
    ("F17_nominal_cpue_by_fishing_season", "figures", "4.1", "Nominal yellowfin catch (kg) per fishing day by fishing season, all and core vessels (per-day effort; per-set CPUE is in C_F01)."),
    ("F18_sampling_intensity_fish_per_1000kg", "figures", "4.1", "Fish measured per 1,000 kg of yellowfin by season and quarter, against the IOTC minimum of 1 fish per 1,000 kg."),
    ("F15_LF_by_fishing_method", "figures", "4.1", "Fork length frequency by fishing method (drawn only if 2+ methods)."),
    ("F16_method_share_by_season", "figures", "4.1", "Share of measured fish by fishing method and season (drawn only if 2+ methods)."),
    # 4.2 length frequency
    ("F01_LF_overall", "figures", "4.2", "Fork length frequency of yellowfin, all years (bars catch-weighted, outline unweighted; dashed L50)."),
    ("F19_weighting_comparison", "figures", "4.2", "Juvenile share of the catch by fishing season under three weightings."),
    ("F05_bhattacharya_overall", "figures", "4.2", "Bhattacharya plot: length modes in the catch."),
    ("F14_LF_by_month_all_years", "figures", "4.2", "Fork length frequency by month, all fishing seasons pooled."),
    ("M01_positions_by_size_class", "maps", "4.2", "Fishing positions of measured yellowfin by size category (juveniles warm colours, mature blue)."),
    # 4.3 temporal and spatial variation
    ("F02_LF_by_fishing_season", "figures", "4.3", "Fork length frequency by fishing season."),
    ("F02b_catch_at_length_by_fishing_season", "figures", "4.3", "Catch-at-length by fishing season (stacked), split at L50 into juvenile and mature fish."),
    ("F03_LF_by_monsoon_season", "figures", "4.3", "Fork length frequency by monsoon season."),
    ("F06_box_fishing_season", "figures", "4.3", "Fork length by fishing season (boxes unweighted; diamonds catch-weighted mean)."),
    ("F07_box_monsoon_season", "figures", "4.3", "Fork length by monsoon season."),
    ("F20_trend_vessel_turnover", "figures", "4.3", "Mean fork length by fishing season: all vessels and core vessels; within-vessel trend (vessel fixed effects, fish unweighted). A different model from F22, so its slope and p differ."),
    ("F21_length_model_adjusted_means", "figures", "4.3", "Length model: raw and adjusted mean length by season, month and maritime zone (records without a position are in the model, not drawn)."),
    ("F22_length_model_effects_and_trend", "figures", "4.3", "Length model (records, catch-weighted, with month and area): partial R² of each factor and the season trend with and without vessel. Not the same model as F20."),
    ("F04_LF_by_province", "figures", "4.3", "Fork length frequency by province of the fishing position (Sindh, Balochistan)."),
    ("F08_box_province", "figures", "4.3", "Fork length by province."),
    ("F09_ecdf_province", "figures", "4.3", "Cumulative fork length distributions, Sindh vs Balochistan (Kolmogorov-Smirnov test)."),
    ("M02_hotspot_records", "maps", "4.3", "Yellowfin catch records per 0.5° cell (fishing grounds)."),
    ("M02b_hotspot_records_without_uncertain_positions", "maps", "4.3", "As M02, without uncertain GPS positions (sensitivity)."),
    ("M03_mean_FL_grid", "maps", "4.3", "Catch-weighted mean fork length per 0.5° cell."),
    ("M04_pct_below_L50_grid", "maps", "4.3", "Percentage of juveniles (< L50) per 0.5° cell, catch-weighted."),
    ("C_F06_size_categories_by_maritime_zone", "figures", "4.3", "Size categories of the catch by maritime zone, catch-weighted."),
    ("C_M09_size_categories_by_maritime_zone", "maps", "4.3", "Size categories of the catch by maritime zone: map of zone centres and pies (area ~ catch)."),
    ("C_M08_size_categories_5deg", "maps", "4.3", "Size categories of the catch per 5° cell (IOTC size grid); pie area ~ catch."),
    # 4.4 growth and age
    # growth: TropFishR (R script R07) replaces the Python ELEFAN figures G_F01-G_F09 (5 Dec 2026 decision)
    ("R07_F01_K_scan_TropFishR", "R figures", "4.4", "ELEFAN K-scan with Linf fixed (TropFishR): score Rn by K; shaded = K of published growth, line = Farley et al. (2023)."),
    ("R07_F02_Rn_response_surface_TropFishR", "R figures", "4.4", "ELEFAN score surface over Linf and K (TropFishR) with the published growth parameters: separate ridges show growth is not identifiable from these data."),
    ("R07_F03_K_sensitivity_bin_MA_TropFishR", "R figures", "4.4", "Best K by length-class width and moving average (TropFishR)."),
    ("R07_F04_restructured_LFQ_Farley_growth", "R figures", "4.4", "Restructured monthly length frequencies with the Farley et al. (2023) growth curves (TropFishR)."),
    ("A_F01_growth_curves_age", "figures", "4.4", "Published growth curves used to assign an age to each fish."),
    ("A_F02_catch_at_age_by_fishing_season", "figures", "4.4", "Catch-at-age by fishing season (cohort slicing, main growth curve)."),
    ("A_F03_modal_progression", "figures", "4.4", "Length modes month by month and growth predicted by each curve."),
    ("A_F04_age_composition_by_curve", "figures", "4.4", "Age composition by growth curve and weighting."),
    ("A_M01_mean_age_1deg", "maps", "4.4", "Catch-weighted mean age per 1° cell (main growth curve)."),
    ("A_M02_pct_age0_1deg", "maps", "4.4", "Percentage of age-0 fish per 1° cell."),
    ("A_M03_mean_age_comparison_growth_1deg", "maps", "4.4", "Mean age per 1° cell with the comparison growth curve (Oman Sea, Kaymaram et al. 2014; sensitivity)."),
    # 4.5 length-weight
    ("W_F01_length_weight", "figures", "4.5", "Recorded weight vs length, observer single-fish records (data-quality check)."),
    ("W_F03_condition_by_month", "figures", "4.5", "Monthly relative condition (Kn) of single-fish records. Crew visual weight estimates: a data-quality pattern, not biological condition."),
    # 4.6 mortality
    ("H_F01_catch_curve", "figures", "4.6", "Length-converted catch curve: Z, M, F and E."),
    ("H_F02_probability_of_capture", "figures", "4.6", "Probability of capture by length (ascending limb) and L50 of maturity; open symbols: classes with P >= 1, shown at 1 and not used in the fit."),
    ("H_F03_Z_by_fishing_season", "figures", "4.6", "Total mortality Z by fishing season."),
    ("H_F04_Z_and_E_across_runs", "figures", "4.6", "Total mortality Z (95% CI) and exploitation rate E across the main and sensitivity runs (ELEFAN-growth runs in table H02 only)."),
    ("R14_BLICC_MAIN_fit", "R figures", "4.6", "BLICC (Bayesian length-interval catch curve, fishblicc): observed and expected length frequency, main run."),
    ("R14_BLICC_MAIN_selectivity", "R figures", "4.6", "BLICC estimated gillnet selectivity (logistic), main run."),
    ("R14_BLICC_MAIN_residuals", "R figures", "4.6 / appendix", "BLICC standardised residuals by length, main run."),
    # 4.7 indicators
    ("F10_froese_indicators", "figures", "4.7", "Froese length indicators (Pmat, Popt, Pmega) on the length frequency."),
    ("F10b_Pmat_by_fishing_season", "figures", "4.7", "Share of mature fish (>= L50) by fishing season."),
    ("F10c_froese_indicators_CI", "figures", "4.7", "Froese indicators (Pmat, Popt, Pmega) of the main run with bootstrap 95% CI and targets."),
    ("F10d_juvenile_share_by_fishing_season", "figures", "4.7", "Juvenile share (< L50 = 101.7 cm FL) of the catch by fishing season, with 95% CI."),
    ("F10e_length_based_indicators_traffic_light", "figures", "4.7", "Length-based indicators against reference points (ICES WKLIFE; Froese 2004): met / not met."),
    # CPUE and IOTC grids (catch rates and grid maps; appendix or 4.1); laboratory figures are listed in Lab_summary
    ("C_F01_cpue_by_fishing_season", "figures", "4.1 / appendix", "Nominal CPUE (kg per set) by fishing season, 95% CI."),
    ("C_F02_cpue_by_month", "figures", "4.1 / appendix", "Nominal CPUE (kg per set) by month."),
    ("C_F03_size_class_cpue_by_fishing_season", "figures", "4.1 / appendix", "Catch per set by size category and fishing season."),
    ("C_F04_juveniles_and_mature_per_set_by_season", "figures", "4.1 / appendix", "Juvenile and mature yellowfin per set by fishing season."),
    ("C_F05_nominal_vs_standardised_cpue", "figures", "4.1 / appendix", "Nominal and standardised (delta-lognormal) CPUE in numbers (fish per set), relative to the mean; open points: < 6 vessels."),
    ("C_M01_effort_sets_1deg", "maps", "4.1 / appendix", "Observed sets per 1° cell (IOTC catch-effort grid)."),
    ("C_M02_cpue_kg_1deg", "maps", "4.1 / appendix", "Yellowfin kg per set per 1° cell."),
    ("C_M03_cpue_numbers_1deg", "maps", "4.1 / appendix", "Yellowfin per set (numbers) per 1° cell."),
    ("C_M04_juveniles_per_1000_sets_1deg", "maps", "4.1 / appendix", "Juveniles (< L50) per set per 1° cell (≥ 10 sets, ≥ 3 vessels; nominal)."),
    ("C_M05_mean_FL_1deg", "maps", "4.1 / appendix", "Catch-weighted mean fork length per 1° cell."),
    ("C_M06_pct_juveniles_1deg", "maps", "4.1 / appendix", "Percentage of juveniles per 1° cell, catch-weighted."),
    ("C_M07_size_sampling_5deg", "maps", "4.1 / appendix", "Fish measured per 5° cell (IOTC size grid), labelled with fish measured per 1,000 kg of catch."),
    ("C_F07_catch_by_calendar_year", "figures", "4.1", "Yellowfin caught (numbers) by the observed vessels per calendar year; 2012 and 2018 are part-years. Not raised to the fleet."),
    ("C_M11_catch_by_calendar_year_1deg", "maps", "4.1", "Yellowfin caught (numbers) by the observed vessels per 1° cell and calendar year."),
    ("C_M10_catch_by_quarter_1deg", "maps", "4.1 / appendix", "Observed yellowfin catch per 1° cell by calendar quarter. Q2 and Q3 contain closed months (June-July): only April-May and August-September were fished."),
    # Chapter 5 comparison
    ("L_F01_auximetric_plot", "figures", "5", "Auximetric plot: growth of this study vs published studies."),
    ("L_F02_growth_curves_literature", "figures", "5", "Growth curves: this study vs published studies."),
    ("L_F03_mortality_comparison", "figures", "5", "Total mortality Z and exploitation rate E: this study and published studies."),
    ("L_F04_length_weight_b_comparison", "figures", "5", "Length-weight exponent b: this study vs published studies."),
]
fi_rows, seen_ = [], set()
def _thesis_use(stem_):
    """Chapter, appendix or retired (5 Dec 2026 figure review; lists in cbop_config.py)."""
    if stem_ in RETIRED_FIGURES:
        return f"retired: use {RETIRED_FIGURES[stem_]}"
    if stem_ in APPENDIX_FIGURES:
        return f"appendix ({APPENDIX_FIGURES[stem_]})"
    return "chapter"


_DIRS = {"figures": FIG_DIR, "maps": MAP_DIR, "R figures": R_OUT_DIR / "figures"}
for k_, (stem_, fold_, sec_, cap_) in enumerate(FIG_INDEX, 1):
    p_ = _DIRS[fold_] / f"{stem_}.png"
    fi_rows.append({"order": k_, "Chapter 4 section": sec_, "type": "map" if fold_ == "maps" else
                    ("figure (R)" if fold_ == "R figures" else "figure"),
                    "file": f"{'Output_R/figures' if fold_ == 'R figures' else fold_}/{stem_}.png", "draft caption": cap_,
                    "thesis use": "appendix" if ("appendix" in sec_ and _thesis_use(stem_) == "chapter") else _thesis_use(stem_),
                    "status": "ok" if p_.exists() else ("not produced (run the R checks)" if fold_ == "R figures"
                                                        else "not produced (script not run or no data)")})
    seen_.add(f"{fold_}/{stem_}.png")
for fold_, dir_ in [("figures", FIG_DIR), ("maps", MAP_DIR)]:
    for p_ in sorted(Path(dir_).glob("*.png")):
        if p_.name.startswith("_retired_"):
            continue
        if f"{fold_}/{p_.name}" not in seen_:
            fi_rows.append({"order": len(fi_rows) + 1, "Chapter 4 section": "?", "type": fold_[:-1],
                            "file": f"{fold_}/{p_.name}", "draft caption": "", "status": "ok (not in the index: older file?)"})
FIGIDX = pd.DataFrame(fi_rows)
# figure titles are not printed inside the figures (publication style, fig_style.py); the title each script wrote is
# kept in _figure_titles.csv and added here, to be used in the caption with the result values it contains
tt_ = {}
for fold_, dir_ in [("figures", FIG_DIR), ("maps", MAP_DIR)]:
    p_ = Path(dir_) / "_figure_titles.csv"
    if p_.exists():
        for _, r_ in pd.read_csv(p_, encoding="utf-8-sig").iterrows():
            tt_[f"{fold_}/{r_['figure']}.png"] = r_["title (use in the caption)"]
FIGIDX["title from the script (add to the caption)"] = FIGIDX["file"].map(tt_).fillna("")
print(f"figure index: {int((FIGIDX['status'] == 'ok').sum())} of {len(FIG_INDEX)} listed figures/maps produced")

# =================================================================== write
xl = OUT_DIR / "Chapter4_summary.xlsx"
with pd.ExcelWriter(xl, engine="openpyxl") as w:
    DQ.to_excel(w, sheet_name="1 Data quality", index=False)
    COV.to_excel(w, sheet_name="2 Coverage")
    KR.to_excel(w, sheet_name="3 Key results", index=False)
    GUIDE.to_excel(w, sheet_name="4 Output guide", index=False)
    FIGIDX.to_excel(w, sheet_name="5 Figure index", index=False)
    for ws in w.book.worksheets:                        # readable column widths
        for col in ws.columns:
            width = min(90, max(len(str(c.value)) if c.value is not None else 0 for c in col) + 2)
            ws.column_dimensions[col[0].column_letter].width = width
save_table(DQ, "S01_data_quality_assessment", index=False)
save_table(KR, "S02_key_results", index=False)
save_table(FIGIDX, "S03_figure_index", index=False)
print(f"saved {xl}")
print(KR.to_string(index=False, max_colwidth=90))
