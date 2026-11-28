"""
12_chapter4_summary.py  -  one workbook for writing Chapter 4 (run LAST)
Collects the results of scripts 01-11 into  Output/Chapter4_summary.xlsx  (and CSV copies in tables/):
  1 Data quality     assessment of the crew-based (third-party) observations: what was removed and why,
                     GPS quality, length-recording quality (digit preference), repeated records, weight consistency
  2 Coverage         years, vessels, trips, fishing days observed
  3 Key results      one line per thesis result: length frequency, temporal / spatial tests, growth, LWR,
                     mortality and exploitation, Froese indicators, fishing-method check
  4 Output guide     which table / figure answers which thesis objective and section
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
                    ("QC_01c_lengths_out_of_range", f"fork lengths outside {FL_MIN}-{FL_MAX} cm, removed"),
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
    q("Length type", "observer fork length", "curved fork length (CFL), analysed as recorded",
      f"SFL inputs converted: SFL = {SFL_FROM_CFL[0]} + {SFL_FROM_CFL[1]}·CFL (lab Table L2)")
    q("Weight consistency", "median recorded / predicted weight per fish (lab LWR on CFL)", f"{w5.loc['all', '50%']:.2f}", "1.00 = consistent")
    if "median_ratio_vs_Kaymaram2014" in w5:
        q("Weight consistency", "same, Kaymaram et al. 2014 (CFL converted to SFL)", f"{w5.loc['all', 'median_ratio_vs_Kaymaram2014']:.2f}")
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
W5f = rd("W05f_weight_crosscheck_as_lab_L05", "08")
if W5f is not None:
    for _, rr_ in W5f.iterrows():
        q("Weight consistency", f"lab CFL LWR, {rr_['subset']} (same subset as lab L05 / Table L12)",
          f"{rr_['median_ratio_lab_CFL_LWR']:.3f}", f"n = {int(rr_['records'])} records")
g8d = rd("QC_08d_missing_vessels_in_full_database", "01")
if g8d is not None:
    for _, rr in g8d.iterrows():
        q("Vessels", f"listed vessel not found: {rr['listed_vessel']}", f"{int(rr['records_any_date'])} records in whole database",
          rr["explanation"])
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

# =================================================================== 3 KEY RESULTS
kr = []
def k(section, result, value, source):
    kr.append({"thesis section": section, "result": result, "value": value, "source table": source})

T02 = rd("T02_descriptives_overall", "04")
if T02 is not None:
    r = T02.iloc[0]
    k("4.2 Length frequency", "measured fish (n)", int(r["n"]), "T02_descriptives_overall")
    k("4.2 Length frequency", "fork length mean ± SD (cm)", f"{r['mean']:.1f} ± {r['SD']:.1f}", "T02_descriptives_overall")
    k("4.2 Length frequency", "median (P5-P95), range (cm)", f"{r['median']:.0f} ({r['P5']:.0f}-{r['P95']:.0f}), {r['min']:.0f}-{r['max']:.0f}", "T02_descriptives_overall")
k("4.2 Length frequency", f"fish below L50 = {L50:.1f} cm CFL ({L50_SFL:.0f} cm SFL) (juveniles)", f"{100 * (lng['FL_cm'] < L50).mean():.1f}%", "computed")
bh = rd("T06_bhattacharya_overall", "04")
if bh is not None and len(bh):
    k("4.2 Length frequency", "Bhattacharya modes (cm)", ", ".join(f"{m:.0f}" for m in bh["mean_cm"]), "T06_bhattacharya_overall")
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
        k("4.3 Temporal and spatial variation", label, f"{r['test']}: stat = {r['statistic']:.3g}, p = {r['p']:.3g}", "T07_statistical_tests")
    else:
        k("4.3 Temporal and spatial variation", label, NA.format("05"), "T07_statistical_tests")

G01 = rd("G01_vbgm_all_runs", "07")
if G01 is not None:
    for run, label in [("A", "VBGM, Linf and K estimated (run A)"), ("D", "VBGM, Linf fixed (run D)"),
                       ("C", "VBGM, months pooled (run C)")]:
        d = G01[(G01["run"] == run) & G01["K"].notna()]
        if len(d):
            r = d.iloc[0]
            k("4.4 Growth", label, f"Linf = {r['Linf']:.1f} cm, K = {r['K']:.3f} /yr, φ′ = {r['phi_prime']:.2f}, Rn = {r['Rn']:.3f}"
              + (f"  [{r['note']}]" if isinstance(r["note"], str) and r["note"] else ""), "G01_vbgm_all_runs")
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
          f"SE = {r['jackknife_SE']:.3f}, range {r['min']:.3f}-{r['max']:.3f}; largest effect: {r['vessel_with_largest_effect']}", "G04")
G09 = rd("G09_length_at_age", "07", index_col=0)
if G09 is not None:
    for row in [i for i in G09.index if str(i).startswith("age at")]:
        k("4.4 Growth", f"{row} (years, {G09.columns[0]})", f"{G09.loc[row].iloc[0]:.2f}", "G09_length_at_age")
Lg, Kg, srcg = get_growth()
k("4.4 Growth", "growth used for mortality and Froese (GROWTH_FOR_DOWNSTREAM)", f"{srcg}: Linf {Lg:.1f} cm CFL, K {Kg:.3f}",
  "cbop_config.py" + ("; K not identifiable from the observer data (G_F05, G_F06, G_F09)" if GROWTH_FOR_DOWNSTREAM == "published" else ""))

W02 = rd("W02_length_weight_relationship", "08")
if W02 is not None and len(W02):
    r = W02.iloc[0]
    k("4.5 Length-weight", "W = a FL^b, single-fish records (rounded recorded weights: data-quality result; conversions use the lab LWR on CFL)", f"a = {r['a_kg']:.3e} kg, b = {r['b']:.3f} "
      f"(95% CI {r['b_95CI_low']:.3f}-{r['b_95CI_high']:.3f}), r² = {r['r2']:.3f}, n = {int(r['n'])}, {r['growth_type']}",
      "W02_length_weight_relationship")
else:
    k("4.5 Length-weight", "W = a FL^b", NA.format("08"), "W02")
k("4.5 Length-weight", "laboratory LWR (biological; individually weighed fish, small sizes only)",
  f"SFL: a = {LAB_LWR_SFL['a_kg']:.3e} kg, b = {LAB_LWR_SFL['b']:.3f} ({LAB_LWR_SFL['b_ci'][0]:.3f}-{LAB_LWR_SFL['b_ci'][1]:.3f}); "
  f"CFL: a = {LAB_LWR_CFL['a_kg']:.3e} kg, b = {LAB_LWR_CFL['b']:.3f} ({LAB_LWR_CFL['b_ci'][0]:.3f}-{LAB_LWR_CFL['b_ci'][1]:.3f})",
  "lab Table L4 (cbop_config.py)")

H02 = rd("H02_mortality_exploitation_all_runs", "09")
if H02 is not None and (H02["analysis"] == "MAIN").any():
    r = H02[H02["analysis"] == "MAIN"].iloc[0]
    k("4.6 Mortality and exploitation", "Z (95% CI) per year", f"{r['Z']:.2f} ({r['Z_95CI_low']:.2f}-{r['Z_95CI_high']:.2f})", "H02")
    k("4.6 Mortality and exploitation", "M (Then et al. 2015), F, E", f"M = {r['M_Then2015']:.2f}, F = {r['F_Then']:.2f}, E = {r['E_Then']:.2f}", "H02")
    if pd.notna(r["M_Hampton2000"]):
        k("4.6 Mortality and exploitation", "M (Hampton 2000, 51-80 cm), E", f"M = {r['M_Hampton2000']:.2f}, E = {r['E_Hampton']:.2f} "
          f"(covers {r['Hampton_coverage_%']:.0f}% of fish)", "H02")
    if pd.notna(r["L50_capture"]):
        k("4.6 Mortality and exploitation", "length at 50% capture (L50c)", f"{r['L50_capture']:.0f} cm (CFL; L50 maturity {L50:.0f} cm CFL)", "H02")
    k("4.6 Mortality and exploitation", "growth used (GROWTH_FOR_DOWNSTREAM)", f"Linf {r['Linf']:.1f} cm CFL, K {r['K']:.3f}", "H02 / cbop_config.py")
    for _, rr in H02[H02["analysis"].isin(["sensitivity: published growth", "sensitivity: ELEFAN run D (07, Linf fixed)"])].iterrows():
        if pd.notna(rr["Z"]):
            k("4.6 Mortality and exploitation", f"{rr['analysis'].replace('sensitivity: ', 'sensitivity, ')}: {rr['group']}", f"Z = {rr['Z']:.2f}, M = {rr['M_Then2015']:.2f}, "
              f"F = {rr['F_Then']:.2f}, E = {rr['E_Then']:.2f}", "H02")
    k("4.6 Mortality and exploitation", "caveat", "gillnet dome-shaped selectivity: Z, F, E likely over-estimated", "H03")
else:
    k("4.6 Mortality and exploitation", "catch curve", NA.format("09"), "H02")

T11 = rd("T11_froese_indicators", "10", index_col=0)
if T11 is not None and "overall" in T11.index:
    r = T11.loc["overall"]
    k("4.7 Length-based indicators", "Pmat / Popt / Pmega (Froese 2004)", f"{r['Pmat_%']:.1f}% / {r['Popt_%']:.1f}% / {r['Pmega_%']:.1f}%", "T11_froese_indicators")
else:
    k("4.7 Length-based indicators", "Froese indicators", NA.format("10"), "T11")
L02 = rd("L02_comparison_summary", "11", index_col=0)
if L02 is not None:
    for i_ in [i_ for i_ in L02.index if i_ != "caveat"]:
        k("5 Comparison with literature", i_, str(L02.loc[i_, "value"]), "L02_comparison_summary")
KR = pd.DataFrame(kr)

# =================================================================== 4 OUTPUT GUIDE
GUIDE = pd.DataFrame([
    ("Assessment of the third-party (crew) observations", "4.1", "00, 01, 08", "QC_*, W05, workbook sheet 1", "QC_digit_preference, W_F02, M00a/b"),
    ("Observer coverage (vessels, trips, fishing days)", "4.1", "02", "E01-E11", "F11-F13, M05-M07"),
    ("Fishing methods (mixed in the data)", "4.1 / 4.2", "03", "M00-M05", "F15, F16"),
    ("Objective 1: length-frequency distribution", "4.2", "04", "T01-T06, T13", "F01-F05, F14"),
    ("Objective 3a: temporal variation (year, month, season, trend)", "4.3", "04, 05", "T02_*, T07-T09", "F02, F03, F06, F07"),
    ("Objective 3b: spatial variation (province, zones, grounds)", "4.3", "05, 06", "T07, T10, T12", "F04, F08, F09, M01-M04"),
    ("Objective 2: growth from length frequency", "4.4", "07", "G00-G09", "G_F01a-G_F09"),
    ("Length-weight relationship and condition", "4.5", "08", "W01-W08 (W05f = lab L05 check)", "W_F01-W_F03"),
    ("Mortality and exploitation", "4.6", "09", "H01-H03", "H_F01-H_F03"),
    ("Length-based indicators (Froese)", "4.7", "10", "T11, T11b, T11c", "F10, F10b"),
    ("Comparison with published studies (Discussion)", "5", "11", "L01, L02", "L_F01-L_F04"),
], columns=["thesis question", "Chapter 4 section", "script(s)", "tables (Output/tables)", "figures (Output/figures, Output/maps)"])

# =================================================================== write
xl = OUT_DIR / "Chapter4_summary.xlsx"
with pd.ExcelWriter(xl, engine="openpyxl") as w:
    DQ.to_excel(w, sheet_name="1 Data quality", index=False)
    COV.to_excel(w, sheet_name="2 Coverage")
    KR.to_excel(w, sheet_name="3 Key results", index=False)
    GUIDE.to_excel(w, sheet_name="4 Output guide", index=False)
    for ws in w.book.worksheets:                        # readable column widths
        for col in ws.columns:
            width = min(90, max(len(str(c.value)) if c.value is not None else 0 for c in col) + 2)
            ws.column_dimensions[col[0].column_letter].width = width
save_table(DQ, "S01_data_quality_assessment", index=False)
save_table(KR, "S02_key_results", index=False)
print(f"saved {xl}")
print(KR.to_string(index=False, max_colwidth=90))
