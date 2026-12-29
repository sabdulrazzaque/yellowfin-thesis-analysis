# Chapter 4 – Crew-based observer data: scripts in thesis order

Thesis: *Length Frequency of the Yellowfin Tuna: Assessment of Third-Party Observations on Gillnet Tuna Fisheries of Pakistan*
Data: crew-based observer programme, 34 listed vessels, 1 Aug 2012 – 31 May 2018 (June–July closed season excluded).

## Setup (once)
1. Delete any older scripts and notebooks, then put all files of this folder (15 scripts, `cbop_config.py`, `elefan_py.py`, `fig_style.py`, `run_observer_analysis.ipynb`) in `G:\Research_Projects\Mphil\Scripts_Observers`
   (`cbop_config.py` and `elefan_py.py` must be in the same folder).
2. In a notebook cell: `%pip install pandas numpy scipy matplotlib openpyxl geopandas`, then **Restart** the kernel.
3. Paths are already set in `cbop_config.py` (database, `G:\Research_Projects\Mphil\Output_Observers`, Marine Regions layers).

## Run top to bottom (Jupyter in VS Code)
Open `run_observer_analysis.ipynb` and run its cells in order (one cell per script), or type the same lines in any notebook. The `.py` files are the only copy of the code.
```python
%cd G:\Research_Projects\Mphil\Scripts_Observers
# --- A. Data and its quality ------------------------------------------------------------
%run 00_check_map_layers.py           # map layers found and drawn?
%run 01_clean_and_quality_check.py    # cleaning + data-quality checks (always first)
%run 02_observer_coverage.py          # years, vessels, trips, fishing days, net size
%run 03_fishing_method_check.py       # do fishing methods catch different sizes? -> M00
# --- B. What was caught: size, time, place ----------------------------------------------
%run 04_length_frequency.py           # length-frequency distribution (objective 1)
%run 05_temporal_spatial_tests.py     # differences and trends over time and space (objective 3)
%run 06_spatial_maps.py               # maps and hotspots (objective 3)
# --- C. Population parameters -----------------------------------------------------------
%run 07_growth_vbgm.py                # growth, VBGM by ELEFAN (objective 2), about 3-8 min (faster with joblib installed)
%run 07b_age_composition.py          # age of each fish, catch-at-age by season/year (cohort slicing), modal growth check
%run 08_length_weight.py              # length-weight, condition, weight cross-check
%run 09_mortality_catch_curve.py      # Z, M, F, E (published growth; 07 run D as sensitivity)
%run 10_length_based_indicators.py    # Froese indicators (published growth; 07 run D as sensitivity)
# --- D. Discussion and summary -----------------------------------------------------------
%run 11_literature_comparison.py      # this study vs published yellowfin studies
%run 12_cpue_and_iotc_grid_maps.py    # nominal and standardised CPUE, IOTC 1° and 5° grid maps
%run 13_chapter4_summary.py           # Output/Chapter4_summary.xlsx (run last; sheet 5 = figure index)
```
After changing anything in `cbop_config.py`: Restart, then run again from 01.

## What each script answers
| # | Script | Thesis section | Main outputs (Output/tables, figures, maps) |
|---|---|---|---|
| 00 | check_map_layers | 3.3 Study area | QC_layers_inventory; M00a, M00b |
| 01 | clean_and_quality_check | 3.5 Processing; 4.1 Data quality | QC_00–QC_09 (incl. QC_02g/h one-dot GPS resolution; QC_08c/d missing-vessel checks); QC_09/QC_09b/QC_09c vessel-day sampling checks, QC_10 strata; QC_13 length-based catch weight (TW_calc_kg) vs reported TW_kg; QC_01f length-weight consistency (impossible lengths removed, unrepresentative large fish not raised); QC_12 records to check on the datasheets (unusual positions, very large/very small fish, millimetre-like lengths; private); catch weights (record + stratum; vessel-day alternative) saved with the lengths |
| 02 | observer_coverage | 3.2 / 4.1 Observer coverage | E01–E11 (E11 nominal CPUE, not standardised); F11–F13, F17; M05–M07 |
| 03 | fishing_method_check | 4.1 / 4.2 | M00 recommendation, M01–M05; F15–F16 |
| 04 | length_frequency | 4.2 Length frequency | T01–T06, T13; F01–F05, F14; T02w/T05w catch-weighted (main), T03 weighted vs unweighted, T15 fish per tonne, T16 IOTC-format size table, T17 catch-at-weight |
| 05 | temporal_spatial_tests | 4.3 Temporal and spatial variation | T07–T09, T07b (spatial tests without uncertain GPS positions), T09c–T09d (trend within vessels and on core vessels), T09e–T09g length model (season + month + area + vessel, weighted least squares, SE clustered by vessel); F06–F09, F20, F21 (adjusted means), F22 (partial R² and season trend with/without vessel) |
| 06 | spatial_maps | 4.3 Spatial | M01–M04; T10, T12; GPS sensitivity: T10b, T10c, T12b, M02b |
| 07 | growth_vbgm | 4.4 Growth | G00–G10 (G10 = months used, ≥30 fish); G_F01a–G_F09 |
| 07b | age_composition | 4.4 Age and catch-at-age | A01–A10: age of each fish by cohort slicing with the IOTC otolith curve (Farley et al. 2023, main), Kaymaram 2014 and Hashemi 2020; catch-at-age by season, year, month, monsoon, area; age at L50; modal growth per season vs the curves; A11 age per 1° cell; A_F01–A_F04; maps A_M01–A_M03 (mean age, % age 0, mean age with the comparison curve) |
| 08 | length_weight | 4.5 Length–weight and condition | W01–W09 (W05 vs lab LWR on FL; W05b flagged, W05c by record size, W05d by vessel, W05e by lab range, W05f = lab L05 numbers, W05g more lengths than TN_Count; W08 weight-recording precision; W09 measured length by record size; W10 reported vs length-based catch weight by season with CI, W10b by catch size, W10c sensitivity, W10d every fishing day (private)); W_F01–W_F05 |
| 09 | mortality_catch_curve | 4.6 Mortality and exploitation | H01–H03 (MAIN = Farley 2023 IOTC growth and IOTC 2024 M-at-age; Kaymaram 2014, Hashemi 2020, ELEFAN run D and Then 2015 M as sensitivity; F/M, break-even M = Z/2, Charnov 2013 size-varying M, descending-limb details); H_F01–H_F03 |
| 10 | length_based_indicators | 4.7 Length-based indicators | T11, T11b, T11c (published-growth sensitivity), T11d (bootstrap 95% CIs, unweighted and catch-weighted); F10, F10b |
| 11 | literature_comparison | 5 Discussion | L01, L02, L03 IOTC reference points (L50, 1 fish per tonne, 1° and 5° reporting grids); L_F01 auximetric plot, L_F02 growth curves, L_F03 mortality, L_F04 length-weight b |
| 12 | cpue_and_iotc_grid_maps | 4.1 / appendix: nominal and standardised CPUE, IOTC grids | C01–C12 (CPUE per 1,000 sets and 100 fishing days, numbers, kg, size classes; IOTC-format 1° catch-effort and 5° size tables), C13 standardised CPUE (delta-lognormal, vessel-bootstrap CI); kg CPUE also with the length-based catch weight TW_calc_kg (sensitivity); C14/C15 size categories by maritime zone and 5° cell; C_F01–C_F06; maps C_M01–C_M10 (C_M08 size pies per 5° cell, C_M09 by maritime zone, C_M10 catch per 1° cell by quarter) |
| 13 | chapter4_summary | Chapter 4 overview | `Chapter4_summary.xlsx`: data quality, coverage, key results, output guide |

Support files: `cbop_config.py` (all settings), `elefan_py.py` (ELEFAN growth method).

## Settings
- Accepted recorded length range 20–350 cm (`FL_MIN_RECORDED`, `FL_MAX_RECORDED`); lengths above 239 cm FL (largest yellowfin on record) kept but flagged in QC_01d.
- Main weighting: `WEIGHTING_MAIN = "catch"` = catch-at-length (each fish raised to its record's catch, `RAISE_UNIT = "record"`, then to the stratum catch: fishing season × quarter × 5° cell). Unweighted, capped-raising (`RAISE_CAP_PCTL = 95`) and vessel-day-raising runs are the comparison.
- Main L50 = 101.7 cm FL (Zudaire et al. 2022, functional maturity); sensitivity 75 cm FL. already chosen (cbop_config.py)
- Vessels: read from `vessel_list.txt` (not in the repository; see `vessel_list_example.txt`); spellings tidied (`bfd 12345` = `BFD-12345`).
- Lengths: up to 3 fish sampled at random per record; TN_Count-weighted check alongside.
- Growth used by 09–10: `GROWTH_FOR_DOWNSTREAM = "published"` with `PUBLISHED_GROWTH_MAIN` = Farley et al. (2023), IOTC otoliths (Linf 169.8 SFL, K 0.35; the growth behind the 2024 IOTC assessment), because K is not identifiable from the observer length frequencies. Kaymaram et al. (2014), Hashemi et al. (2020) and ELEFAN run D are sensitivity rows (H02, T11c). Natural mortality: `M_MAIN = "IOTC2024"` (M-at-age of the 2024 assessment, Lorenzen; Artetxe-Arrate et al. 2024), Then et al. (2015) as sensitivity. Script 11 shows ELEFAN runs A and D as this study's growth and a separate catch-curve row for Z, M, F, E.
- Hampton (2000) M: the three published values (51–80 cm).
- Fishing methods: all kept; script 03 says whether to also report results by method.
- Maritime zones: internal waters, 0–12 nm, 12–24 nm, EEZ 24–200 nm, extended continental shelf, high seas.
- Published studies in script 11 were checked against the originals; add more in `LIT` (or `Output/data/literature_yellowfin.csv`).
- Weight check (08) uses the laboratory LWR on FL (`LWR_MAIN` = `LAB_LWR_SFL`: a = 1.684e-05 kg, b = 3.040), with Kaymaram et al. (2014) on FL as a secondary check; recorded TW_kg gives b ≈ 2.3 (rounded weights).
- `W05f` gives the same four weight ratios as lab script L05 / lab Table L12 (same record rules) — they should agree.
- GPS: records whose position has an unresolved one-dot value are kept in the main analysis; spatial tests, zone tables and hotspots are repeated without them (sensitivity).
- Months with < 30 measured fish are left out of ELEFAN (`MIN_FISH_PER_MONTH_LFQ` in 07).

## After the first real run – what to look at
1. `QC_02k` (private): every impossible position, the vessel track used, the typing error tested and the decision (corrected / set to missing / kept). Confirmed sheet values go in `POSITION_CORRECTIONS`.
1. `QC_12` (private, has vessel numbers): check each listed record against the original sheet, correct the database, rerun from 01. Nothing is removed automatically.
1. `QC_08c` / `QC_08d`: listed vessels not found in the period. If a near spelling appears, add it after a comma on that vessel's line in `vessel_list.txt` and rerun from 01.
2. `QC_02h`: how one-dot GPS values were resolved; anything still `two_part_unresolved` is kept as decimal degrees, and the record gets `flag_pos_uncertain`. Spatial results are repeated without these records: `T07b` (tests), `T12b` (zones), `T10b`/`T10c` and map `M02b` (hotspots).
3. `W05c`, `W05d`, `W08`: whether low recorded weights come from large records, a few vessels, or rounded weights.
4. `G10` and `G_F05` (K-scan): K is unstable on the real data, so published growth is the main input to 09–10 (already set).

## Length type (updated 24 Nov 2026)
- Observer fork lengths were taken with a flexible tape along the body (**curved fork length**). Script 01 converts every recorded length once to **straight fork length (FL)** with the lab equation FL = 0.781 + 0.9326·CFL (`SFL_FROM_CFL`, `recorded_cfl_to_fl` in `cbop_config.py`); every analysis, table, graph and map uses FL.
- Published values (L50 101.7 and 75 cm, fixed Linf 177 cm, Farley, Kaymaram and Hashemi growth, length–weight, Hampton classes) are FL and are used as published. Recorded values are kept (`CFL_recorded_cm`, `Length_1_cm`–`Length_3_cm`) for range, digit-preference and millimetre checks only.
- Length classes = the recorded 5 cm classes in FL (4.66 cm; `BIN_WIDTH`, `class_edges`), so rounding heaps at 0 and 5 cm do not create false spikes; sensitivity widths are recorded 2 and 3 cm classes in FL. Size categories: < 60, 60–75, 75–101.7, 101.7–130, ≥ 130 cm FL.
- Length-based catch weight (01, `QC_13`): `TW_calc_kg = TN_Count x mean lab-predicted weight` of the record's measured fish (`CALC_LWR`, `calc_catch_weight` in `cbop_config.py`); stratum mean weight per fish for records without lengths; `TW_kg` and `TN_Count` unchanged. Compared in 08 (`W10`) and used for kg CPUE in 12 (sensitivity).
- Weight check (08) uses the lab LWR on FL (`LWR_MAIN`, main) and Kaymaram 2014 on FL (secondary); `W05e` splits by whether all lengths are inside the lab range (38.0–96.5 cm FL). The lab LWR on curved FL is applied to the recorded lengths only as a check (W10c).
- Hampton (2000) M classes, Then et al. (2015) M and script 11's comparison with published studies all use FL directly.
- `LAB_LWR_CFL` and `LAB_LWR_SFL` hold the final lab Table L4 values (run of 24 Nov 2026); update them if the lab analysis is rerun.
