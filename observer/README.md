# Chapter 4 – Crew-based observer data: scripts in thesis order

Thesis: *Length Frequency of the Yellowfin Tuna: Assessment of Third-Party Observations on Gillnet Tuna Fisheries of Pakistan*
Data: crew-based observer programme, 34 listed vessels, 1 Aug 2012 – 31 May 2018 (June–July closed season excluded).

## Setup (once)
1. Delete any older scripts, then put all 16 files in `G:\Research_Projects\Mphil\Scripts`
   (`cbop_config.py` and `elefan_py.py` must be in the same folder).
2. In a notebook cell: `%pip install pandas numpy scipy matplotlib openpyxl geopandas`, then **Restart** the kernel.
3. Paths are already set in `cbop_config.py` (database, `G:\Research_Projects\Mphil\Output`, Marine Regions layers).

## Run top to bottom (Jupyter in VS Code)
```python
%cd G:\Research_Projects\Mphil\Scripts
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
%run 07_growth_vbgm.py                # growth, VBGM by ELEFAN (objective 2), about 5-20 min
%run 08_length_weight.py              # length-weight, condition, weight cross-check
%run 09_mortality_catch_curve.py      # Z, M, F, E (published growth; 07 run D as sensitivity)
%run 10_length_based_indicators.py    # Froese indicators (published growth; 07 run D as sensitivity)
# --- D. Discussion and summary -----------------------------------------------------------
%run 11_literature_comparison.py      # this study vs published yellowfin studies
%run 12_chapter4_summary.py           # Output/Chapter4_summary.xlsx (run last)
```
After changing anything in `cbop_config.py`: Restart, then run again from 01.

## What each script answers
| # | Script | Thesis section | Main outputs (Output/tables, figures, maps) |
|---|---|---|---|
| 00 | check_map_layers | 3.3 Study area | QC_layers_inventory; M00a, M00b |
| 01 | clean_and_quality_check | 3.5 Processing; 4.1 Data quality | QC_00–QC_09 (incl. QC_02g/h one-dot GPS resolution; QC_08c/d missing-vessel checks) |
| 02 | observer_coverage | 3.2 / 4.1 Observer coverage | E01–E11; F11–F13; M05–M07 |
| 03 | fishing_method_check | 4.1 / 4.2 | M00 recommendation, M01–M05; F15–F16 |
| 04 | length_frequency | 4.2 Length frequency | T01–T06, T13; F01–F05, F14 |
| 05 | temporal_spatial_tests | 4.3 Temporal and spatial variation | T07–T09, T07b (spatial tests without uncertain GPS positions); F06–F09 |
| 06 | spatial_maps | 4.3 Spatial | M01–M04; T10, T12; GPS sensitivity: T10b, T10c, T12b, M02b |
| 07 | growth_vbgm | 4.4 Growth | G00–G10 (G10 = months used, ≥30 fish); G_F01a–G_F09 |
| 08 | length_weight | 4.5 Length–weight and condition | W01–W08 (W05 vs lab CFL LWR; W05b flagged, W05c by record size, W05d by vessel, W05e by lab range, W05f = lab L05 numbers; W08 weight-recording precision); W_F01–W_F03 |
| 09 | mortality_catch_curve | 4.6 Mortality and exploitation | H01–H03 (MAIN = Kaymaram 2014 growth; Hashemi 2020 and ELEFAN run D as sensitivity); H_F01–H_F03 |
| 10 | length_based_indicators | 4.7 Length-based indicators | T11, T11b, T11c (published-growth sensitivity); F10, F10b |
| 11 | literature_comparison | 5 Discussion | L01, L02; L_F01 auximetric plot, L_F02 growth curves, L_F03 mortality, L_F04 length-weight b |
| 12 | chapter4_summary | Chapter 4 overview | `Chapter4_summary.xlsx`: data quality, coverage, key results, output guide |

Support files: `cbop_config.py` (all settings), `elefan_py.py` (ELEFAN growth method).

## Settings already chosen (cbop_config.py)
- Vessels: read from `vessel_list.txt` (not in the repository; see `vessel_list_example.txt`); spellings tidied (`bfd 12345` = `BFD-12345`).
- Lengths: up to 3 fish sampled at random per record; TN_Count-weighted check alongside.
- Growth used by 09–10: `GROWTH_FOR_DOWNSTREAM = "published"` = Kaymaram et al. (2014), Linf 183.3 SFL = 195.7 cm CFL, K 0.45, because K is not identifiable from the observer length frequencies. Hashemi et al. (2020) and ELEFAN run D are sensitivity rows (H02, T11c). Script 11 shows ELEFAN runs A and D as this study's growth and a separate catch-curve row for Z, M, F, E.
- Hampton (2000) M: the three published values (51–80 cm).
- Fishing methods: all kept; script 03 says whether to also report results by method.
- Maritime zones: internal waters, 0–12 nm, 12–24 nm, EEZ 24–200 nm, extended continental shelf, high seas.
- Published studies in script 11 were checked against the originals; add more in `LIT` (or `Output/data/literature_yellowfin.csv`).
- Weight check (08) uses the laboratory LWR on curved FL (`LAB_LWR_CFL`: a = 1.661e-05 kg, b = 3.002), with Kaymaram et al. (2014) on converted SFL as a secondary check; recorded TW_kg gives b ≈ 2.3 (rounded weights).
- `W05f` gives the same four weight ratios as lab script L05 / lab Table L12 (same record rules) — they should agree.
- GPS: records whose position has an unresolved one-dot value are kept in the main analysis; spatial tests, zone tables and hotspots are repeated without them (sensitivity).
- Months with < 30 measured fish are left out of ELEFAN (`MIN_FISH_PER_MONTH_LFQ` in 07).

## After the first real run – what to look at
1. `QC_08c` / `QC_08d`: listed vessels not found in the period. If a near spelling appears, add it after a comma on that vessel's line in `vessel_list.txt` and rerun from 01.
2. `QC_02h`: how one-dot GPS values were resolved; anything still `two_part_unresolved` is kept as decimal degrees, and the record gets `flag_pos_uncertain`. Spatial results are repeated without these records: `T07b` (tests), `T12b` (zones), `T10b`/`T10c` and map `M02b` (hotspots).
3. `W05c`, `W05d`, `W08`: whether low recorded weights come from large records, a few vessels, or rounded weights.
4. `G10` and `G_F05` (K-scan): K is unstable on the real data, so published growth is the main input to 09–10 (already set).

## Length type (updated 24 Nov 2026)
- Observer fork lengths were taken with a flexible tape along the body: **curved fork length (CFL)**, analysed as recorded.
- Straight-FL (SFL) inputs are converted to CFL with the lab equation SFL = 0.781 + 0.9326·CFL (`SFL_FROM_CFL` in `cbop_config.py`):
  L50 100 → 106.4 cm CFL, L50 75 → 79.6 cm CFL, fixed Linf 177 → 189.0 cm CFL, Kaymaram Linf 183.3 → 195.7, Hashemi 171 → 182.5.
- Weight check (08) uses the lab LWR on CFL (`LAB_LWR_CFL`, main) and Kaymaram 2014 on converted SFL (secondary); `W05e` splits by whether all lengths are inside the lab range (40–102.5 cm CFL).
- Hampton (2000) M classes and Then et al. (2015) M use lengths converted to SFL. Script 11 converts this study's Linf, CI and Lc50 to SFL for the comparison (CFL kept in `Linf_CFL`).
- `LAB_LWR_CFL` and `LAB_LWR_SFL` hold the final lab Table L4 values (run of 24 Nov 2026); update them if the lab analysis is rerun.
