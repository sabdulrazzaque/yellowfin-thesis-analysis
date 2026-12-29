# Ch4_lab_scripts — laboratory analysis of yellowfin tuna (thesis sections 3.6.4, 3.6.7, Chapter 4)

Separate from the observer scripts (00–13). Python only: pandas, numpy, scipy, matplotlib, openpyxl.

## Files (all in G:\Research_Projects\Mphil\Scripts_Lab)
| File | Thesis use |
|---|---|
| lab_config.py (L00) | Paths, column names, sex/maturity coding, maturity corrections, QC limits, published values |
| lab_tools.py | Shared functions (regressions, tests, Excel writing) |
| fig_style.py | Publication figure style (same file as in the observer folder) |
| L01_lab_clean_qc.py | Data checks (3.5) |
| L02_lab_morphometrics.py | CFL–SFL conversion, girth and height vs length (3.6.4) |
| L03_lab_length_weight.py | Length–weight relationship, H₀₄, condition (3.6.4) |
| L04_lab_reproduction.py | Sex ratio, maturity, GSI, L50, age of each fish by cohort slicing (3.6.7) |
| L05_lab_compare_observer.py | Lab LWR vs published LWRs and observer weights (3.5 consistency check) |
| L06_lab_summary.py | Lab_summary.xlsx, Lab_thesis_tables.xlsx, overview figure |
| run_lab_analysis.ipynb | runs L01–L06 in order (one cell per script) |

## Run (Jupyter in VS Code)
Open `run_lab_analysis.ipynb` and run its cells in order (one cell per script), or type the same lines in any notebook.
```
%cd G:\Research_Projects\Mphil\Scripts_Lab
%run L01_lab_clean_qc.py
%run L02_lab_morphometrics.py
%run L03_lab_length_weight.py
%run L04_lab_reproduction.py
%run L05_lab_compare_observer.py
%run L06_lab_summary.py
```
Close any open Excel output files first.

## Outputs — `G:\Research_Projects\Mphil\Output_Lab`
| Folder | Contents |
|---|---|
| `Tables\` | `Lab_thesis_tables.xlsx` (Chapter 4 tables L1–L12 + L8b, rounded, with Index and Figures-caption sheets), `Lab_summary.xlsx` (key numbers, output guide, settings), `L01_lab_QC.xlsx` … `L05_lab_vs_observer.xlsx` (full detail per script) |
| `Figures\` | every graph `L01_F01 … L05_F03` (.png, 300 dpi) |
| `Data\` | `L01_lab_clean.csv` (cleaned table read by L02–L06), `L03_lab_condition_per_fish.csv` |

The three folders are created automatically.

## Inputs
- Lab database: `G:\CKMR\Database\YFT_Bio_Database_final.xlsx` (first sheet)
- Observer records for L05: `G:\Research_Projects\Mphil\Output_Observers\data\cbop_yft_records_clean.pkl` (written by observer script 01)

## Settings (lab_config.py)
- LWR on straight fork length (SFL), also used for the observer comparison (observer lengths are converted to FL); also fitted on curved length (CFL), applied to the recorded observer lengths as a check.
- Maturity scale: Diaha et al. (2015). Mature = stage ≥ 3; stage "I" (indeterminate) is coded 0 and counted as immature.
- Corrections after re-checking photos/datasheets go in `MATURITY_CORRECTIONS = {"Sample_ID": stage}` (the database is not changed; L01 lists every correction in sheet `Corrections`).
- Outliers: |externally studentised residual| > 3. Gonad weights < 0.05 g treated as not measured.
- Aligned with the observer scripts: `OBS_LEN_RANGE = (20, 350)` = observer `FL_MIN`, `FL_MAX`; `OBS_L50_SFL = 101.7` (Zudaire et al. 2022, IOTC) and `OBS_L50_SENS_SFL = 75` = observer `L50_SFL`, `L50_SENS_SFL`. Change both config files together.
- Age of each lab fish (L04): cohort slicing with the same growth curves as observer script 07b (`AGE_GROWTH_SFL`); otoliths were extracted and archived but not read, so ages come from growth curves.
- α = 0.05; Bonferroni for pairwise tests; groups need ≥ 10 fish; L50 needs ≥ 10 mature and ≥ 10 immature fish.

## Check after running
1. `Tables\L01_lab_QC.xlsx` → `Small_mature_check`: fish recorded mature below 70 cm SFL, with the stage criterion, photo ID and a gonad-size check against immature fish of the same sex and size.
2. `Tables\L01_lab_QC.xlsx` → `Small_mature_by_day` / `Small_mature_by_recorder`: are small "mature" fish concentrated on some days or one recorder? L01 `Flagged_rows` (flag_cfl_sfl): SFL/CFL pairs where one length looks mistyped.
3. L05 KEY: "Observer file used" = the .pkl above; "Observer records used" ≈ 8,250.
4. `Lab_thesis_tables.xlsx` Index: 13 tables; Figures sheet: 19 figures.
