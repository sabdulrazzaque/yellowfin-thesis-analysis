# Ch4_lab_scripts — laboratory analysis of yellowfin tuna (thesis sections 3.6.4, 3.6.7, Chapter 4)

Separate from the observer scripts (00–12). Python only: pandas, numpy, scipy, matplotlib, openpyxl.

## Files (all in G:\Research_Projects\Mphil\Scripts_lab)
| File | Thesis use |
|---|---|
| lab_config.py (L00) | Paths, column names, sex/maturity coding, maturity corrections, QC limits, published values |
| lab_tools.py | Shared functions (regressions, tests, Excel writing) |
| L01_lab_clean_qc.py | Data checks (3.5) |
| L02_lab_morphometrics.py | CFL–SFL conversion, girth and height vs length (3.6.4) |
| L03_lab_length_weight.py | Length–weight relationship, H₀₄, condition (3.6.4) |
| L04_lab_reproduction.py | Sex ratio, maturity, GSI, L50 (3.6.7) |
| L05_lab_compare_observer.py | Lab LWR vs published LWRs and observer weights (3.5 consistency check) |
| L06_lab_summary.py | Lab_summary.xlsx, Lab_thesis_tables.xlsx, overview figure |

## Run (Jupyter in VS Code)
```
%cd G:\Research_Projects\Mphil\Scripts_lab
%run L01_lab_clean_qc.py
%run L02_lab_morphometrics.py
%run L03_lab_length_weight.py
%run L04_lab_reproduction.py
%run L05_lab_compare_observer.py
%run L06_lab_summary.py
```
Close any open Excel output files first.

## Outputs — `G:\Research_Projects\Mphil\output_lab`
| Folder | Contents |
|---|---|
| `Tables\` | `Lab_thesis_tables.xlsx` (Chapter 4 tables L1–L12 + L8b, rounded, with Index and Figures-caption sheets), `Lab_summary.xlsx` (key numbers, output guide, settings), `L01_lab_QC.xlsx` … `L05_lab_vs_observer.xlsx` (full detail per script) |
| `Figures\` | every graph `L01_F01 … L06_F01` (.png, 300 dpi) |
| `Data\` | `L01_lab_clean.csv` (cleaned table read by L02–L06), `L03_lab_condition_per_fish.csv` |

The three folders are created automatically.

## Inputs
- Lab database: `G:\CKMR\Database\YFT_Bio_Database_final.xlsx` (first sheet)
- Observer records for L05: `G:\Research_Projects\Mphil\Output\data\cbop_yft_records_clean.pkl` (written by observer script 01)

## Settings (lab_config.py)
- LWR on straight fork length (SFL); also fitted on curved length (CFL), which is used for the observer comparison because the crew measured along the body with a tape.
- Maturity scale: Diaha et al. (2015). Mature = stage ≥ 3; stage "I" (indeterminate) is coded 0 and counted as immature.
- Corrections after re-checking photos/datasheets go in `MATURITY_CORRECTIONS = {"Sample_ID": stage}` (the database is not changed; L01 lists every correction in sheet `Corrections`).
- Outliers: |externally studentised residual| > 3. Gonad weights < 0.05 g treated as not measured.
- α = 0.05; Bonferroni for pairwise tests; groups need ≥ 10 fish; L50 needs ≥ 10 mature and ≥ 10 immature fish.

## Check after running
1. `Tables\L01_lab_QC.xlsx` → `Small_mature_check`: fish recorded mature below 70 cm SFL, with the stage criterion, photo ID and a gonad-size check against immature fish of the same sex and size.
2. `Tables\L01_lab_QC.xlsx` → `Small_mature_by_day` / `Small_mature_by_recorder`: are small "mature" fish concentrated on some days or one recorder? L01 `Flagged_rows` (flag_cfl_sfl): SFL/CFL pairs where one length looks mistyped.
3. L05 KEY: "Observer file used" = the .pkl above; "Observer records used" ≈ 8,250.
4. `Lab_thesis_tables.xlsx` Index: 13 tables; Figures sheet: 19 figures.
