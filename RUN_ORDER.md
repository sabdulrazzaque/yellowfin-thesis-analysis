# Run order: every script, Python and R (29 December 2026)

The default paths are those of the thesis computer (`G:\Research_Projects\Mphil\`); change them as described in the README.
`Scripts_Observers\vessel_list.txt` (vessel registration numbers) is not in this repository; copy `vessel_list_example.txt` and fill in your own list.

## The easy way: three notebooks

| | Notebook | Kernel |
|---|---|---|
| 1 | `RUN_ALL_PYTHON.ipynb` (this folder) | **Python (YFT_envi)** |
| 2 | `R_Analysis\R_checks\run_R_checks.ipynb` | **R (YFT_envi)** |
| 3 | `Scripts_Slides\run_slides.ipynb` (slides, last) | **Python (YFT_envi)** |

Open each, Run All: Python first, then R, then the slides (3).

All slide scripts are in `Scripts_Slides` (`run_slides.ipynb`, `make_slides_python.py`, `make_slides_R.py`, `make_figure_slides.py`); the analysis notebooks and `run_all_R_checks.R` no longer make slides.
- `make_slides_python.py` -> `Mphil_Python_figures_and_maps_<date>.pptx` (observer and lab)
- `make_slides_R.py` -> `Mphil_R_figures_and_maps_<date>.pptx` (BLICC and R figures and maps)

Order in short: lab L01-L04 -> check -> observer 00-13 -> lab L05-L06 -> export to R -> R (checks + BLICC) -> Python 11, 13 and 14 (section 6 of RUN_ALL_PYTHON.ipynb: TropFishR growth, R figures, thesis figure set) -> slides (Scripts_Slides\run_slides.ipynb).

Changes between versions: see `CHANGELOG.md`.

**Before the R checks:** run `export_for_R.py` (step 23) before opening the R notebook, or restart the R kernel first. On Windows an open R session keeps the exported data files open, and the export then stops with `OSError: [Errno 22] Invalid argument`.

**First time in R:** run `source("R_setup_packages.R")` once (cell 1b of the R notebook), restart the R kernel, then Run All.

## Every script in order

| Step | Program | Folder | Script | What it does |
|---|---|---|---|---|
| 1 | Python | Scripts_Lab | `L01_lab_clean_qc.py` | lab data cleaning and checks |
| 2 | Python | Scripts_Lab | `L02_lab_morphometrics.py` | conversion FL = a + b x CFL |
| 3 | Python | Scripts_Lab | `L03_lab_length_weight.py` | length-weight on FL, condition |
| 4 | Python | Scripts_Lab | `L04_lab_reproduction.py` | sex ratio, maturity, GSI, L50 |
| 5 | Python | Scripts_Lab | `L04b_check_lab_values_in_config.py` | **new**: are the lab values typed into cbop_config.py current? (OK / MISMATCH) |
| 6 | Python | Scripts_Observers | `00_check_map_layers.py` | map layers |
| 7 | Python | Scripts_Observers | `01_clean_and_quality_check.py` | cleaning, FL conversion, catch weights (always first of 01-13) |
| 8 | Python | Scripts_Observers | `02_observer_coverage.py` | coverage, effort |
| 9 | Python | Scripts_Observers | `03_fishing_method_check.py` | fishing methods |
| 10 | Python | Scripts_Observers | `04_length_frequency.py` | length frequency (objective 1) |
| 11 | Python | Scripts_Observers | `05_temporal_spatial_tests.py` | tests, length model (objective 3) |
| 12 | Python | Scripts_Observers | `06_spatial_maps.py` | maps, hotspots |
| 13 | Python | Scripts_Observers | `07_growth_vbgm.py` | ELEFAN growth (3-8 min) |
| 14 | Python | Scripts_Observers | `07b_age_composition.py` | age, catch-at-age |
| 15 | Python | Scripts_Observers | `08_length_weight.py` | length-weight, weight check |
| 16 | Python | Scripts_Observers | `09_mortality_catch_curve.py` | catch curve Z, M, F, E |
| 17 | Python | Scripts_Observers | `10_length_based_indicators.py` | Froese / ICES indicators |
| 18 | Python | Scripts_Observers | `11_literature_comparison.py` | published studies |
| 19 | Python | Scripts_Observers | `12_cpue_and_iotc_grid_maps.py` | CPUE, IOTC grid maps |
| 20 | Python | Scripts_Observers | `13_chapter4_summary.py` | Chapter4_summary.xlsx |
| 21 | Python | Scripts_Lab | `L05_lab_compare_observer.py` | lab vs observer (needs step 7) |
| 22 | Python | Scripts_Lab | `L06_lab_summary.py` | Lab_summary.xlsx |
| 23 | Python | R_Analysis\R_checks | `export_for_R.py` | hands data and settings to R (Shared_Data) |
| 24a | R (once) | R_Analysis\R_checks | `R_setup_packages.R` | first time only: installs and records the R packages (renv) |
| 24 | R | R_Analysis\R_checks | `R01` ... `R13`, `RL_lab_checks.R` | R checks of the Python numbers (R00_setup.R is loaded by each) |
| 25 | R | R_Analysis\R_checks | `R14_blicc.R` | **new**: BLICC Bayesian length-interval catch curve |
| 26 | R | R_Analysis\R_checks | `R99_summary.R` | R_vs_Python_check.xlsx |
| 27a | Python | Scripts_Observers | `11_literature_comparison.py`, `13_chapter4_summary.py` (again) | use the R results (TropFishR growth, R figure list) |
| 27b | Python | Scripts_Observers | `14_thesis_figures.py` | **new**: BLICC sensitivity figure H_F05, M table TH01, check TH02; copies the chosen figures in thesis order to `Thesis_figures` with `Thesis_figure_list.xlsx` |
| 28 | Python | Scripts_Slides | `run_slides.ipynb` (`make_slides_python.py`, `make_slides_R.py`) | slides: Python figures and maps, R figures and maps |

Both decks in one file instead: `python make_figure_slides.py all` (after R).

Steps 24-26 (R) in one go from PowerShell (no slides; then run steps 27a-28):
```powershell
Set-Location 'G:\Research_Projects\Mphil\R_Analysis\R_checks'
& 'C:\Program Files\R\R-4.6.2\bin\Rscript.exe' run_all_R_checks.R
```

## Helper files (never run on their own; the scripts load them)
Python: `cbop_config.py`, `elefan_py.py`, `fig_style.py` (Observers); `lab_config.py`, `lab_tools.py`, `fig_style.py` (Lab).
R: `R00_setup.R`, `RF_setup.R`.
Slides (Scripts_Slides): `make_figure_slides.py` (used by `make_slides_python.py` and `make_slides_R.py`).

## Optional (switched off): R copies of the Python figures
`RF01` ... `RFL_lab_figures.R` redraw about 100 Python figures in R. They duplicate the Python figures, so
`run_all_R_checks.R` skips them (`RUN_R_FIGURES <- FALSE`) and their notebook cells are commented out.
Set `RUN_R_FIGURES <- TRUE` only if you want to compare figures side by side (and `INCLUDE_R_COPIES = True` in `make_figure_slides.py` to put them on slides).

## Install once
- Python: `pip install -r requirements.txt`
- R, for BLICC only (not in the frozen library; Windows needs Rtools; record the change):
  ```r
  install.packages(c("remotes", "rstan", "posterior"))
  remotes::install_github("PaulAHMedley/fishblicc")
  renv::snapshot()
  ```

## When to rerun what
| You changed | Rerun from |
|---|---|
| lab data | step 1 (all) |
| observer database or cbop_config.py | step 6 onwards |
| only a figure style | the script of that figure, then step 27b and the slides (step 28) |
| only R scripts | steps 24-28 (28 = slides) (step 23 only if Python step 7 was rerun) |
| any figure | step 27b (`14_thesis_figures.py`) so `Thesis_figures` holds the new version |
