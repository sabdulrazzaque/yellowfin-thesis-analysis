# Yellowfin tuna length frequency in Pakistan's tuna gillnet fishery

Analysis code, documentation and figures for the M.Phil. thesis

> **Length Frequency of the Yellowfin Tuna: Assessment of Third-Party Observations on Gillnet Tuna Fisheries of Pakistan**
> Shoaib Abdul Razzaque, Institute of Marine Science, University of Karachi (supervisor: Dr. Nuzhat Afsar)

The thesis uses two data sets:

| Data set | Period | What it holds |
|---|---|---|
| Crew-based observer data from WWF-Pakistan's tuna gillnet programme | Aug 2012 – May 2018 | 30 vessels, 417 trips, 10,931 sets; 21,488 yellowfin measured on 27 vessels |
| Port sampling at Karachi Fish Harbour, measured at the laboratory | Sep 2025 – May 2026 | 1,898 yellowfin; the smallest yellowfin landed each sampling day |

**The raw data are not in this repository** (see [Data access](#data-access)). The code, the documentation and every figure and map used in the thesis are.

---

## Main results (final run, 29 December 2026)

| Quantity | Value |
|---|---|
| Catch below L50 = 101.7 cm FL (Zudaire et al. 2022) | 95.8 % catch-weighted (82.3 % unweighted) |
| Catch-weighted mean / median length | 71.2 / 69.8 cm FL |
| Length trend over fishing seasons (with vessel effect) | +3.48 cm per season (95 % CI 0.30–6.66) |
| Total mortality Z (length-converted catch curve) | 1.48 yr⁻¹ (1.32–1.64) |
| Natural mortality M (IOTC 2024) / F / E | 0.70 / 0.78 yr⁻¹ / 0.53 |
| BLICC F/K and spawning potential ratio | 5.01 (90 % CrI 3.90–6.24); SPR 1.5 % (0.8–3.0 %) |
| Froese indicators Pmat / Popt / Pmega | 4.2 % / 2.6 % / 0.6 % |
| Lab length–weight relationship | W = 1.684 × 10⁻⁵ · SFL^3.040 (n = 1,887) |
| Curved to straight fork length | SFL = 0.781 + 0.9326 · CFL |
| Python vs R cross-check | 1,559 values matched, 0 differed (162 information only) |

Growth follows Farley et al. (2023, otolith-based): the length frequencies could not estimate growth (ELEFAN fits fell below the published range of φ′). All lengths are straight fork length (FL). Weights on figures and maps are in kg or numbers of fish. More results: [RESULTS.md](RESULTS.md).

---

## Analysis flow

![Analysis flow](docs/analysis_flow.png)

```mermaid
flowchart LR
    OBS[("Observer data<br/>2012-2018")] --> P1["Python observer scripts<br/>00-13"]
    LAB[("Lab data<br/>2025-2026")] --> P2["Python lab scripts<br/>L01-L04"]
    P2 -- "length conversion + LWR" --> P1
    P1 --> P3["Lab L05-L06"]
    P1 --> X["export_for_R.py"]
    P3 --> X
    X --> R["R checks R01-R13, RL<br/>TropFishR (R07), BLICC (R14)"]
    R --> V["R99: Python vs R"]
    R --> F["Python 11, 13, 14<br/>thesis figure set"]
    V --> F
    F --> T[["Thesis"]]
```

Details of every step, the files passed between steps and the thesis section of each output: [docs/ANALYSIS_FLOW.md](docs/ANALYSIS_FLOW.md).

---

## Repository layout

```
yellowfin-thesis-analysis/
├── README.md                 this file
├── RUN_ORDER.md              step-by-step run order (Python, then R, then final figures)
├── RUN_ALL_PYTHON.ipynb      runs every Python script in order
├── requirements.txt          minimum Python packages
├── requirements_YFT_final.txt exact versions of the environment used for the thesis
├── Scripts_Observers/        Chapter 4 – observer data (Python)
│   ├── cbop_config.py        paths, constants (L50, growth, M, conversions), helpers
│   ├── 00 … 14 *.py          one script per analysis step (see table below)
│   ├── elefan_py.py          ELEFAN implementation used by script 07
│   ├── fig_style.py          shared figure and map style
│   └── vessel_list_example.txt  template for vessel_list.txt (real list not shared)
├── Scripts_Lab/              Chapter 4 – laboratory / port-sampling data (Python, L01 … L06)
├── R_Analysis/
│   ├── renv.lock, renv/      exact R package versions (restore with renv)
│   └── R_checks/             R validation (R00–R14) and R figures (RF*, RFL, RL)
├── Scripts_Slides/           builds a PowerPoint of all figures (optional)
├── RESULTS.md                main results with the script and table behind each
├── CHANGELOG.md              versions of this repository
├── figures/Thesis_figures/   the 95 figures and maps used in the thesis + Thesis_figure_list.csv/.xlsx
├── docs/                     ANALYSIS_FLOW.md (+ diagram), ANALYSIS_GUIDE.md, GITHUB_UPLOAD.md
└── Shared_Data/              empty placeholder for the (not shared) input files
```

### Observer scripts (`Scripts_Observers`)

| Script | Step | Main outputs |
|---|---|---|
| 00_check_map_layers | checks the Marine Regions shapefiles | layer list |
| 01_clean_and_quality_check | cleaning, length conversion, catch weights, QC | clean data, QC figures |
| 02_observer_coverage | trips, sets, fishing days, sampling intensity | F11–F13, F18 |
| 03_fishing_method_check | fishing method shares | F15, F16 |
| 04_length_frequency | catch-weighted length frequency | F01–F05, F14, F19 |
| 05_temporal_spatial_tests | tests and mixed length model with wild bootstrap | F06–F09, F20–F22 |
| 06_spatial_maps | position, mean FL, % below L50 and effort maps | M01–M08 |
| 07_growth_vbgm / 07b_age_composition | ELEFAN checks; age composition with Farley et al. (2023) growth | A_F*, A_M* |
| 08_length_weight | reported vs length-based catch weight | W_F* |
| 09_mortality_catch_curve | length-converted catch curve, Z, F, E | H_F* |
| 10_length_based_indicators | Froese (2004) indicators with bootstrap CI | F10* |
| 11_literature_comparison | growth, mortality and LWR vs published studies | L_F* |
| 12_cpue_and_iotc_grid_maps | standardised CPUE; IOTC 1° and 5° grid maps | C_F*, C_M* |
| 13_chapter4_summary | Chapter 4 tables and numbers | summary tables |
| 14_thesis_figures | copies and numbers the thesis figures | `Thesis_figures/` |

### Laboratory scripts (`Scripts_Lab`)

L01 cleaning and QC · L02 morphometrics and curved→straight FL conversion · L03 length–weight and condition · L04 sex ratio, maturity, GSI · L05 comparison with observer data · L06 summary. Settings are in `lab_config.py`.

### R checks (`R_Analysis/R_checks`)

`export_for_R.py` writes the Python results for R. `run_all_R_checks.R` (or `run_R_checks.ipynb`) then runs R00–R14: an independent re-calculation of the main numbers (catch weights, tests, length model, TropFishR ELEFAN, catch curve, Froese indicators, CPUE GLMs, BLICC with `fishblicc`) and the R versions of the maps. R99 writes the Python-vs-R comparison table.

---

## How to run

1. **Python** (3.12 or later; the thesis used 3.14):
   ```bash
   python -m venv YFT_envi
   YFT_envi\Scripts\activate            # Windows  (Linux/macOS: source YFT_envi/bin/activate)
   pip install -r requirements_YFT_final.txt
   ```
2. **Paths.** Point the scripts at your copy of the data with environment variables (or edit the defaults at the top of the config files):

   | Variable | Used by | Meaning |
   |---|---|---|
   | `CBOP_DB` | cbop_config.py | observer database (.xlsx) |
   | `CBOP_OUT` | cbop_config.py | output folder for observer results |
   | `CBOP_LAYERS` | cbop_config.py | Marine Regions shapefile folder (EEZ, 12 nm, 24 nm) |
   | `CBOP_LAND` | cbop_config.py | optional land shapefile (Natural Earth 10 m) |
   | `LAB_DB_PATH`, `LAB_OUT_DIR` | lab_config.py | laboratory database and output folder |
   | `MPHIL_ROOT` | export_for_R.py | project root folder |

   In R, set `PROJECT_ROOT` at the top of `R_Analysis/R_checks/R00_setup.R`.
3. **Run order** (details in [RUN_ORDER.md](RUN_ORDER.md)):
   1. `Scripts_Lab` L01 → L04, then `L04b_check_lab_values_in_config.py` (the observer scripts use the lab length conversion and length–weight relationship typed into `cbop_config.py`)
   2. `Scripts_Observers` 00 → 13, then `Scripts_Lab` L05 → L06 (or `RUN_ALL_PYTHON.ipynb`, which runs 1 and 2 in this order)
   3. `R_Analysis/R_checks/export_for_R.py` (run it before opening R, or restart the R session first: on Windows an open R session locks the exported files), then in R: `renv::restore()` and `source("run_all_R_checks.R")`
   4. `Scripts_Observers` 11, 13 and 14 again, so the literature comparison, the summary and the thesis figures include the R results (BLICC, TropFishR).

---

## Figures and maps

All 95 figures and maps in the thesis are in [`figures/Thesis_figures`](figures/Thesis_figures). File names start with the thesis figure number (`Fig_4.15_…` = Figure 4.15; `Fig_A.…` = Appendix A). `Thesis_figure_list.csv` gives, for each figure, the script that made it, the draft caption and why it is in the thesis.

Maps use the Pakistan EEZ, territorial sea and contiguous zone from Marine Regions (Flanders Marine Institute) and the IOTC 1° and 5° grids. Positions are shown aggregated to grid cells; no individual vessel is identified (vessels are coded V01–V34).

---

## Data access

The observer data were collected by WWF-Pakistan's crew-based observer programme and the laboratory data by WWF-Pakistan's port-sampling work. Both belong to **WWF-Pakistan** and were used in the thesis with permission. They are **not** included here, and `.gitignore` keeps data files, output tables and the vessel list out of the repository. Requests for the data should go to WWF-Pakistan (Marine Programme, Karachi).

Without the data, the scripts can still be read and reviewed; to run them you need input files in the same format (column names are listed in `docs/ANALYSIS_GUIDE.md`).

---

## Citation

If you use this code, please cite the thesis:

> Razzaque, S. A. (2026). *Length frequency of the yellowfin tuna: assessment of third-party observations on gillnet tuna fisheries of Pakistan* [M.Phil. thesis]. Institute of Marine Science, University of Karachi.

and the repository (see `sabdulrazzaque`).

## Licence

Code: MIT licence (see `LICENSE`). Figures and documentation: CC BY 4.0. The data are not covered by either licence.

## Acknowledgements

WWF-Pakistan's crew-based observers and the skippers and crew of the participating gillnet vessels; the staff of Karachi Fish Harbour; and Dr. Nuzhat Afsar, Institute of Marine Science, University of Karachi.
