# R checks of the Python analysis

**Folder:** `G:\Research_Projects\Mphil\R_Analysis\R_checks`
**Kernel:** `R (YFT_envi)` · **R library:** the frozen `R_Analysis` renv project (nothing is installed)

## Update for the 5 December 2026 Python pack

The R checks now follow the 5 Dec 2026 Python scripts:

- **Lengths are straight fork length (FL).** Script 01 converts every recorded (curved) length once, FL = 0.781 + 0.9326 × CFL. R reads `FL_cm` (FL) and `CFL_recorded_cm` (as recorded). The old conversions inside R (`cfl_to_sfl`) are gone; L50 (101.7 / 75 cm), L∞, growth, LWR and Hampton classes are FL, used as published.
- **Length classes** are the recorded 5 cm classes in FL: 4.663 cm wide, starting at the FL of 0 cm recorded (`class_edges()`, as `cbop_config.py`). Table names use `4.66cm` (for example `T05_LF_overall_4.66cm`). Sensitivity widths are recorded 2 and 3 cm (1.87 and 2.80 cm FL).
- **Recording checks** (accepted range 20–350 cm, digit preference QC_05, lab L05 range) use the recorded lengths.
- **New checks:** the FL conversion (R01), the length-based catch weight `TW_calc_kg` recomputed in R (R01 QC_13; R08 W10, W10b, W10c, W10d; R12 C01, C11 and C13 in kg length-based; R13 headline), lab L05 PRIMARY = lab LWR on FL with converted observer lengths (RL), A01 length at age (R07b), new figure W_F05.
- ELEFAN in TropFishR searches L∞ 130–205 cm FL, as script 07.

**Before running R:** rerun the Python observer pipeline (01–13) and the lab scripts with the 5 Dec pack, then `export_for_R.py`. The R scripts stop with a clear message if the exported files are from an older Python version.


## New analysis: BLICC (R14_blicc.R)

`R14_blicc.R` is not a check of a Python step. It runs the **Bayesian Length-Interval Catch Curve** (BLICC, Paul Medley; R package `fishblicc`, Stan), which exists only in R. It uses the same cleaned lengths, length classes (4.663 cm FL), catch weights, Farley et al. (2023) growth, IOTC 2024 M, lab LWR and L50 as Python (all read from `R_check_config.json`).

It estimates F/K, selectivity and the spawning potential ratio (SPR) with credible intervals, from the whole length frequency, with growth varying between fish and M falling with length.

| Run | What changes |
|---|---|
| MAIN | logistic selectivity, catch-weighted LF (rescaled to the number of fish measured), Linf prior 169.8 cm FL (SD 5%), M/K from IOTC 2024 M at L50, full MCMC |
| S1 | dome-shaped selectivity (double-sided normal) |
| S2 | unweighted LF |
| S3 | Linf prior 183.3 cm (Kaymaram et al. 2014) |
| S4, S5 | M/K -25% / +25% |
| S6 | L50 = 75 cm FL |
| S7, S8 | first and second half of the fishing seasons (steady-state check) |

Read `Output_R/tables/R14_BLICC_vs_catch_curve.csv` first: BLICC F and SPR next to the Python catch-curve Z, F and E (script 09).

**Packages:** `fishblicc`, `rstan` and `posterior` are not in the frozen library. Install once (Windows needs Rtools), record the change, then `renv::snapshot()`:
```r
install.packages(c("remotes", "rstan", "posterior"))
remotes::install_github("PaulAHMedley/fishblicc")
renv::snapshot()
```
Without them R14 stops with a message, and the other R scripts still run.

**Caution:** with one dome-shaped gear, missing large fish can be explained by selectivity or by mortality, so F and SPR are weakly identified. MAIN is logistic (comparable with script 09); S1 shows how much the result depends on selectivity. The model assumes a steady state over 2012-2018 (S7/S8 test this).

## What this does

The Python pipeline stays the main analysis. These R scripts recompute its key results **independently**, with R's own functions and fisheries packages, from the same cleaned data. Every R number is set next to the number Python wrote in its tables. You get one workbook:

`G:\Research_Projects\Mphil\Output_R\validation\R_vs_Python_check.xlsx`

## Where R saves its results

Everything R writes goes into `G:\Research_Projects\Mphil\Output_R`, in six folders:

| Folder | Contents |
|---|---|
| `tables` | R result tables (CSV), one per result: descriptive statistics, length frequency, tests, length model, catch-at-age, catch curve, Froese indicators, size per 1° cell |
| `figures` | R figures (PNG, 300 dpi): length frequency, length-model adjusted means, ELEFAN K-scan (Python vs TropFishR), catch-at-age, length–weight, catch curve, Froese indicators, lab length conversion, maturity ogives |
| `maps` | R maps (PNG, 300 dpi): fish measured, catch-weighted mean length and % juveniles per 1° cell, fish by size category; land from Natural Earth, maritime-zone lines from your Marine Regions folder |
| `models` | Every fitted model as `.rds` (reload in R with `readRDS("…rds")`) with a readable `.txt` summary: length models (with vessel-clustered SE), ELEFAN runs, length–weight fits, catch curve, lab regressions, L50 logistic fits |
| `validation` | `R_vs_Python_check.xlsx` (the comparison), `R_vs_Python_summary.csv`, `R_session_info.txt` (R and package versions, for the appendix) |
| `checks` | One CSV of R-vs-Python comparisons per script (the workbook is built from these) |

File names start with the R script that made them (`R04_…`, `R09_…`, `RL_…`), so each file can be traced to its step.

If R and Python agree, the result does not depend on one program or on one person's code. That supports the Methods statement in the thesis, and the examiners can check it.

Nothing in `Output_Observers` or `Output_Lab` is changed. R only reads those folders. It writes to `Output_R` only.

## What is checked

Every Python script is covered. Scripts 00, 13 and L06 compute nothing new; for 13 the headline numbers it writes are recomputed.

| R script | Python step | What R recomputes and compares | R tools used |
|---|---|---|---|
| `R01_data_and_catch_weights.R` | 01 | Rows handed over, strata, catch weights of every fish (record and vessel-day raising, capped, stratum scaling); QC_04 completeness, QC_05 digit preference, QC_06 length order, QC_09 vessel-days, QC_10 strata | base R |
| `R02_observer_coverage.R` | 02 | E01/E02 vessels, trips, fishing days, sets, records and yellowfin by season and year; E03; E07/E08 by zone and province; E11 nominal CPUE per fishing day (all and core vessels) | base R |
| `R03_fishing_methods.R` | 03 | M01/M02 fish and length by method; M03 Mann–Whitney or Kruskal–Wallis, KS, chi-square of method mix; M00 decision | `stats` |
| `R04_length_frequency.R` | 04 | T02, T02w, T05, T05w | base R |
| `R05_tests_and_length_model.R` | 05 | T07 (Shapiro–Wilk, Kruskal–Wallis, Mann–Whitney, KS, Spearman), T08 Dunn, T09 KS pairs, T09c within-vessel trend, T09e–g length model | `stats`, **FSA**, `lm` + vessel-clustered SE |
| `R06_maps.R` | 06 | T10 0.5° hotspot cells, T12 length by zone, T10c GPS sensitivity; R maps per 1° cell | **sf**, **rnaturalearth**, ggplot2 |
| `R07_growth_elefan.R` | 07 | ELEFAN K-scan with L∞ fixed (run D), L∞ and K free (run A) | **TropFishR** |
| `R07b_age_composition.R` | 07b | Age of every fish, catch-at-age A02, all three growth curves | base R |
| `R08_length_weight.R` | 08 | W01, W02 (single-fish, fully measured, Theil–Sen), W03 ANCOVA, W05/W05f weight cross-check, W08 precision, W09 | `lm`, `anova` |
| `R09_catch_curve_mortality.R` | 09 | H02 all runs: Z, M (IOTC 2024, Then, Charnov, Hampton), F, E, L50 of capture | own R code **and** TropFishR::catchCurve |
| `R10_froese_indicators.R` | 10 | T11, T11b, T11c (other growth curves), T11d CI, T11e ICES indicators, T11f juveniles by season | base R |
| `R11_literature_comparison.R` | 11 | L01: φ′ of every study, this study's values carried over (all FL) | base R |
| `R12_cpue.R` | 12 | Sets table; C01, C03, C06, C07 nominal CPUE; C11/C12 IOTC totals; C14/C15 size categories; **C13 delta-lognormal standardised CPUE** (exact replication, plus R's own `glm` and a vessel bootstrap as INFO) | `lm.fit`, `glm.fit` |
| `R13_summary_consistency.R` | 13 | Headline numbers in S02 / Chapter4_summary (% juveniles under each weighting, mean and median) | base R |
| `RL_lab_checks.R` | L01–L05 | L01 KEY counts; L02 conversion and Bland–Altman; L03 LWR; L04 sex ratio and L50; L05 lab vs observer weights and b; lab equations typed into `cbop_config.py` are the current lab results | `lm`, `glm`, `chisq.test`, `binom.test` |
| `R99_summary.R` | — | Collects everything into the workbook | **openxlsx** |

Not repeated in R: the cleaning rules themselves (dates, vessel names, GPS fixes, duplicates; R starts from Python's cleaned records), script 00 (checks map files) and L06 (collects the lab KEY sheets that RL checks).

## Figures and maps in R

The `RF…` scripts redraw **every figure and map of the Python pipeline in R** (about 100), with the same file names, so the two can be compared side by side:

| Python | R |
|---|---|
| `Output_Observers\figures`, `Output_Observers\maps`, `Output_Lab\Figures` | `Output_R\figures`, `Output_R\maps` |

| R script | Python figures and maps redrawn |
|---|---|
| `RF01_quality_coverage_methods.R` | 00 M00a, M00b; 01 QC_F02, QC_digit_preference; 02 F11, F12, F13, F17, M05, M06, M07; 03 F15, F16 |
| `RF04_length_frequency.R` | F01, F02, F02b, F03, F04, F05, F14, F18, F19 |
| `RF05_tests.R` | F06, F07, F08, F09, F20, F21, F22 |
| `RF06_spatial_maps.R` | M00c, M01, M02, M02b, M03, M04, M_QC, M08 |
| `RF07_growth_age.R` | G_F01a/b, G_F02-G_F09 (TropFishR), A_F01-A_F04, A_M01-A_M03 |
| `RF08_10_weight_mortality_indicators.R` | W_F01-W_F04, H_F01-H_F04, F10, F10b-F10e |
| `RF11_literature.R` | L_F01-L_F04 |
| `RF12_cpue_maps.R` | C_F01-C_F06, C_M01-C_M10 |
| `RFL_lab_figures.R` | L01_F01-L05_F03 (L06 draws no figure) |

Every quantity is recomputed in R from the cleaned data, except four figures that show a Python-only step: G_F03 and G_F06 (group fits and bootstrap of `elefan_py`), M_QC (GPS corrections of script 01) and the published values in L_F01-L_F04. These are drawn in R from the Python table, and the figure index says so. The maps use the same Marine Regions shapefiles as Python (land, internal waters, 12 and 24 nm, EEZ, ECS, high seas); without them, R draws land from Natural Earth.

The R figures are R's own drawings (ggplot2), not pixel copies: colours, scales and titles follow the Python ones, and every R title ends in "(R)".

The workbook sheet **Figures** lists every figure and map: whether the Python file exists, whether R saved its version, the data source, and the error if one was not made. Python figures without an R version are listed as NO R VERSION.

## How to run it (once the files are copied)

**Step 0 – copy the folder.** Put the `R_checks` folder inside `G:\Research_Projects\Mphil\R_Analysis\`.

**Step 1 – hand the data from Python to R.** R cannot open Python's `.pkl` files. Run this once now, and again whenever you rerun observer script 01. Use PowerShell:

```powershell
Set-Location 'G:\Research_Projects\Mphil'
.\YFT_envi\Scripts\Activate.ps1
Set-Location '.\R_Analysis\R_checks'
python export_for_R.py
```

It writes four files to `Shared_Data`: the cleaned yellowfin records and lengths and the all-species records as Parquet, and `R_check_config.json`. The JSON holds L50, the growth curves, M-at-age, class width and weighting, all read directly from `cbop_config.py` and `lab_config.py`. R therefore uses exactly the Python settings, and no value is typed twice.

**Step 2 – run the checks.** Open `run_R_checks.ipynb` in VS Code. Choose **Select Kernel → Jupyter Kernel → R (YFT_envi)**, then **Run All**. Cell 2 can do Step 1 for you. Instead of the notebook you can use PowerShell:

```powershell
Set-Location 'G:\Research_Projects\Mphil\R_Analysis\R_checks'
& 'C:\Program Files\R\R-4.6.2\bin\Rscript.exe' run_all_R_checks.R
```

The ELEFAN step (R07) and the CPUE bootstrap (R12) take a few minutes each; the rest takes seconds.

**Step 3 – read the workbook** `Output_R\validation\R_vs_Python_check.xlsx`:

| Sheet | Contents |
|---|---|
| Summary | Counts by script and status |
| To look at | Only the rows that need attention. Empty means everything agreed |
| All checks | Every comparison: Python value, R value, difference, tolerance |
| Session | R and package versions and the Python settings used (for the appendix) |
| Figures | Every Python figure and map with its R version and status |

| Status | Meaning |
|---|---|
| MATCH | R = Python, within the rounding Python used when saving the table |
| DIFFERENT | They disagree. Read the `note` column, then check that step |
| INFO | Not expected to be identical: random bootstrap, a different ELEFAN search, KS p with tied lengths |
| NOT FOUND | The Python table or row is missing, usually because that Python step was not run |
| ERROR | The R step failed. The message is in `note`, and the other steps still ran |

R's own results are in the other five folders (see *Where R saves its results*).

## What to expect

- **Exact agreement** is expected for counts, weights, descriptive statistics, rank tests, Dunn tests, the length model, the catch curve, M, E, Froese indicators, age composition and the lab regressions.
- **ELEFAN (R07)** is reported as INFO. TropFishR and `elefan_py.py` score the same Rn, but they search differently. Script 07 already shows that K is not identifiable. The useful question is whether TropFishR also finds several Rn peaks and an L∞ at the search limit. If it does, that independently supports using Farley et al. (2023) growth downstream.
- **Bootstrap CIs (R10, R12)** use different random numbers, so they are INFO. They should be close.
- **Standardised CPUE (R12, C13)** is replicated exactly, with the same small ridge penalty in the logistic part. An extra INFO row refits it with R's own `glm()` without the penalty; the two should be close, and a large gap would mean the model is near separation (a vessel or cell with only zero or only positive sets).
- New for a first run of R02, R03, R06 checks, R08 extensions, R10 extensions, R11, R12, R13 and the L01/L05 lab checks: these were written against the Python code but not yet run on your data, so a first-run ERROR or DIFFERENT row in them may come from the R side. Send it back and it will be resolved as before.
- **Python detail (R04):** if the longest fish lay exactly on the upper edge of the last length class, `pd.cut(right=False)` would leave it out of T05/T05w. With the new class limits (just below each recorded 5 cm value) this should no longer happen; the workbook still shows the count as INFO.
- **W10 / C13 bootstrap CIs** use different random numbers in R and Python, so they are INFO rows.
- Shapiro–Wilk is compared only for seasons with 5,000 fish or fewer. Above that, Python tests a random subsample.

## If something goes wrong

| Message | What to do |
|---|---|
| `R_check_config.json not found` / `Parquet files not found` | Run Step 1 |
| `These R packages are not available` | The kernel is not using the R_Analysis library. Run cell 1 of the notebook, check `.libPaths()` (environment guide, section 7) |
| `... not found - run observer script 01 first` | Run the Python pipeline first |
| `ELEFAN_GA failed` / grid used | Fine. GA is not in the frozen library, so R uses TropFishR's grid search. Do not install GA unless you record the change (maintenance policy) |
| Any other ERROR or DIFFERENT row | Send the *To look at* sheet (or the error text) back in this chat |

These scripts were written to match the Python code line by line. They could not be run before delivery, because there was no R or data in the workspace where they were written. If one step fails on the first run, the others continue, and the failure appears as an ERROR row.

## Privacy

`Shared_Data` holds the cleaned records with vessel registration numbers. Do not upload it or put it on GitHub. The R check tables contain no registration numbers.

## Five R basics for reading these scripts

```r
x <- 5                   # "<-" stores a value (R's "=")
d$FL_cm                  # column FL_cm of table d
mean(d$FL_cm)            # call a function
source("R04_length_frequency.R")   # run a whole script
# a comment                R ignores everything after #
```
