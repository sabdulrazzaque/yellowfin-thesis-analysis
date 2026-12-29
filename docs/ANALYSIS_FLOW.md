# Analysis flow

This page shows how the data move through the scripts: which script reads what, what it writes, and where each result ends up in the thesis. A picture of the same flow is in [`analysis_flow.png`](analysis_flow.png) (and [`analysis_flow.svg`](analysis_flow.svg)).

## 1. Overview

```mermaid
flowchart TD
    subgraph IN["Input data (WWF-Pakistan, not in this repository)"]
        OBS[("Crew-based observer database<br/>Aug 2012 - May 2018<br/>Excel")]
        LAB[("Port sampling, Karachi Fish Harbour<br/>Sep 2025 - May 2026<br/>Excel")]
        LYR[("Marine Regions layers<br/>EEZ, 12 nm, 24 nm; IOTC grids")]
    end

    subgraph LABA["Laboratory analysis - Python (Scripts_Lab)"]
        L01["L01 cleaning and QC"] --> L02["L02 curved to straight FL<br/>girth, height"]
        L02 --> L03["L03 length-weight<br/>condition"]
        L03 --> L04["L04 sex ratio, maturity<br/>GSI, indicative L50"]
        L04 --> L04b{"L04b lab values in<br/>cbop_config.py current?"}
    end

    subgraph OBSA["Observer analysis - Python (Scripts_Observers)"]
        S00["00 map layers"] --> S01["01 cleaning, QC, FL conversion,<br/>catch weights"]
        S01 --> S02["02 coverage, effort"]
        S01 --> S03["03 fishing methods"]
        S01 --> S04["04 length frequency<br/>(objective 1)"]
        S04 --> S05["05 tests, length model, trend<br/>(objective 3)"]
        S01 --> S06["06 maps, hotspots<br/>(objective 3)"]
        S04 --> S07["07 ELEFAN growth<br/>07b age, catch-at-age (objective 2)"]
        S01 --> S08["08 length-weight,<br/>reported vs length-based weight"]
        S07 --> S09["09 catch curve: Z, M, F, E"]
        S04 --> S10["10 Froese and ICES indicators"]
        S09 --> S11["11 comparison with<br/>published studies"]
        S01 --> S12["12 CPUE, IOTC 1 and 5 degree grids"]
        S11 --> S13["13 Chapter 4 summary tables"]
    end

    subgraph LABB["Laboratory, part 2 (Python)"]
        L05["L05 lab vs observer weights<br/>and published LWRs"] --> L06["L06 lab summary tables"]
    end

    subgraph RA["Independent checks and Bayesian model - R (R_Analysis/R_checks)"]
        EXP["export_for_R.py<br/>parquet data + R_check_config.json"] --> RCH["R01-R13, RL<br/>recalculate every main number"]
        EXP --> R07["R07 ELEFAN in TropFishR"]
        EXP --> R14["R14 BLICC: F/K, selectivity, SPR<br/>(fishblicc, Stan)"]
        RCH --> R99["R99 Python vs R table"]
        R07 --> R99
        R14 --> R99
    end

    subgraph FIN["Final step - Python"]
        F11["11 and 13 again<br/>(use the R results)"] --> F14["14 thesis figure set<br/>Thesis_figures + figure list"]
    end

    OBS --> S01
    LAB --> L01
    LYR --> S00
    L04b -->|"OK: lab conversion and LWR"| S01
    S01 --> L05
    S13 --> EXP
    L06 --> EXP
    R07 --> F11
    R14 --> F14
    R99 --> F14
    F14 --> THESIS[["Thesis Chapters 3-5<br/>and Appendix A"]]
```

**Main analysis vs checks.** Python does the data preparation and the main analysis. R repeats the main calculations independently (catch weights, tests, length model, ELEFAN, catch curve, indicators, CPUE models, laboratory relationships) and adds the Bayesian length-interval catch curve (BLICC). `R99_summary.R` lists every compared value; in the final run 1,559 values matched, none differed, and 162 were information only (R-only results with nothing to compare).

## 2. How the two data sets are linked

```mermaid
flowchart LR
    LAB[("Laboratory fish<br/>n = 1,898")] --> CONV["SFL = 0.781 + 0.9326 CFL"]
    LAB --> LWR["W = 1.684e-5 SFL^3.040"]
    CONV --> OBSFL["Every crew-recorded curved length<br/>converted once to straight FL"]
    LWR --> OBSW["Length-based catch weight<br/>of each observer record"]
    OBSFL --> LF["Catch-weighted length frequency,<br/>maturity, age, mortality, indicators"]
    OBSW --> WCHK["Check of crew-reported weights<br/>(length-based / reported = 1.61)"]
    LAB -. "smallest fish landed each day:<br/>never used for length frequency" .-> LF
```

The laboratory sample deliberately took the smallest yellowfin landed on each sampling day, so it is used only for relationships measured on the same fish (length conversion, length-weight, condition, maturity), never for length frequency.

## 3. Catch weighting (scripts 01 and 04)

```mermaid
flowchart LR
    A["Measured fish<br/>(up to 3 per record)"] --> B["x record factor<br/>fish caught / fish measured"]
    B --> C["x stratum factor<br/>season x quarter x 5 degree cell"]
    C --> D["Catch-weighted length frequency<br/>of the observed vessels"]
    A --> E["Unweighted<br/>(each fish once, for comparison)"]
    C --> F["Sensitivity: factors capped at P95;<br/>raising to vessel-day"]
```

The weights raise the sample to the catch of the observed vessels only, not to the national fleet.

## 4. Script, output and thesis section

| Step | Script | Main outputs | Thesis |
|---|---|---|---|
| Lab cleaning | `Scripts_Lab/L01_lab_clean_qc.py` | `L01_lab_QC.xlsx`, cleaned lab table | 3.4, 4.9.1 |
| Length conversion | `Scripts_Lab/L02_lab_morphometrics.py` | CFL-SFL regression, girth, height | 3.5, 4.9.2, Fig 3.3 |
| Length-weight | `Scripts_Lab/L03_lab_length_weight.py` | LWR by sex and season, condition | 4.5, 4.9.3, 5.7 |
| Reproduction | `Scripts_Lab/L04_lab_reproduction.py` | sex ratio, maturity stages, GSI, L50 | 4.9.4, 5.7 |
| Config check | `Scripts_Lab/L04b_check_lab_values_in_config.py` | OK / MISMATCH list | - |
| Cleaning and QC | `Scripts_Observers/01_clean_and_quality_check.py` | clean records and lengths, QC tables | 3.5, 4.1, 5.1 |
| Coverage | `02_observer_coverage.py` | trips, fishing days, sets, sampling intensity | 4.1 |
| Fishing methods | `03_fishing_method_check.py` | method shares | 3.5 |
| Length frequency | `04_length_frequency.py` | descriptive statistics, LF tables | 4.2, 5.2 |
| Tests and model | `05_temporal_spatial_tests.py` | Kruskal-Wallis, Dunn, length model, trend | 4.3, 5.3 |
| Maps | `06_spatial_maps.py` | mean FL, % juveniles, effort maps | 4.3 |
| Growth and age | `07_growth_vbgm.py`, `07b_age_composition.py` | ELEFAN runs, catch-at-age | 4.4, 5.4 |
| Weights | `08_length_weight.py` | reported vs length-based catch weight | 4.5 |
| Mortality | `09_mortality_catch_curve.py` | Z, M, F, E and sensitivity runs | 4.6, 5.5 |
| Indicators | `10_length_based_indicators.py` | Pmat, Popt, Pmega, ICES ratios | 4.7, 5.6 |
| Literature | `11_literature_comparison.py` | comparison with published growth, M, LWR | 5.4, 5.5, 5.7 |
| CPUE, IOTC grids | `12_cpue_and_iotc_grid_maps.py` | nominal and standardised CPUE, IOTC-format tables | 4.8, 5.8 |
| Summary | `13_chapter4_summary.py` | `Chapter4_summary.xlsx`, key results table | Chapter 4 |
| Lab vs observer | `Scripts_Lab/L05_lab_compare_observer.py` | weight ratio, b comparison | 4.5, 5.7 |
| Lab summary | `Scripts_Lab/L06_lab_summary.py` | `Lab_summary.xlsx`, lab thesis tables | 4.9 |
| Hand-over to R | `R_Analysis/R_checks/export_for_R.py` | `Shared_Data/*.parquet`, `R_check_config.json` | - |
| R checks | `R01` ... `R13`, `RL_lab_checks.R` | `Output_R/checks/*_checks.csv` | Appendix B |
| TropFishR | `R07_growth_elefan.R` | `R07_TropFishR_growth.csv`, K-scan, score surface | 4.4, Fig 4.18 |
| BLICC | `R14_blicc.R` | F/K, SPR, selectivity, sensitivity runs | 4.6, Figs 4.27-4.29 |
| R vs Python | `R99_summary.R` | `R_vs_Python_check.xlsx` | Appendix B |
| Thesis figures | `Scripts_Observers/14_thesis_figures.py` | `Thesis_figures/`, `Thesis_figure_list.xlsx` | all figures |

## 5. Files passed between steps

| File | Written by | Read by |
|---|---|---|
| Lab values in `cbop_config.py` (conversion, LWR) | typed in from L02 and L03 | all observer scripts; checked by L04b and `RL_lab_checks.R` |
| `Output_Observers/Data/*.pkl` (clean records, long lengths) | 01 | 02-13, L05, `export_for_R.py` |
| `Output_Lab/Data/L01_lab_clean.csv` | L01 | L02-L06, 14 |
| `Shared_Data/*.parquet`, `R_check_config.json` | `export_for_R.py` | every R script |
| `Output_R/tables/R07_TropFishR_growth.csv` | R07 | 11 |
| `Output_R/tables/R14_BLICC_*.csv` | R14 | 14 |
