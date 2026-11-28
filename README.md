# Yellowfin tuna length frequency: Pakistan tuna gillnet fishery

Analysis scripts for the MPhil thesis (Marine Sciences, University of Karachi):
*Length Frequency of the Yellowfin Tuna: Assessment of Third-Party Observations on Gillnet Tuna Fisheries of Pakistan*.

**Examiners and readers:** start with [`ANALYSIS_GUIDE.md`](ANALYSIS_GUIDE.md). It explains the flow of the whole analysis, what each script does, which methods it uses, and where each result appears in the thesis.

Two separate analyses, both in Python:

| Folder | Data | What it does |
|---|---|---|
| `observer/` | Crew-based observer programme, tuna gillnet vessels, Aug 2012 – May 2018 | Data quality, coverage, length frequency, temporal and spatial variation, maps, growth (ELEFAN, in Python), length–weight check, catch curve mortality, Froese indicators, comparison with published studies |
| `lab/` | Laboratory sampling at Karachi Fish Harbour, Sep 2025 – May 2026 | Straight vs curved fork length, girth and height, length–weight relationship, condition, sex ratio, maturity, GSI, comparison with observer weights |

The laboratory sampling targeted the smallest landed fish, so lab data are used only for relationships measured on the same fish, never for length frequency.

**The data are not included.** They belong to WWF-Pakistan and are used with permission. The scripts need the original Excel files, which are not distributed here.

## Requirements
Python 3.10 or later. Install the packages with:
```
pip install -r requirements.txt
```
`geopandas` is needed only for the maps and maritime zones (observer scripts 00, 01, 06). Without it, the scripts still run and skip the map layers.

## Setup
1. **Paths.** Set them at the top of `observer/cbop_config.py` and `lab/lab_config.py`, or use environment variables:

   | Variable | Meaning |
   |---|---|
   | `CBOP_DB` | observer database (.xlsx) |
   | `CBOP_OUT` | observer output folder |
   | `CBOP_LAYERS` | folder with Marine Regions shapefiles |
   | `CBOP_VESSELS` | vessel list file (default `observer/vessel_list.txt`) |
   | `LAB_DB_PATH` | laboratory database (.xlsx) |
   | `LAB_OUT_DIR` | laboratory output folder |
   | `OBSERVER_DATA_FILE` | cleaned observer records written by observer script 01 (used by lab script L05) |

2. **Vessel list.** Create `observer/vessel_list.txt` with one vessel registration number per line (see `observer/vessel_list_example.txt`). This file is git-ignored and is not published.

## Run order
Observer (from `observer/`): `00` → `12` in order; see `observer/README.md`.
Laboratory (from `lab/`): `L01` → `L06`; L05 needs the output of observer script 01. See `lab/README.md`.

In Jupyter (VS Code), for example:
```
%cd observer
%run 01_clean_and_quality_check.py
```

## Methods in brief
- Observer fork lengths are curved fork length (tape over the body) and are analysed as recorded. Published straight-length values are converted with the lab equation SFL = 0.781 + 0.9326·CFL.
- Growth: ELEFAN implemented in Python (`observer/elefan_py.py`, after Pauly and David 1981 and TropFishR), with differential-evolution search, bootstrap and jackknife. Treated as exploratory, because K is not identifiable from these length frequencies.
- Mortality and the Froese (2004) indicators use published Oman Sea growth (Kaymaram, Hosseini and Darvishi 2014), with Hashemi et al. (2020) and ELEFAN as sensitivity runs.
- Statistics: SciPy and NumPy (no R, no statsmodels); α = 0.05.

## Citation
If you use these scripts, please cite the thesis (details to be added after submission).
