"""
export_for_R.py  -  hand the cleaned observer data and the analysis settings from Python to R

Run this ONCE (in PowerShell or a Python notebook, kernel "Python (YFT_envi)") after the Python observer
pipeline (scripts 00-13) has finished, and again whenever you rerun script 01.

What it does
  1. Reads the cleaned observer files written by script 01 (pickle files R cannot open):
         Output_Observers/data/cbop_yft_records_clean.pkl   (one row per catch record)
         Output_Observers/data/cbop_yft_lengths_long.pkl    (one row per measured fish)
     and writes them as Parquet files that R reads with the arrow package:
         Shared_Data/cbop_yft_records_clean.parquet
         Shared_Data/cbop_yft_lengths_long.parquet
     and the all-species records (cbop_all_species_records_clean.pkl -> .parquet: effort for scripts 02 and 12).
  2. Writes Shared_Data/R_check_config.json with every setting the R checks need, read from cbop_config.py
     and lab_config.py (L50, growth curves, M-at-age, class width, weighting ...). The R scripts therefore use
     exactly the same settings as Python, and nothing is typed twice.

Nothing in the Python outputs is changed. The Parquet files contain vessel registration numbers (private:
do not upload Shared_Data).

PowerShell (YFT_envi active):
    Set-Location 'G:\\Research_Projects\\Mphil\\R_Analysis\\R_checks'
    python export_for_R.py
"""
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT = Path(os.environ.get("MPHIL_ROOT", r"G:\Research_Projects\Mphil"))
OBS_SCRIPTS = PROJECT / "Scripts_Observers"
LAB_SCRIPTS = PROJECT / "Scripts_Lab"
SHARED = PROJECT / "Shared_Data"
SHARED.mkdir(parents=True, exist_ok=True)

try:
    import pyarrow  # noqa: F401
except ImportError:
    sys.exit("pyarrow is not installed in this Python environment. Activate YFT_envi and run again.")

# ------------------------------------------------------------------ settings from the Python configuration
sys.path.insert(0, str(OBS_SCRIPTS))
cwd_ = os.getcwd()
os.chdir(OBS_SCRIPTS)          # cbop_config.py finds vessel_list.txt and fig_style.py next to itself
try:
    import cbop_config as C
finally:
    os.chdir(cwd_)

Linf_main, K_main, growth_src = C.get_growth()
cfg = {
    "created": pd.Timestamp.now().strftime("%Y-%m-%d %H:%M"),
    "python_version": sys.version.split()[0],
    "pandas_version": pd.__version__,
    "OUT_DIR": str(C.OUT_DIR),
    "MARINE_REGIONS_DIR": str(C.MARINE_REGIONS_DIR), "LAND_SHP": C.LAND_SHP, "SKIP_LAYERS": C.SKIP_LAYERS,
    # lengths: everything is straight fork length (FL); the recorded curved length is converted once in script 01
    "OBS_LENGTH_TYPE": getattr(C, "OBS_LENGTH_TYPE", "CFL"),
    "BIN_WIDTH": C.BIN_WIDTH, "BIN_LABEL": C.BIN_LABEL, "REC_CLASS_CM": C.REC_CLASS_CM,
    "CLASS_ORIGIN": C.CLASS_ORIGIN,
    "ALPHA": C.ALPHA,
    "FL_MIN": C.FL_MIN, "FL_MAX": C.FL_MAX, "FL_MAX_ANALYSIS": C.FL_MAX_ANALYSIS, "FL_FLAG_MAX": C.FL_FLAG_MAX,
    "FL_MIN_RECORDED": C.FL_MIN_RECORDED, "FL_MAX_RECORDED": C.FL_MAX_RECORDED,
    "LENGTH_FILTER": C.LENGTH_FILTER, "IOTC_YFT_SFL_MIN": C.IOTC_YFT_SFL_MIN, "IOTC_YFT_SFL_MAX": C.IOTC_YFT_SFL_MAX,
    "IOTC_YFT_CLASS": C.IOTC_YFT_CLASS,
    "WCHK_MIN_SFL": C.WCHK_MIN_SFL, "WCHK_HEAVIER_THAN_RECORD": C.WCHK_HEAVIER_THAN_RECORD,
    "WCHK_UNREPRESENTATIVE": C.WCHK_UNREPRESENTATIVE,
    "SFL_FROM_CFL": list(C.SFL_FROM_CFL),
    "LAB_CONV_RANGE_CFL": list(C.LAB_CONV_RANGE_CFL), "LAB_CONV_RANGE_FL": list(C.LAB_CONV_RANGE_FL),
    "L50": C.L50, "L50_SENS": C.L50_SENS, "L50_LABEL": C.L50_LABEL, "L50_SENS_LABEL": C.L50_SENS_LABEL, "L50_SFL": C.L50_SFL, "L50_SENS_SFL": C.L50_SENS_SFL,
    "WEIGHTING_MAIN": C.WEIGHTING_MAIN, "RAISE_UNIT": C.RAISE_UNIT, "RAISE_CAP_PCTL": C.RAISE_CAP_PCTL,
    "STRATUM_CELL_DEG": C.STRATUM_CELL_DEG,
    "SEASON_ORDER": C.SEASON_ORDER, "ZONE_ORDER": C.ZONE_ORDER,
    "LINF_FIXED": C.LINF_FIXED,
    "GROWTH_MAIN": {"Linf": float(Linf_main), "K": float(K_main), "source": growth_src},       # Linf in cm FL
    "PUBLISHED_GROWTH_MAIN": C.PUBLISHED_GROWTH_MAIN,
    "LIT_GROWTH": [{"name": k, "Linf": float(v[0]), "K": float(v[1])} for k, v in C.LIT_GROWTH.items()],   # FL
    "AGE_GROWTH_SFL": [{"name": k, "Linf_sfl": float(v[0]), "K": float(v[1]), "t0": v[2]}
                       for k, v in C.AGE_GROWTH_SFL.items()],
    "AGE_GROWTH_MAIN": C.AGE_GROWTH_MAIN, "AGE_PLUS": C.AGE_PLUS,
    "M_MAIN": C.M_MAIN,
    "M_AT_AGE_IOTC2024": {"age": [float(a) for a in C.M_AT_AGE_IOTC2024],
                          "M": [float(m) for m in C.M_AT_AGE_IOTC2024.values()]},
    "M_COMPOSITE_IOTC2024": C.M_COMPOSITE_IOTC2024,
    "HAMPTON_M_YFT": [{"lo": lo, "hi": hi, "M": m} for (lo, hi), m in C.HAMPTON_M_YFT.items()],
    "LAB_LWR_CFL": {"a_kg": C.LAB_LWR_CFL["a_kg"], "b": C.LAB_LWR_CFL["b"], "range_cm": list(C.LAB_LWR_CFL["range_cm"])},
    "LAB_LWR_SFL": {"a_kg": C.LAB_LWR_SFL["a_kg"], "b": C.LAB_LWR_SFL["b"], "range_cm": list(C.LAB_LWR_SFL["range_cm"])},
    "LWR_MAIN": {"a_kg": C.LWR_MAIN["a_kg"], "b": C.LWR_MAIN["b"], "range_cm": list(C.LWR_MAIN["range_cm"]),
                 "source": C.LWR_MAIN["source"]},
    "CALC_LWR": {"a_kg": C.CALC_LWR["a_kg"], "b": C.CALC_LWR["b"], "range_cm": list(C.CALC_LWR["range_cm"]),
                 "source": C.CALC_LWR["source"]},
    "KAYMARAM_LWR_SFL": {"a_kg": C.KAYMARAM_LWR_SFL["a_kg"], "b": C.KAYMARAM_LWR_SFL["b"]},
    "IOTC_LWR_SFL": {"a_kg": C.IOTC_LWR_SFL["a_kg"], "b": C.IOTC_LWR_SFL["b"]},
    "LINF_FIXED_SFL": C.LINF_FIXED_SFL,
    "GRID_DEG": C.GRID_DEG, "START_DATE": C.START_DATE, "END_DATE": C.END_DATE,
    "SIZE_EDGES": [float(v) for v in C.SIZE_EDGES], "SIZE_NAMES": list(C.SIZE_NAMES),
    # for the R figures and maps
    "FIG_DIR": str(C.FIG_DIR), "MAP_DIR": str(C.MAP_DIR), "TAB_DIR": str(C.TAB_DIR),
    "LAYER_BBOX": list(C.LAYER_BBOX), "PAK_PATTERN": C.PAK_PATTERN,
    "PORTS": [{"name": k, "lat": v[0], "lon": v[1]} for k, v in C.PORTS.items()],
    "ZONE_COL": C.ZONE_COL, "SIZE_COL": list(C.SIZE_COL), "WEIGHT_COL": C.WEIGHT_COL,
    "C_JUV": C.C_JUV, "C_MAT": C.C_MAT, "C_BAR": C.C_BAR, "C_ACCENT": C.C_ACCENT,
    "MAP_FL_LIMITS": list(getattr(C, "MAP_FL_LIMITS", (50, 140))),
    "WEIGHT_LABEL": C.WEIGHT_LABEL, "OTHER_LABEL": C.OTHER_LABEL,
}

# Laboratory settings (optional: the lab checks are skipped in R if this fails)
try:
    sys.path.insert(0, str(LAB_SCRIPTS))
    import lab_config as LC
    cfg["LAB"] = {"CLEAN_FILE": str(LC.CLEAN_FILE), "TAB_DIR": str(LC.TAB_DIR), "FIG_DIR": str(LC.FIG_DIR),
                  "MATURE_MIN_STAGE": LC.MATURE_MIN_STAGE,
                  "LIT_LWR": [{"name": t[0], "a_kg": float(t[1]), "b": float(t[2]), "region": t[3],
                               "L_min": (t[4][0] if t[4] else None), "L_max": (t[4][1] if t[4] else None)}
                              for t in LC.LIT_LWR],
                  "OUTLIER_STUDENT_RESID": LC.OUTLIER_STUDENT_RESID, "MIN_MATURE_FOR_L50": LC.MIN_MATURE_FOR_L50,
                  "LENGTH_FOR_LWR": LC.LENGTH_FOR_LWR, "N_BOOT": LC.N_BOOT}
except Exception as e:                       # noqa: BLE001
    print(f"NOTE: lab_config.py could not be read ({e}); the R lab checks will use their defaults.")

(SHARED / "R_check_config.json").write_text(json.dumps(cfg, indent=2, default=str), encoding="utf-8")
print("saved", SHARED / "R_check_config.json")


# ------------------------------------------------------------------ data: pickle -> Parquet
def _missing(v):
    try:
        return bool(pd.isna(v))
    except (TypeError, ValueError):
        return False


def to_arrow_friendly(df):
    """Dates as 'YYYY-MM-DD' text (no time-zone surprises in R); mixed text columns as text; missing stays missing."""
    out = df.copy()
    for c in out.columns:
        s = out[c]
        if pd.api.types.is_datetime64_any_dtype(s):
            out[c] = s.dt.strftime("%Y-%m-%d").where(s.notna(), None)
        elif isinstance(s.dtype, pd.CategoricalDtype) or s.dtype == object or pd.api.types.is_string_dtype(s):
            # text: missing values (None, NaN, pd.NA) stay missing; never written as the text "<NA>" or "nan"
            out[c] = pd.Series([None if _missing(v) else str(v) for v in s.astype(object)], index=s.index, dtype=object)
        elif pd.api.types.is_bool_dtype(s):
            out[c] = s.astype("boolean")      # True / False, missing stays missing (R reads TRUE / FALSE / NA)
    return out


for name in ["cbop_yft_records_clean", "cbop_yft_lengths_long", "cbop_all_species_records_clean"]:
    src = C.DAT_DIR / f"{name}.pkl"
    if not src.exists():
        sys.exit(f"{src} not found - run observer script 01 first.")
    d = pd.read_pickle(src)
    if name == "cbop_yft_lengths_long" and ("w_catch" not in d or "CFL_recorded_cm" not in d):
        sys.exit("The cleaned lengths are from an older script 01 (no w_catch or CFL_recorded_cm column) - "
                 "rerun observer script 01 (5 Dec 2026 version) first.")
    if name == "cbop_yft_records_clean" and ("FL_1_cm" not in d or "TW_calc_kg" not in d):
        sys.exit("The cleaned records are from an older script 01 (no FL_1_cm or TW_calc_kg column) - rerun script 01 first.")
    dst = SHARED / f"{name}.parquet"
    to_arrow_friendly(d).to_parquet(dst, engine="pyarrow", index=False)
    back = pd.read_parquet(dst)
    assert len(back) == len(d), f"{name}: row count changed on export"
    print(f"saved {dst}  ({len(d):,} rows, {d.shape[1]} columns)")

print("\nDone. Now run the R checks (run_R_checks.ipynb, kernel 'R (YFT_envi)').")

