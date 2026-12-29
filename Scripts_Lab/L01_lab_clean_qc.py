"""
L01_lab_clean_qc.py  —  Lab data: cleaning and quality control
==============================================================
Thesis: Chapter 3 section 3.6.7 (lab methods: data processing) and the
data-quality paragraph of the Chapter 4 lab section.

What it does
------------
1. Reads the lab database (lab_config.LAB_DB_PATH) and lists every column,
   marking which ones this thesis uses and which are ignored (muscle vials,
   otoliths, tissue status, stomach and picture columns).
2. Keeps yellowfin rows only ('Spp.'); other species are counted (QC).
3. Dates → year, month, calendar quarter, monsoon season; checks that Q
   matches the date and that dates fall inside Aug 2025 – May 2026.
4. Duplicate Sample_ID and duplicate rows.
5. Range checks (hard limits → value set to missing, row kept and flagged);
   CFL ≥ SFL; girth/SFL and height/SFL outliers (robust z); weight plausible
   for length (recorded ÷ weight predicted by Kaymaram et al. 2014).
6. Digit preference in SFL and CFL (whole vs half cm; last digit 0/5).
7. Daily total check: sum of TW_kg per sampling day vs 'Total KGs/Day'.
8. Sex and maturity coding; gonad weights below GONAD_W_MIN_VALID_G treated
   as not measured (excluded from GSI).
9. Missing values per column; samples per month, per season, per recorder.

Outputs (OUT_DIR = Output_Lab)
------------------------------
Data/L01_lab_clean.csv     cleaned yellowfin table used by L02–L06
Tables/L01_lab_QC.xlsx     all QC tables (sheet KEY = numbers for the summary)
Figures/L01_F01_samples_per_month.png
Figures/L01_F02_length_range.png

Run:  %run L01_lab_clean_qc.py
"""
import importlib
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import lab_config
import lab_tools
importlib.reload(lab_config)
importlib.reload(lab_tools)
cfg, T = lab_config, lab_tools

# a full run starts here: remove figures of earlier runs, so no old-style picture is left in the folder
import glob as _glob
_old = [f for pat in ("*.png", "*.pdf", "_figure_titles.csv") for f in _glob.glob(os.path.join(cfg.FIG_DIR, pat))]
for f in _old:
    try:
        os.remove(f)
    except OSError:
        print(f"could not delete {os.path.basename(f)} (open in another program?)")
print(f"old lab figures removed: {len(_old)}")

T.ensure_dirs(cfg)
print("L01 — lab cleaning and QC")
print(f"  database: {cfg.LAB_DB_PATH}")

with pd.ExcelFile(cfg.LAB_DB_PATH, engine="openpyxl") as xl:
    print(f"  sheets in workbook: {xl.sheet_names}  (using {cfg.LAB_SHEET!r})")
    raw = pd.read_excel(xl, sheet_name=cfg.LAB_SHEET)
raw = raw.dropna(how="all")
raw.columns = [str(c).strip() for c in raw.columns]
print(f"  rows read: {len(raw)}, columns: {raw.shape[1]}")

colmap = T.match_columns(raw, cfg.COLS)
missing_req = [k for k in cfg.REQUIRED if k not in colmap]
if missing_req:
    raise KeyError(f"Required columns not found: {[cfg.COLS[k] for k in missing_req]}. "
                   f"Edit COLS in lab_config.py. Columns present: {list(raw.columns)}")

# --- column inventory --------------------------------------------------------
used_actual = {v: k for k, v in colmap.items()}
inv = []
for c in raw.columns:
    n_nonmiss = int(raw[c].notna().sum())
    if c in used_actual:
        role = f"USED ({used_actual[c]})"
    elif any(p.replace(" ", "") in T.norm(c) or p in c.lower() for p in cfg.IGNORED_PATTERNS):
        role = "ignored (not part of this thesis)"
    else:
        role = "not used"
    inv.append({"Column": c, "Role": role, "Non-missing": n_nonmiss,
                "% filled": round(100 * n_nonmiss / max(len(raw), 1), 1)})
inventory = pd.DataFrame(inv)
not_found = pd.DataFrame([{"Expected column": cfg.COLS[k], "Key": k}
                          for k in cfg.COLS if k not in colmap])

# --- rename to short names ---------------------------------------------------
df = raw[[colmap[k] for k in colmap]].copy()
df.columns = list(colmap.keys())
for k in cfg.COLS:
    if k not in df.columns:
        df[k] = np.nan
df["row_in_file"] = df.index + 2   # Excel row number (header = row 1)

# --- species ------------------------------------------------------------------
sp = df["species"].astype(str).str.strip().str.upper()
is_yft = sp.isin([c.upper() for c in cfg.YFT_CODES])
species_counts = (df.assign(Species=df["species"].fillna("(blank)").astype(str).str.strip())
                  .groupby("Species").size().reset_index(name="n")
                  .sort_values("n", ascending=False))
species_counts["Kept"] = species_counts["Species"].str.upper().isin([c.upper() for c in cfg.YFT_CODES])
n_total = len(df)
df = df[is_yft].copy()
print(f"  yellowfin rows: {len(df)} of {n_total}")

# --- numeric columns ----------------------------------------------------------
# maturity stage "I" (indeterminate, Diaha et al. 2015) → 0 = immature
mat_txt = df["mat"].astype(object).map(lambda v: str(v).strip().upper() if pd.notna(v) else v)
n_indet = int(mat_txt.isin(cfg.INDETERMINATE_CODES).sum())
df.loc[mat_txt.isin(cfg.INDETERMINATE_CODES), "mat"] = 0
blank_both = df["sex"].isna() & df["mat"].isna()
n_blank_both = int(blank_both.sum())
if cfg.BLANK_SEX_STAGE_AS_INDETERMINATE:
    df.loc[blank_both, "mat"] = 0
for c in ["sfl", "cfl", "height", "girth", "tw", "day_total", "gonad_len", "gonad_w", "mat", "day_no"]:
    df[c] = pd.to_numeric(df[c], errors="coerce")

# --- dates, quarter, season ------------------------------------------------------
df["date"] = T.parse_dates(df["date"])
df["year"] = df["date"].dt.year
df["month"] = df["date"].dt.month
df["year_month"] = df["date"].dt.strftime("%Y-%m")
df["quarter_from_date"] = "Q" + df["date"].dt.quarter.astype("Int64").astype(str)
df["season"] = df["month"].map(cfg.SEASON_OF_MONTH)
q_txt = df["quarter"].astype(str).str.upper().str.replace(" ", "", regex=False)
q_txt = q_txt.where(q_txt.str.startswith("Q"), "Q" + q_txt)
df["flag_quarter_mismatch"] = df["quarter"].notna() & df["date"].notna() & (q_txt != df["quarter_from_date"])
df["flag_date_missing"] = df["date"].isna()
start, end = pd.Timestamp(cfg.SAMPLING_START), pd.Timestamp(cfg.SAMPLING_END)
df["flag_date_outside_period"] = df["date"].notna() & ((df["date"] < start) | (df["date"] > end))

# --- duplicates ------------------------------------------------------------------
sid = df["sample_id"].astype(str).str.strip().str.upper()
df["flag_dup_sample_id"] = df["sample_id"].notna() & sid.duplicated(keep="first")
meas = ["date", "sfl", "cfl", "tw", "sex"]
df["flag_dup_measurements"] = df[meas].notna().all(axis=1) & df.duplicated(subset=meas, keep="first")
dups = df[df["flag_dup_sample_id"] | sid.duplicated(keep=False) & df["sample_id"].notna()]
dups = dups[["row_in_file", "sample_id", "date", "sfl", "cfl", "tw", "sex"]].sort_values("sample_id")
n_dup = int(df["flag_dup_sample_id"].sum())
df = df[~df["flag_dup_sample_id"]].copy()          # keep the first record of each Sample_ID

# --- hard range limits ------------------------------------------------------------
range_rows = []
for c, (lo, hi) in cfg.RANGE.items():
    bad = df[c].notna() & ((df[c] < lo) | (df[c] > hi))
    range_rows.append({"Variable": cfg.COLS[c], "Limits": f"{lo}–{hi}",
                       "n present": int(df[c].notna().sum()), "n outside (set missing)": int(bad.sum())})
    df[f"flag_range_{c}"] = bad
    df.loc[bad, c] = np.nan
range_tab = pd.DataFrame(range_rows)

# --- soft checks -------------------------------------------------------------------
df["cfl_minus_sfl"] = df["cfl"] - df["sfl"]
lo, hi = cfg.CFL_MINUS_SFL
df["flag_cfl_sfl"] = df["cfl_minus_sfl"].notna() & ((df["cfl_minus_sfl"] < lo) | (df["cfl_minus_sfl"] > hi))
# pairs far from the CFL–SFL line (one of the two lengths probably mistyped)
_pair = df["sfl"].notna() & df["cfl"].notna()
df["flag_cfl_sfl_resid"] = False
if _pair.sum() >= 10:
    _f = T.ols(df.loc[_pair, "sfl"], df.loc[_pair, "cfl"])
    _z = T.robust_z(df.loc[_pair, "cfl"] - (_f["a"] + _f["b"] * df.loc[_pair, "sfl"]))
    df.loc[_pair, "flag_cfl_sfl_resid"] = np.abs(_z) > cfg.CFL_SFL_RESID_Z
df["flag_cfl_sfl"] = df["flag_cfl_sfl"] | df["flag_cfl_sfl_resid"]
df["girth_ratio"] = df["girth"] / df["sfl"]
df["height_ratio"] = df["height"] / df["sfl"]
df["flag_girth_ratio"] = np.abs(T.robust_z(df["girth_ratio"])) > cfg.ROBUST_Z_LIMIT
df["flag_height_ratio"] = np.abs(T.robust_z(df["height_ratio"])) > cfg.ROBUST_Z_LIMIT
ref = [r for r in cfg.LIT_LWR if r[0] == cfg.REF_LWR][0]
df["tw_pred_ref_kg"] = ref[1] * df["sfl"] ** ref[2]
df["weight_ratio_ref"] = df["tw"] / df["tw_pred_ref_kg"]
wlo, whi = cfg.WEIGHT_RATIO_LIMITS
df["flag_weight_for_length"] = df["weight_ratio_ref"].notna() & (
    (df["weight_ratio_ref"] < wlo) | (df["weight_ratio_ref"] > whi))

soft = pd.DataFrame([
    {"Check": f"CFL − SFL outside {lo} to {hi} cm, or far from the CFL–SFL line (robust z > {cfg.CFL_SFL_RESID_Z})",
     "n flagged": int(df["flag_cfl_sfl"].sum()),
     "n checked": int(df["cfl_minus_sfl"].notna().sum())},
    {"Check": f"Girth/SFL robust |z| > {cfg.ROBUST_Z_LIMIT}", "n flagged": int(df["flag_girth_ratio"].sum()),
     "n checked": int(df["girth_ratio"].notna().sum())},
    {"Check": f"Height/SFL robust |z| > {cfg.ROBUST_Z_LIMIT}", "n flagged": int(df["flag_height_ratio"].sum()),
     "n checked": int(df["height_ratio"].notna().sum())},
    {"Check": f"Recorded ÷ predicted weight ({cfg.REF_LWR}) outside {wlo}–{whi}",
     "n flagged": int(df["flag_weight_for_length"].sum()),
     "n checked": int(df["weight_ratio_ref"].notna().sum())},
    {"Check": "Q does not match the date", "n flagged": int(df["flag_quarter_mismatch"].sum()),
     "n checked": int((df["quarter"].notna() & df["date"].notna()).sum())},
    {"Check": f"Date outside {cfg.SAMPLING_START} to {cfg.SAMPLING_END}",
     "n flagged": int(df["flag_date_outside_period"].sum()), "n checked": int(df["date"].notna().sum())},
    {"Check": "Date missing or unreadable", "n flagged": int(df["flag_date_missing"].sum()),
     "n checked": len(df)},
    {"Check": "Same date, lengths, weight and sex as another fish (possible duplicate)",
     "n flagged": int(df["flag_dup_measurements"].sum()), "n checked": len(df)},
])
flag_cols = [c for c in df.columns if c.startswith("flag_")]
flagged_rows = df[df[flag_cols].any(axis=1)][["row_in_file", "sample_id", "date", "sfl", "cfl",
                                              "height", "girth", "tw", "weight_ratio_ref"] + flag_cols]

# --- weight ratio summary --------------------------------------------------------------
wr = df["weight_ratio_ref"].dropna()
weight_ratio_tab = pd.DataFrame([{
    "Reference LWR": cfg.REF_LWR, "n": len(wr), "median": wr.median() if len(wr) else np.nan,
    "Q1": wr.quantile(0.25) if len(wr) else np.nan, "Q3": wr.quantile(0.75) if len(wr) else np.nan,
    "min": wr.min() if len(wr) else np.nan, "max": wr.max() if len(wr) else np.nan}])

# --- digit preference -----------------------------------------------------------------
dp_sfl = T.digit_preference(df["sfl"]).rename(columns={"Value": "SFL_cm"})
dp_cfl = T.digit_preference(df["cfl"]).rename(columns={"Value": "CFL_cm"})
digit_tab = dp_sfl.merge(dp_cfl, on="Check", how="outer") if len(dp_cfl) else dp_sfl
tw_dec = (df["tw"].dropna() * 100).round().astype(int)
digit_tab_w = pd.DataFrame([
    {"Check": "TW_kg recorded to 0.01 kg (two decimals), %",
     "Value": 100 * ((tw_dec % 10) != 0).mean() if len(tw_dec) else np.nan},
    {"Check": "TW_kg whole kg, %", "Value": 100 * ((tw_dec % 100) == 0).mean() if len(tw_dec) else np.nan}])

# --- daily totals ------------------------------------------------------------------------
day_key = ["date"]
day = df.groupby(day_key, dropna=True).agg(
    day_no=("day_no", "first"), n_fish=("tw", "size"), sum_TW_kg=("tw", "sum"),
    recorded_total_kg=("day_total", lambda s: s.dropna().iloc[0] if s.notna().any() else np.nan),
    n_total_entries=("day_total", lambda s: int(s.notna().sum()))).reset_index()
day["difference_kg"] = day["sum_TW_kg"] - day["recorded_total_kg"]
day["flag_total_mismatch"] = day["difference_kg"].abs() > 0.05
day["date"] = day["date"].dt.date

# --- maturity corrections from the datasheets (lab_config.MATURITY_CORRECTIONS) -------------
corr_rows = []
sid_now = df["sample_id"].astype(object).map(lambda v: str(v).strip().upper())
for sid_c, stage_c in cfg.MATURITY_CORRECTIONS.items():
    m_c = sid_now == str(sid_c).strip().upper()
    if m_c.any():
        for i in df.index[m_c]:
            corr_rows.append({"Sample_ID": df.at[i, "sample_id"], "SFL_cm": df.at[i, "sfl"],
                              "Stage in database": df.at[i, "mat"], "Corrected stage": stage_c})
            df.at[i, "mat"] = stage_c
    else:
        corr_rows.append({"Sample_ID": sid_c, "Corrected stage": stage_c, "Note": "Sample_ID not found"})
corrections = pd.DataFrame(corr_rows) if corr_rows else pd.DataFrame([{"Note": "no corrections set"}])


# --- sex, maturity, gonads ----------------------------------------------------------------
sx = df["sex"].astype(str).str.strip().str.upper()
df["sex_code"] = sx.map(cfg.SEX_MAP)
df.loc[df["sex"].isna(), "sex_code"] = "U"
unknown_sex = sorted(set(sx[df["sex_code"].isna()]))
df["sex_code"] = df["sex_code"].fillna("U")
sex_coding = df.assign(Sex_in_file=df["sex"].fillna("(blank)").astype(str)).groupby(
    ["Sex_in_file", "sex_code"]).size().reset_index(name="n")

df["mat_label"] = df["mat"].map(cfg.MATURITY_LABELS)
df["mature"] = np.where(df["mat"].notna(), (df["mat"] >= cfg.MATURE_MIN_STAGE).astype(float), np.nan)
mat_coding = df.assign(Stage=df["mat"].map(lambda v: "(blank)" if pd.isna(v) else cfg.MATURITY_LABELS.get(int(v), str(v)))).groupby(
    ["Stage", "sex_code"]).size().unstack(fill_value=0).reset_index()
bad_stage = df["mat"].notna() & ~df["mat"].isin(list(cfg.MATURITY_LABELS))

gw_g = df["gonad_w"] * (1000 if cfg.GONAD_WEIGHT_UNIT == "kg" else 1)
gw_present = gw_g.notna()
gw_invalid = gw_present & (gw_g < cfg.GONAD_W_MIN_VALID_G)
df["gonad_w_g"] = gw_g.where(~gw_invalid)
df["flag_gonad_w_invalid"] = gw_invalid
mode_val = gw_g.dropna().mode()
gonad_tab = pd.DataFrame([
    {"Check": "Gonad weight present", "Value": int(gw_present.sum())},
    {"Check": f"Gonad weight < {cfg.GONAD_W_MIN_VALID_G} g (treated as not measured)", "Value": int(gw_invalid.sum())},
    {"Check": "Gonad weight usable for GSI", "Value": int(df["gonad_w_g"].notna().sum())},
    {"Check": "Most frequent gonad weight value (g)", "Value": float(mode_val.iloc[0]) if len(mode_val) else np.nan},
    {"Check": "Fish with that exact value", "Value": int((gw_g == mode_val.iloc[0]).sum()) if len(mode_val) else 0},
    {"Check": "Maturity stage present", "Value": int(df["mat"].notna().sum())},
    {"Check": "Maturity stage not in MATURITY_LABELS", "Value": int(bad_stage.sum())},
    {"Check": "Gonad length present", "Value": int(df["gonad_len"].notna().sum())},
])
df["gsi"] = 100 * df["gonad_w_g"] / (df["tw"] * 1000)
df["gonad_len_index"] = 100 * df["gonad_len"] / df["sfl"]

# --- re-check list: fish recorded mature (stage >= MATURE_MIN_STAGE) below 70 cm SFL -------------
# Shows the Diaha et al. (2015) criterion for the stage given, and compares the fish's GSI and gonad
# length index with IMMATURE fish (stage 0–2) of the same sex and 5-cm class. A stage-3+ fish whose
# gonad is no bigger than immature fish of its size is likely mis-staged → check photo/datasheet.
df["_cls"] = np.floor(df["sfl"] / 5) * 5
imm = df[df["mat"] < cfg.MATURE_MIN_STAGE]
ref_gsi = imm.groupby(["sex_code", "_cls"])["gsi"].quantile(0.9)
ref_gli = imm.groupby(["sex_code", "_cls"])["gonad_len_index"].quantile(0.9)
sm = df[(df["mat"] >= cfg.MATURE_MIN_STAGE) & (df["sfl"] < 70)].copy()
sm["criterion_for_stage_given"] = [cfg.STAGE_CRITERIA.get(sx, {}).get(int(st), "") if pd.notna(st) else ""
                                   for sx, st in zip(sm["sex_code"], sm["mat"])]
sm["immature_GSI_P90_same_sex_class"] = [ref_gsi.get((sx, c), np.nan) for sx, c in zip(sm["sex_code"], sm["_cls"])]
sm["immature_GLI_P90_same_sex_class"] = [ref_gli.get((sx, c), np.nan) for sx, c in zip(sm["sex_code"], sm["_cls"])]
gsi_small = sm["gsi"].notna() & sm["immature_GSI_P90_same_sex_class"].notna() & (sm["gsi"] <= sm["immature_GSI_P90_same_sex_class"])
gli_small = sm["gonad_len_index"].notna() & sm["immature_GLI_P90_same_sex_class"].notna() & (sm["gonad_len_index"] <= sm["immature_GLI_P90_same_sex_class"])
n_meas = sm["gsi"].notna().astype(int) + sm["gonad_len_index"].notna().astype(int)
n_small = gsi_small.astype(int) + gli_small.astype(int)
sm["gonad_size_check"] = np.select(
    [n_meas == 0, (n_small == n_meas) & (n_meas > 0), n_small > 0],
    ["no gonad measurements",
     "gonad no larger than immature fish of same size — likely mis-staged, check photo",
     "gonad weight and length disagree — check photo"],
    "gonad larger than immature fish — stage plausible")
small_mature = sm[["row_in_file", "sample_id", "pic", "date", "sfl", "tw", "sex", "mat", "criterion_for_stage_given",
                   "gonad_len", "gonad_len_index", "immature_GLI_P90_same_sex_class", "gonad_w_g", "gsi",
                   "immature_GSI_P90_same_sex_class", "gonad_size_check"]].sort_values("sfl")
for c in ["gonad_len_index", "immature_GLI_P90_same_sex_class", "gsi", "immature_GSI_P90_same_sex_class"]:
    small_mature[c] = small_mature[c].round(3)
df = df.drop(columns="_cls")
# Are small "mature" fish concentrated on a few days or one recorder? (staging consistency)
_d = df.assign(small=(df["sfl"] < 70), small_mature=(df["sfl"] < 70) & (df["mat"] >= cfg.MATURE_MIN_STAGE))
mature_by_day = (_d.groupby([_d["date"].dt.date, _d["recorder"].fillna("(blank)")])
                 .agg(fish=("sfl", "size"), fish_below_70cm=("small", "sum"),
                      mature_below_70cm=("small_mature", "sum")).reset_index())
mature_by_day = mature_by_day[mature_by_day["mature_below_70cm"] > 0].sort_values("mature_below_70cm", ascending=False)
mature_by_day["% of fish below 70 cm staged mature"] = (100 * mature_by_day["mature_below_70cm"] /
                                                       mature_by_day["fish_below_70cm"]).round(1)
mature_by_recorder = (_d.groupby(_d["recorder"].fillna("(blank)"))
                      .agg(fish=("sfl", "size"), fish_below_70cm=("small", "sum"),
                           mature_below_70cm=("small_mature", "sum")).reset_index())
mature_by_recorder["% staged mature below 70 cm"] = (100 * mature_by_recorder["mature_below_70cm"] /
                                                     mature_by_recorder["fish_below_70cm"]).round(2)

# --- missing values ------------------------------------------------------------------------
miss = pd.DataFrame([{"Variable": cfg.COLS.get(c, c), "n missing": int(df[c].isna().sum()),
                      "% missing": round(100 * df[c].isna().mean(), 1)}
                     for c in ["date", "quarter", "sample_id", "sfl", "cfl", "height", "girth",
                               "tw", "sex", "mat", "gonad_len", "gonad_w"]])

# --- samples per month / season / recorder -------------------------------------------------
per_month = df.groupby("year_month").agg(
    n_fish=("sfl", "size"), n_days=("date", "nunique"),
    SFL_min=("sfl", "min"), SFL_median=("sfl", "median"), SFL_max=("sfl", "max"),
    n_F=("sex_code", lambda s: int((s == "F").sum())), n_M=("sex_code", lambda s: int((s == "M").sum())),
    n_U=("sex_code", lambda s: int((s == "U").sum()))).reset_index()
per_season = df.groupby("season").agg(n_fish=("sfl", "size"), n_days=("date", "nunique"),
                                      SFL_median=("sfl", "median")).reindex(cfg.SEASON_ORDER).dropna(how="all").reset_index()
per_recorder = df.groupby(df["recorder"].fillna("(blank)")).agg(
    n_fish=("sfl", "size"), n_days=("date", "nunique"), SFL_median=("sfl", "median")).reset_index()

# --- what each analysis can use ------------------------------------------------------------
usable = pd.DataFrame([
    {"Analysis": "SFL–CFL conversion (L02)", "n fish": int((df["sfl"].notna() & df["cfl"].notna()).sum())},
    {"Analysis": "Girth vs SFL (L02)", "n fish": int((df["sfl"].notna() & df["girth"].notna()).sum())},
    {"Analysis": "Height vs SFL (L02)", "n fish": int((df["sfl"].notna() & df["height"].notna()).sum())},
    {"Analysis": "Length–weight (L03)", "n fish": int((df["sfl"].notna() & df["tw"].notna()).sum())},
    {"Analysis": "Sex ratio (L04, F or M)", "n fish": int(df["sex_code"].isin(["F", "M"]).sum())},
    {"Analysis": "Maturity stage (L04)", "n fish": int(df["mat"].notna().sum())},
    {"Analysis": "GSI (L04, valid gonad weight)", "n fish": int(df["gsi"].notna().sum())},
    {"Analysis": "Gonad length index (L04)", "n fish": int(df["gonad_len_index"].notna().sum())},
])

# --- KEY numbers for L06 ------------------------------------------------------------------
key = [
    T.key_row("Rows in lab database", n_total),
    T.key_row("Yellowfin rows", int(is_yft.sum()), "other species: " + (", ".join(
        f"{r.Species} {r.n}" for r in species_counts.itertuples() if not r.Kept) or "none")),
    T.key_row("Duplicate Sample_ID removed", n_dup),
    T.key_row("Yellowfin fish after cleaning", len(df)),
    T.key_row("Sampling period", f"{df['date'].min():%d %b %Y} – {df['date'].max():%d %b %Y}"
              if df["date"].notna().any() else "NA"),
    T.key_row("Sampling days", int(df["date"].nunique())),
    T.key_row("Months sampled", int(df["year_month"].nunique())),
    T.key_row("SFL range (cm)", f"{df['sfl'].min():.1f}–{df['sfl'].max():.1f}" if df["sfl"].notna().any() else "NA",
              "the lab relationships hold only for this range"),
    T.key_row("SFL median (cm)", round(df["sfl"].median(), 1) if df["sfl"].notna().any() else np.nan),
    T.key_row("TW range (kg)", f"{df['tw'].min():.2f}–{df['tw'].max():.2f}" if df["tw"].notna().any() else "NA"),
    T.key_row("SFL at half cm or whole cm, %", round(100 - dp_sfl.loc[dp_sfl.Check.str.startswith("Other"), "SFL_cm"].iloc[0], 1)
              if len(dp_sfl) else np.nan),
    T.key_row("Weight flagged as implausible for length", int(df["flag_weight_for_length"].sum()),
              f"ratio to {cfg.REF_LWR} outside {wlo}–{whi}"),
    T.key_row("Median recorded ÷ predicted weight (reference LWR)", round(wr.median(), 3) if len(wr) else np.nan),
    T.key_row("Daily totals not matching sum of TW_kg", int(day["flag_total_mismatch"].sum()),
              f"of {int(day['recorded_total_kg'].notna().sum())} days with a total"),
    T.key_row("Gonad weights treated as not measured", int(gw_invalid.sum()),
              f"< {cfg.GONAD_W_MIN_VALID_G} g"),
    T.key_row("Sex codes not recognised", ", ".join(unknown_sex) if unknown_sex else "none"),
    T.key_row("Maturity stages corrected from datasheets", len(cfg.MATURITY_CORRECTIONS)),
    T.key_row("Fish recorded mature below 70 cm SFL (check)", len(small_mature),
              "listed in sheet Small_mature_check"),
    T.key_row("…of which gonad no larger than immature fish of same size", int((small_mature["gonad_size_check"].str.startswith("gonad no larger")).sum()),
              "likely mis-staged; check Pic_Gonads / datasheet"),
    T.key_row("Maturity stage 'I' (indeterminate) recoded as 0 = immature", n_indet),
    T.key_row("Fish with sex AND stage blank", n_blank_both,
              "treated as immature (stage I)" if cfg.BLANK_SEX_STAGE_AS_INDETERMINATE else "left out of maturity analyses (BLANK_SEX_STAGE_AS_INDETERMINATE = False)"),
    T.key_row("Days with small (< 70 cm) fish staged mature", len(mature_by_day),
              f"top day: {mature_by_day.iloc[0]['date']} ({int(mature_by_day.iloc[0]['mature_below_70cm'])} fish)" if len(mature_by_day) else ""),
    T.key_row("CFL–SFL pairs flagged (left out of conversion)", int(df["flag_cfl_sfl"].sum()),
              "listed in Flagged_rows; check which length was mistyped"),
]
key = pd.DataFrame(key)

# --- save ------------------------------------------------------------------------------------
out_cols = ["row_in_file", "sno", "recorder", "date", "year", "month", "year_month", "quarter",
            "quarter_from_date", "season", "day_no", "sample_id", "species", "sfl", "cfl",
            "cfl_minus_sfl", "height", "girth", "girth_ratio", "height_ratio", "tw", "day_total",
            "tw_pred_ref_kg", "weight_ratio_ref", "sex", "sex_code", "mat", "mat_label", "mature",
            "gonad_len", "gonad_len_index", "gonad_w", "gonad_w_g", "gsi"] + \
           [c for c in df.columns if c.startswith("flag_")]
df[out_cols].to_csv(cfg.CLEAN_FILE, index=False)
print(f"  saved {cfg.CLEAN_FILE}  ({len(df)} yellowfin)")

T.save_excel({"KEY": key, "Columns_inventory": inventory, "Columns_not_found": not_found,
              "Species": species_counts, "Range_checks": range_tab, "Soft_checks": soft,
              "Flagged_rows": flagged_rows, "Duplicate_Sample_ID": dups,
              "Weight_vs_length": weight_ratio_tab, "Digit_pref_length": digit_tab,
              "Digit_pref_weight": digit_tab_w, "Daily_totals": day, "Sex_coding": sex_coding,
              "Maturity_coding": mat_coding, "Corrections": corrections,
              "Small_mature_check": small_mature, "Small_mature_by_day": mature_by_day,
              "Small_mature_by_recorder": mature_by_recorder, "Gonad_checks": gonad_tab, "Missing": miss,
              "Per_month": per_month, "Per_season": per_season, "Per_recorder": per_recorder,
              "Usable_n": usable},
             os.path.join(cfg.TAB_DIR, "L01_lab_QC.xlsx"))

# --- figures ---------------------------------------------------------------------------------
if len(per_month):
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.bar(per_month["year_month"], per_month["n_F"], label="Female", color="#e07b7b")
    ax.bar(per_month["year_month"], per_month["n_M"], bottom=per_month["n_F"], label="Male", color="#7fa7d9")
    ax.bar(per_month["year_month"], per_month["n_U"], bottom=per_month["n_F"] + per_month["n_M"],
           label="Sex not determined", color="#bfbfbf")
    ax.set_ylabel("Yellowfin sampled")
    ax.set_ylim(0, 1.1 * (per_month["n_F"] + per_month["n_M"] + per_month["n_U"]).max())   # room above the tallest bar
    ax.set_xlabel("Month")
    ax.set_title("Lab samples per month, by sex")
    ax.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1))
    plt.setp(ax.get_xticklabels(), rotation=45, ha="right")
    fig.tight_layout()
    fig.savefig(os.path.join(cfg.FIG_DIR, "L01_F01_samples_per_month.png"), dpi=300)
    plt.close(fig)

if df["sfl"].notna().any():
    fig, ax = plt.subplots(figsize=(8, 4))
    months = list(per_month["year_month"])
    data = [df.loc[df["year_month"] == m, "sfl"].dropna().values for m in months]
    ax.boxplot(data, showfliers=True)
    ax.set_xticks(range(1, len(months) + 1))
    ax.set_xticklabels(months, rotation=45, ha="right")
    ax.set_ylabel("Straight fork length (cm)")
    ax.set_title("Length range of lab fish by month (targeted small fish — not a length frequency)")
    fig.tight_layout()
    fig.savefig(os.path.join(cfg.FIG_DIR, "L01_F02_length_range.png"), dpi=300)
    plt.close(fig)

print(key.to_string(index=False))
print("L01 done.")
