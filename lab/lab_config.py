"""
lab_config.py  —  L00: settings for the laboratory analysis (Thesis section 3.6.7)
==================================================================================

Yellowfin tuna (Thunnus albacares) sampled at Karachi Fish Harbour,
3 September 2025 – 20 May 2026 (96 sampling days).  This is a SEPARATE analysis from the crew-based
observer data (scripts 00–12, cbop_config.py).

Rules built into every lab script
---------------------------------
* Sampling targeted the SMALLEST landed size classes, so the lab data are
  NEVER used for length frequency, size composition, catch curves or
  exploitation.  They are used ONLY for relationships between measurements
  of the same fish (SFL–CFL, girth/height, length–weight, condition,
  sex ratio, maturity, GSI).
* Only yellowfin rows are kept (column 'Spp.'); other species are counted (QC).
* Muscle vials, otoliths, tissue status, stomach and picture columns are ignored.

Definitions confirmed by the user (24 Nov 2026)
-----------------------------------------------
* SFL_cm = straight fork length (cm, tip of snout to fork, straight line)
* CFL_cm = curved fork length (cm, measured over the body curve)
* Q      = calendar quarter of the year (Q1 Jan–Mar ... Q4 Oct–Dec)
* Sex and maturity stage = macroscopic examination of the gonads

Edit the settings below if anything differs.  Every script reloads this file
(importlib.reload) so changes take effect without restarting Jupyter.
"""
import os

# ---------------------------------------------------------------------------
# 1. Paths
# ---------------------------------------------------------------------------
LAB_DB_PATH = r"G:\CKMR\Database\YFT_Bio_Database_final.xlsx"
LAB_SHEET = 0            # 0 = first sheet; or the sheet name, e.g. "Sheet1"

OUT_DIR = r"G:\Research_Projects\Mphil\output_lab"

# Observer outputs (Part 1) — only used by L05 (length–weight cross-check)
OBS_OUTPUT_DIR = r"G:\Research_Projects\Mphil\Output"
# Record-level observer data with TN_Count, TW_kg, Length_1_cm..Length_3_cm.
# Default = the cleaned yellowfin record table written by observer script 01
# (cbop_config.CLEAN_RECORDS).  If this file is missing, L05 searches OBS_OUTPUT_DIR.
OBSERVER_DATA_FILE = r"G:\Research_Projects\Mphil\Output\data\cbop_yft_records_clean.pkl"
OBSERVER_SHEET = 0

# Environment variables override the paths (used only for testing)
LAB_DB_PATH = os.environ.get("LAB_DB_PATH", LAB_DB_PATH)
OUT_DIR = os.environ.get("LAB_OUT_DIR", OUT_DIR)
OBS_OUTPUT_DIR = os.environ.get("OBS_OUTPUT_DIR", OBS_OUTPUT_DIR)
OBSERVER_DATA_FILE = os.environ.get("OBSERVER_DATA_FILE", OBSERVER_DATA_FILE)

# Output folders (created automatically):
#   output_lab\Tables   all Excel tables (L01–L05 workbooks, Lab_summary, Lab_thesis_tables)
#   output_lab\Figures  all graphs (PNG, 300 dpi)
#   output_lab\Data     cleaned data used between scripts (L01_lab_clean.csv, condition per fish)
TAB_DIR = os.path.join(OUT_DIR, "Tables")
FIG_DIR = os.path.join(OUT_DIR, "Figures")
DATA_DIR = os.path.join(OUT_DIR, "Data")
CLEAN_FILE = os.path.join(DATA_DIR, "L01_lab_clean.csv")   # written by L01, read by L02–L06

# ---------------------------------------------------------------------------
# 2. Columns used (left = name used in the scripts, right = header in Excel).
#    Headers are matched ignoring case, spaces and punctuation, so small
#    differences (e.g. 'Gonad Length (cm)' vs 'Gonad_Length_cm') still match.
# ---------------------------------------------------------------------------
COLS = {
    "sno":         "S.no",
    "recorder":    "Recorder",
    "date":        "Date",
    "quarter":     "Q",
    "day_no":      "Day no",
    "sample_id":   "Sample_ID",
    "species":     "Spp.",
    "sfl":         "SFL_cm",
    "cfl":         "CFL_cm",
    "height":      "Height_cm",
    "girth":       "Girth_cm",
    "tw":          "TW_kg",
    "day_total":   "Total KGs/Day",
    "sex":         "Sex",
    "mat":         "Maturity_Stage",
    "gonad_len":   "Gonad Length (cm)",
    "gonad_w":     "Gonad_Weight_g",
    "pic":         "Pic_Gonads",          # optional: photo ID, listed in Small_mature_check
}
REQUIRED = ["species", "sfl", "tw", "date"]       # scripts stop if these are missing

# Columns deliberately NOT used in this thesis (listed so L01 can report them)
IGNORED_PATTERNS = ["muscle_vial", "otolith", "status of tissue",
                    "stomach", "difference (stomach", "comments"]

# ---------------------------------------------------------------------------
# 3. Species, sex and maturity coding
# ---------------------------------------------------------------------------
YFT_CODES = ["YFT", "YELLOWFIN", "YELLOWFIN TUNA", "THUNNUS ALBACARES", "T. ALBACARES"]

SEX_MAP = {"M": "M", "MALE": "M", "F": "F", "FEMALE": "F",
           "I": "U", "IMM": "U", "IMMATURE": "U", "U": "U", "UNSEXED": "U",
           "UNDETERMINED": "U", "UNKNOWN": "U", "ND": "U", "?": "U"}

# Macroscopic maturity scale used in the lab: Diaha et al. (2015), Collect. Vol. Sci. Pap.
# ICCAT 71(1): 489–509 (Table E.1 / Figures E.1–E.2 of the lab staging guide).
# Stage "I" (indeterminate: gonads ribbon-like, sex not determinable) is coded 0 and counted
# as immature.
MATURITY_LABELS = {0: "I Indeterminate", 1: "1 Immature", 2: "2 Early maturing / developing",
                   3: "3 Late maturing / maturing", 4: "4 Ripe", 5: "5 Spawned / spent"}
# Criteria (shown in L01 sheet Small_mature_check to help re-check doubtful stages)
STAGE_CRITERIA = {
    "F": {0: "Gonads small, ribbon-like; sex not determinable",
          1: "Gonads elongated, slender; sex determinable",
          2: "Gonads enlarged; individual ova NOT visible to the naked eye",
          3: "Gonads enlarged; individual ova VISIBLE to the naked eye",
          4: "Ovary greatly enlarged; ova translucent (hydrated), loose in lumen",
          5: "Recently spawned / post-spawning; mature ova remnants (~1 mm) in resorption"},
    "M": {0: "Gonads small, ribbon-like; sex not determinable",
          1: "Testes extremely thin, flattened, ribbon-like",
          2: "Testes enlarged, triangular in cross-section; NO milt in central canal",
          3: "Milt flows freely if testes pinched or pressed",
          4: "Testes large; milt flows freely",
          5: "Testes flabby, bloodshot, dull red; little or no milt"}}
INDETERMINATE_CODES = ["I", "IND", "INDETERMINATE", "0"]
# Fish with BOTH sex and maturity stage blank (18 in the database). False = left out of maturity
# analyses (not examined). True = treated as stage I (indeterminate) = immature. Set True only if the
# blanks mean "gonads too small to sex" on the datasheets.
BLANK_SEX_STAGE_AS_INDETERMINATE = False
MATURE_MIN_STAGE = 3          # stage >= 3 = mature (confirmed by user): female ova visible / male milt flows

# Corrections to maturity stage after checking the datasheets: {"Sample_ID": correct stage}.
# The database is not changed; L01 applies these and lists them (sheet Corrections).
# Example: MATURITY_CORRECTIONS = {"YFT1234": 1}
MATURITY_CORRECTIONS = {}

# ---------------------------------------------------------------------------
# 4. Seasons (same definitions as the observer analysis, section 3.5)
# ---------------------------------------------------------------------------
SEASON_OF_MONTH = {12: "NE monsoon", 1: "NE monsoon", 2: "NE monsoon",
                   3: "Spring inter-monsoon", 4: "Spring inter-monsoon", 5: "Spring inter-monsoon",
                   6: "SW monsoon", 7: "SW monsoon", 8: "SW monsoon", 9: "SW monsoon",
                   10: "Autumn inter-monsoon", 11: "Autumn inter-monsoon"}
SEASON_ORDER = ["SW monsoon", "Autumn inter-monsoon", "NE monsoon", "Spring inter-monsoon"]
SAMPLING_START = "2025-08-01"
SAMPLING_END = "2026-05-31"

# ---------------------------------------------------------------------------
# 5. Quality-control limits
#    'Hard' limits: value set to missing for analysis (row kept, flagged).
#    'Soft' checks: row flagged only; the LWR outlier rule deals with it.
# ---------------------------------------------------------------------------
RANGE = {"sfl": (20, 200), "cfl": (20, 210), "height": (3, 80),
         "girth": (10, 200), "tw": (0.1, 250), "gonad_len": (0.5, 80)}
CFL_MINUS_SFL = (-0.5, 15.0)     # CFL should be >= SFL; outside → flag
CFL_SFL_RESID_Z = 4.0            # also flag pairs far from the CFL–SFL line (robust z of residual > 4),
                                 # e.g. SFL 52.5 / CFL 65.5. Flagged pairs are left out of the conversion.
ROBUST_Z_LIMIT = 4.0             # girth/SFL, height/SFL ratio outliers (median/MAD) → soft flag
WEIGHT_RATIO_LIMITS = (0.6, 1.6) # recorded / published-LWR weight outside → soft flag

# Gonad weight: values below this (in grams) are treated as NOT MEASURED
# (below balance resolution or placeholder) and excluded from GSI.
GONAD_WEIGHT_UNIT = "g"          # "g" or "kg" (set "kg" if the column was entered in kg)
GONAD_W_MIN_VALID_G = 0.05

# ---------------------------------------------------------------------------
# 6. Statistics
# ---------------------------------------------------------------------------
ALPHA = 0.05
OUTLIER_STUDENT_RESID = 3.0      # LWR: |externally studentised residual| > 3 removed
MIN_N_GROUP = 10                 # minimum fish for a sub-group fit or test
LENGTH_CLASS_CM = 5              # length classes for sex ratio / maturity tables
MIN_MATURE_FOR_L50 = 10          # L50 only fitted if >= this many mature AND immature fish
N_BOOT = 1000
RANDOM_SEED = 42

LENGTH_FOR_LWR = "sfl"           # straight fork length = the length used in published LWRs

# ---------------------------------------------------------------------------
# 7. Published relationships and observer results (verified, see analysis brief)
#    W in kg, L = fork length in cm
# ---------------------------------------------------------------------------
LIT_LWR = [
    # name, a (kg), b, region, length range (cm) or None
    ("Kaymaram et al. (2014)", 0.000034, 2.838, "Oman Sea", (37, 172)),
    ("Rohit et al. (2012)", 0.000017077, 2.976, "East coast India", None),   # a 0.017077 g
    ("Ghofar et al. (2021)", 0.000052, 2.78, "Indian Ocean FMA 573", None),
]
LIT_B_ONLY = [("Kaymaram, Emadi and Kiabi (2000)", 3.083, "Oman Sea")]
REF_LWR = "Kaymaram et al. (2014)"   # used for QC weight check and as the main comparison

# Observer LWR from recorded weights (observer script 08, table W02; unchanged by the curved-length update
# because it is fitted on the lengths as recorded). Observer weight RATIOS are not stored here: L05 recomputes
# them, and observer table W05f reproduces the L05 numbers with the same record rules.
OBS_RESULTS = {"b_single": 2.27, "b_single_ci": (2.14, 2.39), "r2_single": 0.61,
               "b_fully_measured": 2.44, "b_theil_sen": 2.09}

# Observer data (used by L05)
OBS_COLS = {"tn": "TN_Count", "tw": "TW_kg",
            "len": ["Length_1_cm", "Length_2_cm", "Length_3_cm"],
            "species": ["Species", "Local_Name", "Fish_Name"], "date": "Fishing_Date"}
# Yellowfin filter for a raw observer file (same names as cbop_config). Not applied to
# script 01's cleaned yellowfin table (file name contains 'yft_records_clean').
OBS_YFT_PATTERNS = ["yellowfin", "yellow fin", "albacares", "zardag", "zardum", "gaydar", "gooshi"]
OBS_PERIOD = ("2012-08-01", "2018-05-31")
OBS_LEN_RANGE = (20, 200)
OBS_TN_CLASSES = [(1, 1, "1"), (2, 3, "2-3"), (4, 10, "4-10"), (11, 10**9, ">10")]

# Maturity reference values (Zudaire et al. 2013, females, histology)
LIT_L50 = [("Zudaire et al. (2013), cortical alveolar", 75.0),
           ("Zudaire et al. (2013), vitellogenic", 102.0)]

REFERENCES = """
Froese, R. (2006). Cube law, condition factor and weight–length relationships: history,
  meta-analysis and recommendations. Journal of Applied Ichthyology, 22(4), 241–253.
  https://doi.org/10.1111/j.1439-0426.2006.00805.x
Le Cren, E. D. (1951). The length-weight relationship and seasonal cycle in gonad weight and
  condition in the perch (Perca fluviatilis). Journal of Animal Ecology, 20(2), 201–219.
Diaha, N. C., Zudaire, I., Chassot, E., Dewals, P., Irié, Y. D., Barrigah, B. D., Gbeazere, D. A., Kouadio, D.,
  Pecoraro, C., Amandè, M. J. and Bodin, N. (2015). Present and future of reproductive biology studies of
  yellowfin tuna (Thunnus albacares) in the eastern Atlantic Ocean. Collect. Vol. Sci. Pap. ICCAT, 71(1), 489–509.
Zudaire, I., Murua, H., Grande, M. and Bodin, N. (2013). Reproductive potential of yellowfin
  tuna (Thunnus albacares) in the western Indian Ocean. Fishery Bulletin, 111(3), 252–264.
  https://doi.org/10.7755/FB.111.3.4
Kaymaram, F., Hosseini, S. A. and Darvishi, M. (2014). Turkish Journal of Fisheries and
  Aquatic Sciences, 14, 101–111. https://doi.org/10.4194/1303-2712-v14_1_12
"""
