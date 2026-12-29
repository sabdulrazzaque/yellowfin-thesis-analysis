"""
cbop_config.py  -  shared settings and helper functions for Chapter 4 (observer data)
MPhil thesis: Yellowfin tuna length frequency, Pakistan tuna gillnet crew-based observer data

Keep this file in the SAME folder as scripts 00-13 and elefan_py.py.
Every item marked [CONFIRM] must match Chapter 3 before final runs.
"""
import os
from pathlib import Path
import numpy as np
import pandas as pd

# ----------------------------------------------------------------------------
# 1. PATHS
# ----------------------------------------------------------------------------
DB_PATH = Path(os.environ.get(
    "CBOP_DB",
    r"G:\Research_Projects\Blue_Corridors\Main_database_CBOP\Main_Database_Tuna_Fisheries_CBOP_89_2012_2019.xlsx"))
SHEET_NAME = 0            # first sheet; change to the sheet name if the data are not on the first sheet
OUT_DIR = Path(os.environ.get("CBOP_OUT", r"G:\Research_Projects\Mphil\Output_Observers"))
R_OUT_DIR = Path(os.environ.get("CBOP_R_OUT", str(OUT_DIR.parent / "Output_R")))   # written by the R scripts

# Map layers: every .shp in this folder (and sub-folders) is read, cut to the map area and drawn.
# Needs geopandas:  pip install geopandas
# Layers are recognised from the file name (Marine Regions naming); see MAP_LAYER_RULES below.
# Script 01 prints the files found and how each was recognised.
MARINE_REGIONS_DIR = os.environ.get("CBOP_LAYERS", r"G:\Research_Projects\Blue_Corridors\Reference_Data\Geo_Marine_Regions")
EEZ_COUNTRY = "Pakistan"          # zone layers are cut to features whose attributes mention this
SKIP_LAYERS = ["ecs_v01", "ecs_boundaries_v01"]   # older duplicates of ecs_v02 / ecs_boundaries_v02; file names without .shp
# Marine Regions has no land layer. For a coastline / land fill and the "position on land" check,
# point this to a land or Pakistan boundary shapefile (e.g. Natural Earth ne_10m_land.shp).
# Free download: https://www.naturalearthdata.com/downloads/10m-physical-vectors/ (Land, 10m) -> unzip, then e.g.
# LAND_SHP = r"G:\Research_Projects\Blue_Corridors\Reference_Data\ne_10m_land\ne_10m_land.shp"
LAND_SHP = os.environ.get("CBOP_LAND") or None
MAP_FL_LIMITS = (45, 130)        # same colour scale (cm FL) on every mean-length map, so maps can be compared
MAP_POS_QUANTILE = 0.0           # map area from all positions (0.005 would use the 0.5-99.5% range instead)
MAP_EXTENT = ((60.0, 70.0), (17.0, 26.0))   # (lon, lat) limits used by EVERY map, so all maps show the same area;
                                            # None = from the positions and Pakistan's zones (old behaviour)
# Trips: the database Trip_Number is a code (month, year, sequence) that is reused by different vessels, and some
# vessels kept one number over several months. A trip is therefore vessel + Trip_Number, split where two fishing
# days of that vessel are more than TRIP_SPLIT_GAP_DAYS apart (a return to port; the June-July closure always splits).
TRIP_SPLIT_GAP_DAYS = 15
LF_PLOT_XMAX = 180     # length-frequency plots end here (cm FL): the few larger fish (< 0.2%) would only stretch the axis

TAB_DIR = OUT_DIR / "tables"
FIG_DIR = OUT_DIR / "figures"
MAP_DIR = OUT_DIR / "maps"
DAT_DIR = OUT_DIR / "data"
for d in (TAB_DIR, FIG_DIR, MAP_DIR, DAT_DIR):
    d.mkdir(parents=True, exist_ok=True)

CLEAN_RECORDS = DAT_DIR / "cbop_yft_records_clean.pkl"   # one row per catch record
CLEAN_LENGTHS = DAT_DIR / "cbop_yft_lengths_long.pkl"    # one row per measured fish
CLEAN_ALL = DAT_DIR / "cbop_all_species_records_clean.pkl"   # all species: for effort (trips, fishing days)

# ----------------------------------------------------------------------------
# 2. STUDY PERIOD AND SEASONS
# ----------------------------------------------------------------------------
START_DATE = "2012-08-01"
END_DATE = "2018-05-31"
CLOSED_MONTHS = [6, 7]          # June-July: tuna gillnet closed season (no fishing)
EXCLUDE_CLOSED_MONTHS = True    # records dated Jun/Jul are flagged and dropped from analysis

# Monsoon seasons (Section 3.5, step 7). SW monsoon effectively = Aug-Sep because Jun-Jul are closed.
SEASON_OF_MONTH = {12: "NE monsoon", 1: "NE monsoon", 2: "NE monsoon",
                   3: "Spring inter-monsoon", 4: "Spring inter-monsoon", 5: "Spring inter-monsoon",
                   6: "SW monsoon", 7: "SW monsoon", 8: "SW monsoon", 9: "SW monsoon",
                   10: "Autumn inter-monsoon", 11: "Autumn inter-monsoon"}
# Order within a fishing season (Aug -> May)
SEASON_ORDER = ["SW monsoon", "Autumn inter-monsoon", "NE monsoon", "Spring inter-monsoon"]

# ----------------------------------------------------------------------------
# 3. SPECIES FILTER  [CONFIRM list of local names]
# ----------------------------------------------------------------------------
YFT_SPECIES_PATTERNS = ["yellowfin", "yellow fin", "thunnus albacares"]
# Used only when Species is blank. In the sample, YFT records carry
# "Gaydar/ Zardag/ Gooshi/ Bum/ Zardum". Check none of these is also used for bigeye/other tunas.
YFT_LOCAL_PATTERNS = ["zardag", "zardum", "gaydar", "gooshi"]
NOT_YFT_PATTERNS = ["bigeye", "big eye", "obesus", "longtail", "tonggol", "skipjack", "kawakawa", "frigate"]

# ----------------------------------------------------------------------------
# 4. QC THRESHOLDS
# ----------------------------------------------------------------------------
FL_MIN_RECORDED, FL_MAX_RECORDED = 20, 350   # accepted range of the RECORDED (curved) fork lengths, cm, as set by the user
                                             # (FL_MIN, FL_MAX = the same limits in straight FL: section 5, LENGTH TYPE)
LENGTH_FILTER = "IOTC"                       # "IOTC": also apply the IOTC yellowfin size standard (see IOTC SIZE STANDARD)
# Lengths above FL_FLAG_MAX (straight FL) are kept but flagged (QC_01d): the largest yellowfin on record is 239 cm FL
# (FishBase), so longer values are probably recording errors.
FL_FLAG_MAX = 239
# Plausible area for a fishing position (western Indian Ocean). Wide on purpose: gillnetters fish in Pakistan's
# EEZ, over its extended continental shelf and on the high seas. Positions outside are treated as GPS errors.
REGION_LAT = (0.0, 27.0)                     # [CONFIRM]
REGION_LON = (50.0, 75.0)
CORE_LAT, CORE_LON = (19.0, 26.0), (60.5, 69.0)   # used only to flag far-offshore positions in QC
# QC_12 (records to check on the datasheets; nothing is removed by these):
MIN_FISH_GROUP_RELIABLE = 100   # T02w: groups with fewer measured fish are flagged (e.g. calendar year 2012, 28 fish)
WCHK_MIN_SFL = 150             # script 01: only fish this large (straight FL, cm) are tested against the record weight
WCHK_HEAVIER_THAN_RECORD = 3   # script 01: length removed if the fish alone would weigh > 3x the record's recorded weight
WCHK_UNREPRESENTATIVE = 8      # script 01: fish kept but not raised if it would weigh > 8x the record's mean weight per fish
# Position typing errors (script 01, QC_02k). Impossible positions (on land, west of CORE_LON[0], east of CORE_LON[1],
# north of CORE_LAT[1]) are corrected only when a single typing error puts the point at sea within POSITION_FIX_MAX_KM
# of the same vessel's own positions (+-3/7/15 days) and at most half as far as the recorded point; otherwise set to missing.
POSITION_FIX_MAX_KM = 150
# Main landing ports (approximate positions, for the ports map M08 and for naming port positions in QC_02k).
PORTS = {
    "Karachi Fish Harbour": (24.84, 66.98), "Korangi Fish Harbour (Ibrahim Hyderi)": (24.79, 67.17),
    "Keti Bandar": (24.14, 67.45), "Damb (Sonmiani)": (25.42, 66.58), "Ormara": (25.21, 64.64),
    "Pasni": (25.26, 63.47), "Gwadar": (25.12, 62.33), "Jiwani": (25.05, 61.75),
}
PORT_MATCH_KM = 30                   # a position within 30 km of a port is treated as a port position
COAST_LAND_CHECK_KM = 100           # coastline given as lines: on-land test only within 100 km of the coast
POSITION_MAX_KM_PER_DAY = "auto"     # track check: "auto" = the POSITION_SPEED_PERCENTILE of the fleet's own day-to-day
                                     # moves (at least 100 km); or a number in km per day. QC_02l shows the moves.
POSITION_SPEED_PERCENTILE = 95       # P95 of observed moves (~110 km): a gillnetter sets at dusk, drifts overnight and
                                     # hauls at dawn, so it steams only part of the day (~8 h at 7-8 knots = 105-120 km)
POSITION_TRACK_GAP_DAYS = 3          # track check: previous/next fishing day of the same trip within 3 days
POSITION_FLEET_LAT = (15.0, None)    # southern limit of the fleet area for candidate positions (north limit = CORE_LAT[1])
POSITION_FAR_SOUTH_MIN_KM = 300      # a possible far-south position is only corrected if > 300 km from its own track
# Positions you have CONFIRMED on the datasheets: {Excel row number: (lat, lon, "reason")}, decimal degrees.
# Applied first and override the rule. Example:
POSITION_CORRECTIONS = {
    # 37221: (24.6083, 66.0583, "sheet shows 24 36.5 N; 26 was a typing error"),
}
CHECK_SFL_LARGE = 200          # straight FL (cm) above which a fish is listed for checking
CHECK_SFL_SMALL = 40           # straight FL (cm) below which a fish with a high catch weight is listed
MM_LIKE_RANGE = (400, 1500)    # removed RECORDED values in this range may be millimetres (listed with value / 10)
# ELEFAN plausibility (script 07): runs outside these are marked "implausible" and are not used downstream
K_MAX_PLAUSIBLE = 1.0                      # per year; published yellowfin K 0.25-0.66
PHI_PRIME_PLAUSIBLE_SFL = (3.80, 4.40)     # published range 3.88-4.28 (straight FL), widened slightly
MAX_SNS_HNS_KM = 60                          # flag if setting and hauling positions this far apart
HUB_RIVER_LON = 66.68                        # [CONFIRM] Hub River mouth (~24.88 N, 66.68 E): Sindh east, Balochistan west
# Fallback when GPS is missing: map Fishing_Area / Port to province. Fill in [CONFIRM].
# "Karachi fish Harbour" is a landing site for both coasts, so it is NOT used as a fallback.
AREA_PROVINCE = {
    "ghora bari": "Sindh",
    # "torshan": "?",   "p.t": "?",   "karachi port": "Sindh",   "pasni": "Balochistan", ...
}
# Gear / method / fate filters. None = keep all values (they are reported in QC_09 either way).
# e.g. FISHING_METHOD_INCLUDE = ["Hojo"]  or  STATUS_INCLUDE = ["Retained"]   [CONFIRM after reading QC_09]
FISHING_GEAR_INCLUDE = None
FISHING_METHOD_INCLUDE = None
STATUS_INCLUDE = None
DROP_REPEATED_SIGNATURES = False   # True = drop catch records that repeat on another trip (see 01 QC table)

# ----------------------------------------------------------------------------
# 4b. VESSELS INCLUDED IN THE THESIS (crew-based observer vessels, same study period)
# ----------------------------------------------------------------------------
USE_VESSEL_LIST = True          # False = all vessels in the database
# The vessel list is NOT stored in this file (vessel registration numbers are WWF-Pakistan data and are not
# published). Put it in vessel_list.txt next to this file (git-ignored): one vessel per line; extra spellings of
# the same vessel after a comma, e.g.   BFD-00002, BDF-00002     Lines starting with # are ignored.
# See vessel_list_example.txt.
VESSEL_FILE = Path(os.environ.get("CBOP_VESSELS", Path(__file__).with_name("vessel_list.txt")))


def _read_vessel_file(p):
    vl, al = [], {}
    for line in Path(p).read_text(encoding="utf-8").splitlines():
        line = line.split("#")[0].strip()
        if not line:
            continue
        parts = [x.strip() for x in line.split(",") if x.strip()]
        vl.append(parts[0])
        if len(parts) > 1:
            al[parts[0]] = parts[1:]
    return vl, al


if USE_VESSEL_LIST:
    if not VESSEL_FILE.exists():
        raise FileNotFoundError(f"{VESSEL_FILE} not found. Create it (one vessel registration per line; see "
                                f"vessel_list_example.txt) or set USE_VESSEL_LIST = False.")
    VESSEL_LIST, VESSEL_ALIASES = _read_vessel_file(VESSEL_FILE)
else:
    VESSEL_LIST, VESSEL_ALIASES = [], {}


def norm_reg(x):
    """Standard form of a registration number: upper case, no spaces, single hyphen: ' bfd 12345' -> 'BFD-12345'."""
    import re
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return np.nan
    s = re.sub(r"\s+", "", str(x).upper())
    s = re.sub(r"[_./]+", "-", s)
    m = re.match(r"^([A-Z]+)-?0*(\d+)$", s)           # BFD12345, BFD-012345 -> BFD-12345
    return f"{m.group(1)}-{m.group(2)}" if m else s


def vessel_lookup():
    """Map every accepted spelling (normalised) -> the vessel name as listed in VESSEL_LIST."""
    look = {}
    for v in VESSEL_LIST:
        look[norm_reg(v)] = v
        for a in VESSEL_ALIASES.get(v, []):
            look[norm_reg(a)] = v
    return look


def vessel_code(reg):
    """Anonymous, stable code for a vessel in figures and public tables: V01, V02 ... in the order of the vessel
    list (registration numbers are never shown in figures). Unlisted vessels get 'V?'."""
    look = vessel_lookup()
    order_ = {v: i + 1 for i, v in enumerate(VESSEL_LIST)}
    v = look.get(norm_reg(reg), reg)
    return f"V{order_[v]:02d}" if v in order_ else "V?"

# ----------------------------------------------------------------------------
# 5. ANALYSIS SETTINGS
# ----------------------------------------------------------------------------
# Length classes for length frequencies, ELEFAN, catch curve and indicators: see LENGTH CLASSES below (section 5,
# after LENGTH TYPE). The IOTC 2 cm standard classes are used for the IOTC-format size tables (T05i in script 04,
# C12 in script 12) and for the IOTC length filter.
ALPHA = 0.05
GRID_DEG = 0.5                                            # [CONFIRM] hotspot grid cell size

# ----------------------------------------------------------------------------
# LENGTH TYPE. All analyses, tables, graphs and maps use STRAIGHT FORK LENGTH (FL, cm), the length used by IOTC and
# in the published yellowfin literature. The crew measured fork length with a flexible tape over the body (CURVED fork
# length, CFL). Script 01 converts every recorded length ONCE, with the laboratory equation (lab Table L2, n = 1,894,
# r2 = 0.997, measured on fish of 40.0-102.5 cm CFL):
#     FL = 0.781 + 0.9326 * CFL
# Recorded values are kept (lengths: CFL_recorded_cm; records: Length_1_cm..Length_3_cm) and are used only for
# recording-quality checks (accepted range, digit preference, millimetre-like values). Converted record columns are
# FL_1_cm..FL_3_cm; the length column FL_cm (one row per fish) is straight FL. Published values (L50, Linf, growth,
# length-weight, Hampton M classes) are straight FL and are used as published, with no conversion.
# Lengths above 102.5 cm CFL (95.4 cm FL) use the conversion extrapolated - stated in Chapter 3.
# ----------------------------------------------------------------------------
OBS_LENGTH_TYPE = "FL"                   # straight fork length (converted from the recorded curved fork length)
SFL_FROM_CFL = (0.781, 0.9326)           # [from lab Table L2] intercept, slope
LAB_CONV_RANGE_CFL = (40.0, 102.5)       # lab fish used for the conversion (curved FL as measured)


def recorded_cfl_to_fl(x):
    """Recorded curved fork length (cm) -> straight fork length (cm), lab equation. Used once, in script 01."""
    return SFL_FROM_CFL[0] + SFL_FROM_CFL[1] * np.asarray(x, dtype=float)


def fl_to_recorded_cfl(x):
    """Straight fork length (cm) -> the curved fork length a crew tape would show (for messages and checks only)."""
    return (np.asarray(x, dtype=float) - SFL_FROM_CFL[0]) / SFL_FROM_CFL[1]


# Analysis lengths ARE straight FL, so these two are the identity. They are kept only so that older notebooks and
# code that call them still run; new code does not use them.
def cfl_to_sfl(x):
    return np.asarray(x, dtype=float)


def sfl_to_cfl(x):
    return np.asarray(x, dtype=float)


FL_MIN = float(recorded_cfl_to_fl(FL_MIN_RECORDED))     # 19.4 cm FL = 20 cm recorded
FL_MAX = float(recorded_cfl_to_fl(FL_MAX_RECORDED))     # 327.2 cm FL = 350 cm recorded
LAB_CONV_RANGE_FL = tuple(float(np.round(recorded_cfl_to_fl(v), 1)) for v in LAB_CONV_RANGE_CFL)   # 38.1-96.4 cm FL

# ----------------------------------------------------------------------------
# LENGTH CLASSES. The crew lengths show strong digit preference (QC_05: about 24% end in 0 and 13% in 5, against 10%
# expected). On the recorded scale, 5 cm classes each hold one heaped value. After conversion the heaps lie
# 5 x 0.9326 = 4.66 cm apart, so ordinary 5 cm FL classes would hold two heaps in some classes (e.g. 80-85 cm) and
# create false spikes and modes. Length classes are therefore the recorded 5 cm classes converted to FL:
#     class width BIN_WIDTH = 5 x 0.9326 = 4.663 cm FL, class limits = FL of 0, 5, 10, ... cm recorded
# so every class holds exactly the fish of one recorded 5 cm class (the same grouping as before, expressed in FL).
# Sensitivity widths (ELEFAN, catch curve) are recorded 2, 3 and 5 cm classes converted the same way (class_width).
# Use class_edges() for every histogram of lengths.
# ----------------------------------------------------------------------------
REC_CLASS_CM = 5
CLASS_ORIGIN = SFL_FROM_CFL[0] - 1e-6        # FL of 0 cm recorded; tiny offset so a heaped value opens its class


def class_width(rec_cm=REC_CLASS_CM):
    """FL width (cm) of a recorded class of rec_cm cm."""
    return rec_cm * SFL_FROM_CFL[1]


BIN_WIDTH = class_width(REC_CLASS_CM)        # 4.663 cm FL
BIN_LABEL = f"{BIN_WIDTH:.2f}cm"             # used in table names (T05_LF_overall_4.66cm, ...)


def class_edges(lo, hi, bw=None):
    """Class limits (cm FL) covering lo-hi, aligned with the recorded classes (see LENGTH CLASSES)."""
    bw = BIN_WIDTH if bw is None else bw
    start = np.floor((float(lo) - CLASS_ORIGIN) / bw) * bw + CLASS_ORIGIN
    return np.arange(start, float(hi) + bw, bw)


# ----------------------------------------------------------------------------
# IOTC SIZE STANDARD FOR YELLOWFIN (IOTC size-frequency datasets, "size measurement features", YFT):
#   fork length (straight), cm; first size class 10 cm; class interval 2 cm; maximum size 239 cm.
#   IOTC processing of submitted size data (IOTC-2020-WPDCS16-16): lengths below the first class are assigned to the
#   first class; lengths above the maximum size are REMOVED.
# LENGTH_FILTER = "IOTC" (default): script 01 applies these rules to each fish's FL (converted from the recorded
#   length) together with the accepted recorded range FL_MIN_RECORDED-FL_MAX_RECORDED, and script 04 writes the
#   length frequency in the IOTC standard classes (FL, 10, 12, ... 238 cm; table T05i). Analysis classes are the
#   recorded 5 cm classes in FL (BIN_WIDTH, because of digit preference in the crew lengths).
#   "user": only the accepted recorded range. LENGTH_FILTER is set with FL_MIN_RECORDED / FL_MAX_RECORDED (section 4).
# ----------------------------------------------------------------------------
IOTC_YFT_SFL_MIN, IOTC_YFT_SFL_MAX, IOTC_YFT_CLASS = 10, 239, 2
IOTC_YFT_SOURCE = "IOTC size-frequency data, yellowfin: FL, first class 10 cm, interval 2 cm, maximum 239 cm"
IOTC_YFT_CFL_MAX = float(np.round(fl_to_recorded_cfl(IOTC_YFT_SFL_MAX), 1))   # about 255 cm on the crew's tape
# Largest FL used in ANY analysis (5 Dec 2026 review: W_F01 showed 262 and 295 cm fish because script 08 used the
# wide recording range FL_MAX instead of the IOTC maximum applied to the lengths in script 01). Every script that
# filters lengths itself (records table) uses FL_MAX_ANALYSIS, so all analyses share one upper limit.
FL_MAX_ANALYSIS = float(IOTC_YFT_SFL_MAX) if LENGTH_FILTER == "IOTC" else FL_MAX


def iotc_class_sfl(fl):
    """IOTC standard length class (lower limit, FL cm) of fork lengths: 10, 12, ... 238."""
    s_ = np.asarray(fl, dtype=float)
    s_ = np.maximum(s_, IOTC_YFT_SFL_MIN)                                  # below the first class -> first class
    return (IOTC_YFT_SFL_MIN + np.floor((s_ - IOTC_YFT_SFL_MIN) / IOTC_YFT_CLASS) * IOTC_YFT_CLASS).astype(int)

# Length-weight relationships (W in kg). Observer lengths are FL, so the MAIN relationship is the laboratory LWR on
# straight FL (LWR_MAIN, below); secondary = Kaymaram, Hosseini & Darvishi (2014), FL. The laboratory LWR on curved
# FL (LAB_LWR_CFL) is kept only for a sensitivity run on the recorded lengths (script 08, W10c).
LAB_LWR_CFL = dict(a_kg=1.657e-05, b=3.002, b_ci=(2.989, 3.015), range_cm=LAB_CONV_RANGE_CFL,
                   source="Laboratory LWR on curved fork length (this study, lab Table L4)")
# Laboratory LWR on STRAIGHT fork length (lab Table L4, final run 29 Dec 2026, after the data corrections): the biological LWR of this study,
# comparable with published LWRs (script 11, L_F04), and the MAIN LWR for the observer lengths (FL).
# range_cm = lengths treated as "inside the lab range" in 08 (W05e/W05f, W10c). If W05f differs slightly from lab
# L05, set it to the SFL range shown in L05 sheet KEY (the fitted range after outliers).
LAB_LWR_SFL = dict(a_kg=1.684e-05, b=3.040, b_ci=(3.024, 3.055), n=1887, range_cm=(38.0, 96.5),
                   source="Laboratory LWR on straight fork length (this study, lab Table L4)")
LWR_MAIN = LAB_LWR_SFL           # used for every length-to-weight conversion of observer lengths (FL)
KAYMARAM_LWR_SFL = dict(a_kg=0.000034, b=2.838, source="Kaymaram, Hosseini & Darvishi (2014), Oman Sea, straight FL")
IOTC_LWR_SFL = dict(a_kg=2.459e-05, b=2.9667, source="Chassot et al. (2016), IOTC-2016-WPDCS12-INF05, straight FL "
                                                     "(IOTC standard; used in the IOTC 2024 assessment)")

# ------------------------------------------------------------------ length-based catch weight (TW_calc_kg)
# TW_kg is the crew's VISUAL estimate of the catch weight; TN_Count is a count of individual fish (used as recorded).
# Script 01 adds a length-based catch weight to every yellowfin record, from the count and the measured lengths:
#     TW_calc_kg = TN_Count x mean predicted weight of the record's measured fish,  weight = a x FL^b (CALC_LWR)
# (mean of the predicted weights, not the weight of the mean length). Fish kept but not raised in QC_01f
# (flag_unrepresentative) count once with their own weight. Records with a count but no usable length get the
# mean weight per fish of their stratum (season x quarter x 5-degree cell; then season x quarter, season, all).
# TW_kg is never changed. Script 08 compares the two (W10), script 12 gives CPUE in kg with both (C01, C13).
# Per record TW_calc_kg rests on 1-3 fish: use it summed over many days (season, area, total), not for one day.
CALC_LWR = LWR_MAIN               # main: lab LWR on straight FL, applied to the observer FL


def calc_catch_weight(rec, lng, lwr=None, length_col="FL_cm", lab_max_fl=None):
    """Length-based catch weight per record (see the block above). rec: one row per record with row_id, TN_Count,
    fishing_season, Fishing_Date and (optional) stratum; lng: one row per measured fish (row_id, FL_cm, optional
    CFL_recorded_cm and flag_unrepresentative). lwr: dict(a_kg, b) (default CALC_LWR, on FL); length_col: the length
    the LWR expects ("FL_cm", or "CFL_recorded_cm" for an LWR on curved FL). Returns a DataFrame indexed like rec
    with TW_calc_kg, TW_calc_source, n_len_calc, TW_calc_extrapolated, flag_more_lengths_than_fish."""
    lwr = CALC_LWR if lwr is None else lwr
    lab_max_fl = LWR_MAIN["range_cm"][1] if lab_max_fl is None else lab_max_fl
    L = lng[["row_id", "FL_cm"]].copy()
    L["unrep"] = lng["flag_unrepresentative"].astype(bool).to_numpy() if "flag_unrepresentative" in lng else False
    L["w"] = lwr["a_kg"] * lng[length_col].to_numpy(float) ** lwr["b"]
    g_rep = L[~L["unrep"]].groupby("row_id")["w"].agg(n_rep="size", mean_w="mean")
    g_unr = L[L["unrep"]].groupby("row_id")["w"].agg(n_unrep="size", sum_unrep="sum")
    g_max = L.groupby("row_id")["FL_cm"].max().rename("max_FL")
    r = rec[["row_id", "TN_Count", "fishing_season", "Fishing_Date"]].copy()
    r["stratum"] = rec["stratum"].to_numpy() if "stratum" in rec else "all"
    r["season_q"] = r["fishing_season"].astype(str) + " | Q" + pd.to_datetime(r["Fishing_Date"]).dt.quarter.astype(str)
    r = r.join(g_rep, on="row_id").join(g_unr, on="row_id").join(g_max, on="row_id")
    r[["n_rep", "n_unrep", "sum_unrep"]] = r[["n_rep", "n_unrep", "sum_unrep"]].fillna(0)
    tn = pd.to_numeric(r["TN_Count"], errors="coerce")
    has_n = tn > 0
    own = has_n & (r["n_rep"] > 0)
    rest_ = (tn - r["n_unrep"]).clip(lower=0)               # fish represented by the record's ordinary measured fish
    r["TW_calc_kg"] = np.where(own, rest_ * r["mean_w"] + r["sum_unrep"], np.nan)
    r["TW_calc_source"] = np.where(own, "own lengths", np.where(has_n, "", "no count (TN_Count missing or 0)"))
    # mean weight per fish of the catch in each group = sum of calculated weights / sum of counts (own-length records)
    for key_, lab_ in [("stratum", "stratum mean (season x quarter x 5-degree cell)"),
                       ("season_q", "season x quarter mean"), ("fishing_season", "season mean"), (None, "overall mean")]:
        todo = has_n & ~own & r["TW_calc_kg"].isna()
        if not todo.any():
            break
        o_ = r[own].assign(_tn=tn[own])
        if key_ is None:
            mw_ = pd.Series(o_["TW_calc_kg"].sum() / o_["_tn"].sum() if len(o_) else np.nan, index=r.index[todo])
        else:
            per_ = o_.groupby(key_)["TW_calc_kg"].sum() / o_.groupby(key_)["_tn"].sum()
            mw_ = r.loc[todo, key_].map(per_)
        ok_ = mw_.notna()
        idx_ = mw_.index[ok_]
        r.loc[idx_, "TW_calc_kg"] = rest_[idx_] * mw_[ok_] + r.loc[idx_, "sum_unrep"]
        r.loc[idx_, "TW_calc_source"] = lab_
    r["n_len_calc"] = (r["n_rep"] + r["n_unrep"]).astype(int)
    r["TW_calc_extrapolated"] = own & (r["max_FL"] > lab_max_fl)
    r["flag_more_lengths_than_fish"] = has_n & (r["n_len_calc"] > tn)
    return r[["TW_calc_kg", "TW_calc_source", "n_len_calc", "TW_calc_extrapolated", "flag_more_lengths_than_fish"]]

# Life-history inputs (scripts 04-13). Published values are straight FL, the same length type as the analysis.
# Length at 50% maturity, straight FL (females, histology, Indian Ocean):
#   MAIN 101.7 cm = functional maturity (early vitellogenic oocytes), Zudaire et al. (2022), IOTC-2022-WPTT24(DP)-09;
#        the threshold recommended for the next IOTC yellowfin assessment (Correa et al. 2024, IOTC-2024-WPTT26(DP)-17).
#   SENSITIVITY 75 cm = physiological maturity (cortical-alveolar oocytes), Zudaire et al. (2013, 2022); used in the
#        2021 IOTC assessment. No region-specific (Arabian Sea) estimate exists in IOTC documents.
L50_SFL = 101.7
L50_SENS_SFL = 75.0
L50_SOURCE = "Zudaire et al. (2022), functional maturity"
L50_SENS_SOURCE = "Zudaire et al. (2013, 2022), physiological maturity"
L50 = L50_SFL                  # 101.7 cm FL
L50_SENS = L50_SENS_SFL        # 75 cm FL
# One label for the L50 line on every figure (5 Dec 2026 review: "IOTC 2024", "Zudaire", "102" and "101.7" were mixed)
L50_LABEL = f"L50 = {L50:.1f} cm FL (Zudaire et al. 2022)"
L50_SENS_LABEL = f"L50 = {L50_SENS:.0f} cm FL (physiological maturity, Zudaire et al. 2013)"

# Standard size categories (cm FL) used in EVERY size-category figure, table and map (C03, C14, C15, M01, C_F03,
# C_F06, C_M08, C_M09): three juvenile classes below L50 (warm colours, light -> dark) and two mature classes
# (blues). Edges are published maturity lengths (straight FL): 60 cm = minimum size at maturity (Zudaire et al.
# 2021, IOTC-2021-SC24-INF01); 75 cm = physiological L50; 101.7 cm = functional L50 (L50, main); 130 cm splits the
# mature fish (about the old 140 cm curved edge, near the lower bound of Lopt +/- 10%).
SIZE_EDGES = [FL_MIN, 60, L50_SENS, L50, 130, FL_MAX + 1]
SIZE_NAMES = ["<60", f"60-{L50_SENS:g}", f"{L50_SENS:g}-{L50:g}", f"{L50:g}-130", ">=130"]   # 75-101.7, 101.7-130
SIZE_COL = ["#fee6c6", "#fdae6b", "#d9600f", "#9ecae1", "#2f5f8f"]    # juveniles light->dark orange, mature light->dark blue
                                                                       # (60-75 and 75-102 clearly different, also in grey print)
SIZE_CLASSES, SIZE_LABELS = SIZE_EDGES, SIZE_NAMES          # old names kept for compatibility

# ------------------------------------------------------------------ catch weighting (catch-at-length)
# Sampling design: one net set per vessel per day; up to 3 yellowfin measured at random from each day's catch.
# A fixed number per catch means fish from large catches are under-represented, and large catches were of
# smaller fish (script 08, W09). The size composition of the catch is therefore estimated by RAISING:
#   1. within each record (RAISE_UNIT, below): weight = TN_Count / lengths measured in that record;
#   2. within each stratum (fishing season x calendar quarter x 5-degree cell, as IOTC size data): the raised
#      numbers are scaled to the stratum's total observed yellowfin catch, including records with no lengths.
# WEIGHTING_MAIN = "catch" (DEFAULT): main results use these weights (column w_catch);
#                  "unweighted": each measured fish counts once (the old main analysis, now the comparison).
# Sensitivity: raising factors capped at the RAISE_CAP_PCTL percentile (w_catch_capped), so a few huge catches
# with few measured fish cannot dominate.
WEIGHTING_MAIN = "catch"
# Raising unit. "record" (DEFAULT): each record's lengths are raised to that record's TN_Count. The real data show
# 43% of vessel-days with > 1 yellowfin record and many days with > 3 lengths (QC_09), i.e. up to 3 fish were
# measured PER RECORD; if records within a day are different catch components (fate/market, set), each record's
# lengths represent that record's fish, so record-level raising is the matching estimator.
# "vessel_day": the day's yellowfin (all records) raised from all lengths of that day (sensitivity; identical when
# a day has one record). QC_09c shows how records within a day differ.
RAISE_UNIT = "record"
RAISE_CAP_PCTL = 95
STRATUM_CELL_DEG = 5
LINF_FIXED_SFL = 177.0                                     # Oman Sea centre (Kaymaram 2014 / Hashemi 2020), SFL
LINF_FIXED = LINF_FIXED_SFL                                # 177 cm FL (used in script 07, run D)
OMAN_RANGE_SFL = {"Linf": (171.0, 183.3), "K": (0.45, 0.54)}

# PROVISIONAL fallback if script 07 has not been run (FL)
LINF = LINF_FIXED
K = 0.50       # per year

# Natural mortality sensitivity: Hampton (2000) size-specific M for yellowfin (western tropical Pacific, per year).
# Only 51-60, 61-70 and 71-80 cm are given as numbers in the paper's text (other classes are only in its Fig. 10a).
# DEFAULT: use these three published values; the Hampton sensitivity is then applied to 51-80 cm fish and the
# coverage is reported. Values for other classes can be added later if read from Fig. 10a.
HAMPTON_M_YFT = {(21, 30): None, (31, 40): None, (41, 50): None, (51, 60): 0.68, (61, 70): 0.44,
                 (71, 80): 0.69, (81, 90): None, (91, 100): None}

# Lengths: up to 3 fish per record, sampled at random from that record's catch (crew-based protocol);
# they are written down largest first. Primary analysis = measured fish (unweighted);
# "raised" = each fish weighted by TN_Count / n_measured (catch-weighted) as a sensitivity check.
USE_RAISED_WEIGHTS_AS_SENSITIVITY = True

# ----------------------------------------------------------------------------
# 6. PLOT STYLE: ggplot theme_bw look as in IOTC papers (fig_style.py, same file in the lab folder): short titles (also
#    in _figure_titles.csv and the figure index for the captions), grey panel strips (a), (b) ..., light grid,
#    small legends inside the plot, maps with 62°E / 24°N ticks. Set fig_style.FIG_FORMATS = ("png", "pdf") for vector copies.
# ----------------------------------------------------------------------------
import matplotlib
import matplotlib.pyplot as plt
import importlib as _il, fig_style
_il.reload(fig_style)                    # always the latest fig_style.py, even if Jupyter has an older copy loaded
# FIGURE TITLES: True = short bold title inside each figure (while checking results); False = no titles inside the
# figures, as in a thesis or journal (the title goes in the caption; all titles stay in _figure_titles.csv and the
# figure index). The environment variable FIG_TITLES=0 also switches them off.
FIG_TITLES = os.environ.get("FIG_TITLES", "1") not in ("0", "false", "False", "no")
fig_style.SHOW_TITLES = FIG_TITLES
from fig_style import style_map_axes, light_cmap
C_BAR = "#5b9bd5"                     # single series
C_CAT = ["#5b9bd5", "#f28e5b", "#66c2a5"]   # Sindh, Balochistan, third group (max 3 on maps)
C_TEXT2 = "#52514e"
C_ACCENT = "#f28e5b"                  # highlight: this study / main run / reference value
C_JUV, C_MAT = "#f4a261", "#5b9bd5"    # juvenile (< L50) orange, mature (>= L50) blue: every maturity figure
C_MET, C_NOTMET = "#5aae61", "#e06666" # reference point met / not met
# Same colour for the same weighting in every figure (F10, F14, F19, F20, ...)
WEIGHT_COL = {"catch": "#5b9bd5", "unweighted": "#f28e5b", "vessel_day": "#66c2a5", "capped": "#a07cc5",
              "core": "#0b0b0b"}
# Same colour and line for each growth curve in every figure (G_F04, A_F*, L04_F06 in the lab pipeline)
GROWTH_STYLE = {"Farley et al. (2023), IOTC otoliths": dict(color="#a07cc5", ls="-"),     # MAIN (IOTC)
                "Kaymaram et al. (2014), Oman Sea": dict(color="#5aae61", ls="-."),
                "Hashemi et al. (2020), Oman Sea": dict(color="#8a8984", ls="--"),
                "ELEFAN run D": dict(color="#f28e5b", ls="-"), "ELEFAN run A": dict(color="#0b0b0b", ls="--")}
# One colour scale per KIND of quantity on every map (same meaning, same colours):
#   effort and sampling (sets, fishing days, records, fish measured)  -> blues
#   catch and catch rate (kg, t, numbers, juveniles per 1,000 sets)    -> yellow-orange-brown
#   size (mean length) and % juveniles                                 -> orange (juvenile) - white - blue (mature),
#                                                                         centred on L50 / on 50 % juveniles
#   age                                                                -> purple-blue
MAP_CMAP = {"effort": "Blues", "catch": "YlOrBr", "age": "PuBu"}


def juv_mat_cmap(reverse=False):
    """Diverging orange (juvenile) - white - blue (mature) scale, light, same hues as C_JUV / C_MAT."""
    from matplotlib.colors import LinearSegmentedColormap
    cols = ["#d9772b", "#f4a261", "#fbe3cc", "#f7f7f7", "#cfe0f1", "#5b9bd5", "#2f5f8f"]
    return LinearSegmentedColormap.from_list("juv_mat", cols[::-1] if reverse else cols)


def size_norm(vmin=None, vmax=None):
    """Colour scale for mean-length maps: white at L50 (FL), orange below (juvenile), blue above (mature)."""
    from matplotlib.colors import TwoSlopeNorm
    lo, hi = (vmin, vmax) if vmin is not None else MAP_FL_LIMITS
    return TwoSlopeNorm(vcenter=L50, vmin=lo, vmax=hi)


def juv_norm():
    """Colour scale for % juvenile maps (5 Dec 2026 review): sequential from JUV_MAP_LIMITS[0] to 100 %.
    The old diverging 0-100 scale centred at 50 % made every cell the same orange (cells are 77-100 % juveniles).
    Cells below the lower limit take the lightest colour (colour bar arrow)."""
    from matplotlib.colors import Normalize
    return Normalize(vmin=JUV_MAP_LIMITS[0], vmax=JUV_MAP_LIMITS[1])


JUV_MAP_LIMITS = (70, 100)         # % juveniles shown on the grid maps (M04, C_M06)


def juv_seq_cmap():
    """Sequential light -> dark orange for % juveniles (same hue as C_JUV)."""
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("juv_seq", ["#fdf0e2", "#f4a261", "#d9772b", "#8c3d0f"])


# Maritime zones, coast -> offshore (one colour each, used on M07 and any zone chart)
ZONE_COL = {"Internal waters": "#9ecae1", "Territorial sea (0-12 nm)": "#4292c6",
            "Contiguous zone (12-24 nm)": "#66c2a5", "EEZ (24-200 nm)": "#2f5f8f",
            "Extended continental shelf (beyond 200 nm)": "#a07cc5", "High seas (beyond ECS)": "#f28e5b",
            "Neighbouring countries' EEZ": "#c9a227", "Not in a mapped zone": "#8a8984", "On land": "#d62728"}
C_OBS, C_LAB = "#f28e5b", "#1b9e77"   # this study in comparison figures: observer data (orange), laboratory sampling (green)
TXT_BOX = dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85)   # label background (no overlap with lines)


def legend_outside(ax, where="right", ncol=None, **kw):
    """
    Legends go INSIDE the plot, in the corner with the least data, on a light white box (up to 7 entries);
    only very long legends go outside: where = 'right' or 'below'. Maps always keep their legends outside.
    """
    h_, l_ = (kw["handles"], [h.get_label() for h in kw["handles"]]) if kw.get("handles") else ax.get_legend_handles_labels()
    if not getattr(ax, "_is_map", False) and 0 < len(l_) <= 7 and max(len(str(x)) for x in l_) <= 60:
        kw.pop("y", None); kw.pop("frameon", None); kw.setdefault("fontsize", 8)
        return ax.legend(loc=kw.pop("loc", "best"), frameon=True, facecolor="white", edgecolor="#dddddd",
                         framealpha=0.9, ncol=1, **kw)
    kw.setdefault("frameon", False); kw.setdefault("fontsize", 8); kw.pop("loc", None)
    if where == "below":
        n_ = len(kw.get("handles") or ax.get_legend_handles_labels()[0]) or 1
        y_ = kw.pop("y", -0.16)
        return ax.legend(loc="upper center", bbox_to_anchor=(0.5, y_), ncol=ncol or min(n_, 4), **kw)
    return ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), borderaxespad=0, ncol=ncol or 1, **kw)


# Figures RETIRED from the thesis (5 Dec 2026 figure review). The tables behind them are still written (the R
# checks use them); only the PNG is not made. An older copy of the PNG is renamed "_retired_<name>.png" (nothing is
# deleted) and the slides skip it. Remove a name here to draw that figure again.
#   G_F01a-G_F09: Python ELEFAN, replaced by TropFishR figures R07_F01-R07_F04 (R_Analysis/R_checks/R07_growth_elefan.R)
#   duplicates: the kept figure is named after each one
RETIRED_FIGURES = {
    "G_F01a_elefan_lfq_used_run": "R07_F04 (TropFishR)", "G_F01b_elefan_lfq_comparison_run": "R07_F04 (TropFishR)",
    "G_F02_elefan_months_pooled": "R07_F04 (TropFishR)", "G_F03_vbgm_estimates_by_group": "R07_F03 (TropFishR)",
    "G_F05_K_scan": "R07_F01 (TropFishR)", "G_F06_bootstrap": "R07_F03 (TropFishR)",
    "G_F07_Rn_response_surface": "R07_F02 (TropFishR)", "G_F08_sensitivity_bin_MA": "R07_F03 (TropFishR)",
    "G_F09_leave_one_vessel_out": "R07_F03 (TropFishR)",
    "G_F04_vbgm_curves": "L_F02 (published curves with this study's TropFishR fits)",
    "F10b_Pmat_by_fishing_season": "F10d (Pmat = 100 - % juveniles)",
    "C_F03_size_class_cpue_by_fishing_season": "C_F04 (same per-set numbers)",
    "C_M09_size_categories_by_maritime_zone": "C_F06 (bars)",
}
# Kept but moved to the APPENDIX (listed in Chapter4_summary sheet 5, column "thesis use")
APPENDIX_FIGURES = {
    "F02_LF_by_fishing_season": "chapter uses F02b (ridge plot)",
    "F15_LF_by_fishing_method": "Bodo only 49 fish: one sentence in the text",
    "F16_method_share_by_season": "Bodo only 49 fish: one sentence in the text",
    "C_M02_cpue_kg_1deg": "same pattern as C_M03", "C_M04_juveniles_per_1000_sets_1deg": "same pattern as C_M03",
    "C_M05_mean_FL_1deg": "0.5 deg M03 in the chapter; 1 deg IOTC grid here",
    "C_M06_pct_juveniles_1deg": "0.5 deg M04 in the chapter; 1 deg IOTC grid here",
    "M02b_hotspot_records_without_uncertain_positions": "sensitivity of M02",
    "W_F03_condition_by_month": "crew visual weights: not biological condition (caveat in caption)",
    "F01_length_frequency_overall": None,
}
APPENDIX_FIGURES = {k: v for k, v in APPENDIX_FIGURES.items() if v}


def savefig(fig, name, folder=None):
    folder = folder or FIG_DIR
    if name in RETIRED_FIGURES:
        old_ = Path(folder) / f"{name}.png"
        if old_.exists():
            old_.replace(Path(folder) / f"_retired_{name}.png")
        plt.close(fig)
        print(f"  not saved (retired from the thesis, use {RETIRED_FIGURES[name]}): {name}")
        return
    from matplotlib.ticker import StrMethodFormatter
    for ax_ in fig.axes:                       # thousands separators on large linear axes (e.g. 40,000 kg)
        try:
            if ax_.get_yscale() == "linear" and max(abs(v) for v in ax_.get_ylim()) >= 10000:
                ax_.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
        except Exception:
            pass
    p = Path(folder) / f"{name}.png"
    from matplotlib.legend import Legend
    extra = [a for ax_ in fig.axes for a in ax_.get_children() if isinstance(a, Legend)]   # legends below maps
    extra = list(fig.get_default_bbox_extra_artists()) + extra    # keep labels placed outside the axes as well
    fig.savefig(p, bbox_inches="tight", bbox_extra_artists=extra)
    plt.close(fig)
    print("  saved", p)


def save_table(df, name, index=True):
    p = TAB_DIR / f"{name}.csv"
    df.to_csv(p, index=index, encoding="utf-8-sig")   # utf-8-sig opens cleanly in Excel
    print("  saved", p)


# ----------------------------------------------------------------------------
# 7. HELPERS
# ----------------------------------------------------------------------------
def fishing_season(ts):
    """Aug-May fishing season label, e.g. 2012-08 .. 2013-05 -> '2012/13'."""
    if pd.isna(ts):
        return np.nan
    y = ts.year if ts.month >= 8 else ts.year - 1
    return f"{y}/{str(y + 1)[-2:]}"


def parse_gps(value):
    """
    Convert observer GPS text to decimal degrees.
    Format in the database: 'DD.MM.mmm' (degrees . minutes . thousandths of a minute),
    e.g. '24.24.780' -> 24 + 24.780/60 ; leading zeros allowed ('065.29.470').
    Returns (decimal_degrees, flag). flag: 'ok', 'missing', 'invalid_minutes', 'two_part', 'unparsed'.
    """
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return np.nan, "missing"
    s = str(value).strip()
    if s == "" or s.lower() in ("nan", "-", "na", "n/a"):
        return np.nan, "missing"
    for ch in ["°", "'", '"', "’", ",", " ", ":"]:
        s = s.replace(ch, ".")
    parts = [p for p in s.split(".") if p != ""]
    try:
        if len(parts) == 3:
            deg = int(parts[0]); minutes = float(f"{parts[1]}.{parts[2]}")
            if minutes >= 60:
                return np.nan, "invalid_minutes"
            return deg + minutes / 60.0, "ok"
        if len(parts) == 2:
            # Ambiguous: could be decimal degrees (24.413) or deg.min (24.24). Treated as decimal degrees, flagged.
            return float(f"{parts[0]}.{parts[1]}"), "two_part"
        if len(parts) == 1:
            return float(parts[0]), "two_part"
    except ValueError:
        pass
    return np.nan, "unparsed"


def gps_two_part_options(value):
    """
    For a value with only ONE dot (e.g. '24.24780'), return both readings:
      dd = decimal degrees           24.24780 -> 24.2478
      dm = degrees + minutes         24.24780 -> 24 + 24.780/60 = 24.4130   (first 2 digits after the dot = minutes)
    dm is NaN if the minutes would be >= 60.
    """
    s = str(value).strip()
    for ch in ["°", "'", '"', "’", ",", " ", ":"]:
        s = s.replace(ch, ".")
    parts = [p for p in s.split(".") if p != ""]
    if len(parts) != 2:
        return np.nan, np.nan
    try:
        deg, frac = int(parts[0]), parts[1]
        dd = float(f"{parts[0]}.{frac}")
        minutes = float(frac[:2] + ("." + frac[2:] if len(frac) > 2 else "")) if len(frac) >= 2 else np.nan
        dm = deg + minutes / 60 if (not np.isnan(minutes) and minutes < 60) else np.nan
        return dd, dm
    except ValueError:
        return np.nan, np.nan


def haversine_km(lat1, lon1, lat2, lon2):
    lat1, lon1, lat2, lon2 = map(np.radians, (lat1, lon1, lat2, lon2))
    a = np.sin((lat2 - lat1) / 2) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin((lon2 - lon1) / 2) ** 2
    return 6371.0 * 2 * np.arcsin(np.sqrt(a))


def describe_fl(x, w=None, bin_width=None):
    """n, mean, SD, median, mode (modal class midpoint), min, max, P5, P95."""
    bin_width = bin_width or BIN_WIDTH
    x = pd.Series(x).dropna().astype(float)
    if len(x) == 0:
        return pd.Series(dtype=float)
    edges = class_edges(x.min(), x.max(), bin_width)
    counts, edges = np.histogram(x, bins=edges)
    modal_mid = edges[np.argmax(counts)] + bin_width / 2
    return pd.Series({
        "n": len(x), "mean": x.mean(), "SD": x.std(ddof=1), "median": x.median(),
        f"mode_{bin_width:.2f}cm_class_mid": modal_mid, "min": x.min(), "max": x.max(),
        "P5": x.quantile(0.05), "P95": x.quantile(0.95)})


# (kind, test on the lower-case file name, legend label, line style, zone priority for positions)
# Order matters: the first rule that matches wins.
MAP_LAYER_RULES = [
    ("land",            lambda n, t: any(x.startswith(w) for x in t for w in ("land", "coast", "countr", "admin", "adm", "gadm", "provinc", "district", "continent")),
                        "Land", None, None),
    ("internal_waters", lambda n, t: "internal" in n,   "Internal waters",              dict(color="#5b9bd5", lw=0.6, ls="-"),  1),
    ("ts_12nm",         lambda n, t: "12nm" in n or "12_nm" in n, "Territorial sea (12 nm)", dict(color="#52514e", lw=0.7, ls="-"),  2),
    ("cz_24nm",         lambda n, t: "24nm" in n or "24_nm" in n, "Contiguous zone (24 nm)", dict(color="#52514e", lw=0.7, ls=":"),  3),
    ("ecs_boundaries",  lambda n, t: "ecs" in t and "boundar" in n, "ECS boundary",       dict(color="#6250d6", lw=1.0, ls="-."), None),
    ("ecs",             lambda n, t: "ecs" in t,        "Extended continental shelf",   dict(color="#6250d6", lw=1.0, ls="-."), None),
    ("eez_boundaries",  lambda n, t: "eez" in n and "boundar" in n, "EEZ boundary",      dict(color="#0b0b0b", lw=1.0, ls="--"), None),
    ("high_seas",       lambda n, t: "high" in t and "seas" in n, "High seas",           None, 5),
    ("eez",             lambda n, t: "eez" in n,        "EEZ (200 nm)",                 dict(color="#0b0b0b", lw=1.0, ls="--"), 4),
]
ZONE_LABELS = {1: "Internal waters", 2: "Territorial sea (0-12 nm)", 3: "Contiguous zone (12-24 nm)",
               4: "EEZ (24-200 nm)", 5: "High seas"}
ZONE_ECS = "Extended continental shelf (beyond 200 nm)"   # high seas above Pakistan's ECS (ecs_v02.shp)
ZONE_HIGH_SEAS = "High seas (beyond ECS)"
ZONE_OTHER_EEZ = "Neighbouring countries' EEZ"           # inside Iran's, Oman's or India's EEZ (World EEZ layer)
# Order from the coast outwards; used in every table, map and growth grouping
ZONE_ORDER = ["Internal waters", "Territorial sea (0-12 nm)", "Contiguous zone (12-24 nm)", "EEZ (24-200 nm)",
              ZONE_ECS, ZONE_HIGH_SEAS, ZONE_OTHER_EEZ, "Not in a mapped zone"]
ZONES_IN_PAK_EEZ = ZONE_ORDER[:4]
ZONE_SHORT = {"Internal waters": "Internal\nwaters", "Territorial sea (0-12 nm)": "Territorial\nsea 0-12 nm",
              "Contiguous zone (12-24 nm)": "Contiguous\n12-24 nm", "EEZ (24-200 nm)": "EEZ\n24-200 nm",
              ZONE_ECS: "ECS\n> 200 nm", ZONE_HIGH_SEAS: "High seas", ZONE_OTHER_EEZ: "Neighbours'\nEEZ",
              "Not in a mapped zone": "Not\nmapped", "On land": "On land"}   # axis labels where space is short


def p_txt(p):
    """p-value for figures: 'p < 0.001' or three decimals (never 'p = 0.00')."""
    try:
        p = float(p)
    except (TypeError, ValueError):
        return "p = n/a"
    if not np.isfinite(p):
        return "p = n/a"
    return "p < 0.001" if p < 0.001 else f"p = {p:.3f}"


def classify_layer(name):
    import re
    n = name.lower()
    t = [x for x in re.split(r"[^a-z0-9]+", n) if x]
    for kind, test, label, style, prio in MAP_LAYER_RULES:
        if test(n, t):
            return kind, label, style, prio
    return "other", name, dict(color="#8a8984", lw=0.6, ls="-"), None


LAYER_BBOX = (48.0, -2.0, 78.0, 30.0)   # area read from every shapefile: Pakistan, neighbours, EEZ/ECS, high seas
PAK_PATTERN = r"(?i:pakistan)|\bPAK\b"   # matches 'Pakistan', 'Pakistani ...' or ISO code PAK in any attribute


def _country_split(g):
    """Split features into Pakistan / others by searching every attribute for PAK_PATTERN."""
    if len(g) == 0:
        return g, g
    attrs = pd.DataFrame(g.drop(columns="geometry"))
    txt = attrs.apply(lambda r: " ".join("" if pd.isna(v) else str(v) for v in r), axis=1)   # blanks -> ""
    hit = txt.astype(str).str.contains(PAK_PATTERN, regex=True)
    return g[hit], g[~hit]


def load_map_layers(bbox=None, verbose=True):
    """
    Read every .shp in MARINE_REGIONS_DIR (and sub-folders) + LAND_SHP, keeping features inside bbox (EPSG:4326).
    Returns a list of dicts:
      name, file, kind, label, style, prio, geom ('poly'|'line'|'point'),
      gdf        -> Pakistan features (all features if the layer names no country), used for zones and drawing
      gdf_other  -> neighbouring countries' features (drawn light grey for context)
    """
    try:
        import geopandas as gpd
    except ImportError:
        print("geopandas not installed -> maps drawn without shapefiles (pip install geopandas)")
        return []
    bbox = bbox or LAYER_BBOX
    files = []
    if MARINE_REGIONS_DIR and Path(MARINE_REGIONS_DIR).exists():
        files += sorted(Path(MARINE_REGIONS_DIR).rglob("*.shp"))
        if verbose:
            print(f"  {len(files)} shapefiles found in {MARINE_REGIONS_DIR}")
    elif MARINE_REGIONS_DIR:
        print(f"  folder not found: {MARINE_REGIONS_DIR}")
    if LAND_SHP:
        files.append(Path(LAND_SHP))
    layers = []
    for f in files:
        name = f.stem
        if name in SKIP_LAYERS:
            if verbose:
                print(f"  {name:<34s} skipped (SKIP_LAYERS)")
            continue
        kind, label, style, prio = classify_layer(name)
        if LAND_SHP and f == Path(LAND_SHP):
            kind, label, style, prio = "land", "Land", None, None
        try:
            crs = gpd.read_file(f, rows=1).crs
            if crs is None or crs.is_geographic:
                g = gpd.read_file(f, bbox=bbox)           # whole features that touch the area (not clipped)
                g = g.set_crs(4326) if g.crs is None else g.to_crs(4326)
            else:
                g = gpd.read_file(f).to_crs(4326).cx[bbox[0]:bbox[2], bbox[1]:bbox[3]]
            g = g[g.geometry.notna() & ~g.geometry.is_empty]
            if len(g) == 0:
                if verbose:
                    print(f"  {name:<34s} -> {label:<28s} no features in the Pakistan area (not drawn)")
                continue
            gt = "poly" if g.geom_type.str.contains("Polygon").any() else (
                 "line" if g.geom_type.str.contains("Line").any() else "point")
            matched = False
            if kind in ("land", "high_seas", "other"):
                pak, oth = g, g.iloc[0:0]
            else:
                pak, oth = _country_split(g)
                matched = len(pak) > 0
                if not matched:                            # layer names no country -> use all of it
                    pak, oth = g, g.iloc[0:0]
            layers.append(dict(name=name, file=str(f), kind=kind, label=label, style=style, prio=prio,
                               geom=gt, gdf=pak, gdf_other=oth, pak_matched=matched))
            if verbose:
                note = "" if matched or kind in ("land", "high_seas", "other") else "  (no 'Pakistan'/'PAK' in attributes: all features used)"
                print(f"  {name:<34s} -> {label:<28s} {gt:<5s} Pakistan/used: {len(pak):>4d}  neighbours: {len(oth):>4d}{note}")
        except Exception as e:
            print(f"  {name}: could not read ({e})")
    if layers and not any(L["kind"] == "land" and L["geom"] == "poly" for L in layers):
        land_ = _land_from_coast(layers, bbox, verbose=verbose)    # shade the land using the coastline layer
        if land_ is not None:
            layers.append(land_)
    if verbose and layers and "land" not in {L['kind'] for L in layers}:
        print("  (no land layer: coast not filled, on-land check skipped; set LAND_SHP to add one)")
    return layers


LAND_CHECK_POINTS = {"land": [(66.0, 27.0), (63.0, 26.5)], "sea": [(64.0, 22.0), (66.0, 20.0)]}   # (lon, lat) sanity test


def _land_from_coast(layers, bbox, verbose=True):
    """
    Land polygons derived from the coastline LINES (Marine Regions world_countries_coasts): the layer area minus every
    sea polygon (internal waters, 12 nm, 24 nm, EEZ, ECS, high seas - Pakistan's and the neighbours'), keeping only the
    pieces that touch the coastline, so a gap between sea layers far offshore is never called land. Used to shade the
    land on the maps and to keep grid cells off it; NOT used for the on-land position check (that keeps its own rule).
    Returns a layer dict (kind 'land', geom 'poly', derived=True), or None if it cannot be built safely.
    """
    try:
        import geopandas as gpd
        from shapely.geometry import box, Point
        coast = [L for L in layers if L["kind"] == "land" and L["geom"] == "line" and len(L["gdf"])]
        if not coast:
            return None
        sea_ = _sea_union(layers)
        if sea_ is None or sea_.is_empty:
            return None
        B_ = box(*bbox)
        gap_ = B_.difference(sea_)
        cg_ = pd.concat([L["gdf"] for L in coast]).geometry
        cl_ = (cg_.union_all() if hasattr(cg_, "union_all") else cg_.unary_union).intersection(B_)
        near_ = cl_.buffer(0.01)
        parts_ = [p_ for p_ in getattr(gap_, "geoms", [gap_]) if p_.geom_type == "Polygon" and not p_.is_empty]
        keep_ = [p_ for p_ in parts_ if p_.area > 1e-5 and p_.intersects(near_)]
        if not keep_:
            return None
        g_ = gpd.GeoDataFrame(geometry=keep_, crs=4326)
        u_ = g_.geometry.union_all() if hasattr(g_.geometry, "union_all") else g_.geometry.unary_union
        ok_land = all(u_.contains(Point(x, y)) for x, y in LAND_CHECK_POINTS["land"])
        ok_sea = not any(u_.contains(Point(x, y)) for x, y in LAND_CHECK_POINTS["sea"])
        if not (ok_land and ok_sea):
            if verbose:
                print("  land from coastline NOT used (sanity test failed: inland points not land or sea points land)")
            return None
        if verbose:
            print(f"  land_from_coastline                -> Land (shaded)               poly  {len(g_)} pieces, derived "
                  "from the coastline and the sea layers")
        return dict(name="land_from_coastline", file="(derived from coastline + sea layers)", kind="land", label="Land",
                    style=None, prio=None, geom="poly", gdf=g_, gdf_other=g_.iloc[0:0], pak_matched=False, derived=True)
    except Exception as e_:
        if verbose:
            print(f"  land from coastline not built ({type(e_).__name__}: {e_}); land not shaded")
        return None


def assign_zones(lat, lon, layers):
    """Maritime zone of each position (innermost zone wins) and whether it lies over Pakistan's ECS."""
    zone = pd.Series(pd.NA, index=lat.index, dtype="object")
    over_ecs = pd.Series(pd.NA, index=lat.index, dtype="boolean")
    on_land = pd.Series(False, index=lat.index)
    zl = [L for L in layers if L["prio"] and L["geom"] == "poly"]
    if not layers:
        return zone, over_ecs, on_land
    import geopandas as gpd
    has = lat.notna() & lon.notna()
    pts = gpd.GeoDataFrame({"i": lat.index[has]}, geometry=gpd.points_from_xy(lon[has], lat[has]), crs=4326)
    def inside(gdf):
        return set(gpd.sjoin(pts, gdf[["geometry"]], predicate="within", how="inner")["i"])
    land_poly = [L for L in layers if L["kind"] == "land" and L["geom"] == "poly" and not L.get("derived")]
    for L in land_poly:
        on_land.loc[list(inside(L["gdf"]))] = True
    coast = [L for L in layers if L["kind"] == "land" and L["geom"] == "line"]
    if not land_poly and coast:
        # Coastline given as LINES (e.g. Marine Regions 'World Countries Coasts'): a point is on land when it lies in
        # none of the sea polygons (internal waters, 12 nm, 24 nm, EEZ, ECS, high seas - Pakistan's and neighbours')
        # AND within COAST_LAND_CHECK_KM of the coastline (so gaps far offshore are never called land).
        sea = [g_ for L in layers if L["geom"] == "poly" and L["kind"] not in ("land", "other")
               for g_ in (L["gdf"], L["gdf_other"]) if len(g_)]
        try:
            if sea:
                import warnings
                in_sea = inside(pd.concat(sea)[["geometry"]])
                cand = pts[~pts["i"].isin(in_sea)]
                if len(cand):
                    cg_ = pd.concat([L["gdf"] for L in coast]).geometry
                    cl_ = cg_.union_all() if hasattr(cg_, "union_all") else cg_.unary_union
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")                  # geographic CRS: degrees -> km approximately
                        d_km = cand.geometry.distance(cl_).to_numpy() * 111.0
                    hit_ = list(cand.loc[d_km <= COAST_LAND_CHECK_KM, "i"])
                    if len(pts) >= 200 and len(hit_) > 0.05 * len(pts):  # safety: sea layers must reach the coast
                        print(f"   on-land check from coastline lines NOT used: {len(hit_)} of {len(pts)} positions "
                              "fell outside every sea polygon (sea layers probably do not reach the coast)")
                    else:
                        on_land.loc[hit_] = True
        except Exception as e_:                                       # never stop the analysis for this check
            print(f"   on-land check from coastline lines skipped ({e_})")
    if zl:
        zone.loc[has] = "Not in a mapped zone"
        for L in sorted(zl, key=lambda L: -L["prio"]):          # outermost first, inner zones overwrite
            zone.loc[list(inside(L["gdf"]))] = ZONE_LABELS[L["prio"]]
    ecs = [L for L in layers if L["kind"] == "ecs" and L["geom"] == "poly"]
    if ecs:
        over_ecs.loc[has] = False
        over_ecs.loc[list(inside(pd.concat([L["gdf"] for L in ecs])))] = True
    # beyond 200 nm: split into "over Pakistan's ECS" and "high seas beyond the ECS"
    beyond = zone.isin(["High seas", "Not in a mapped zone"])
    if ecs:
        zone.loc[beyond & over_ecs.fillna(False).astype(bool)] = ZONE_ECS
    zone.loc[zone == "High seas"] = ZONE_HIGH_SEAS
    # positions outside Pakistan's zones, the ECS and the high seas: inside a neighbouring country's EEZ?
    nb_ = [L["gdf_other"] for L in layers if L["kind"] == "eez" and L["geom"] == "poly" and len(L["gdf_other"])]
    rest_ = zone == "Not in a mapped zone"
    if nb_ and rest_.any():
        try:
            in_nb_ = inside(pd.concat(nb_)[["geometry"]])
            zone.loc[[i for i in in_nb_ if rest_.loc[i]]] = ZONE_OTHER_EEZ
        except Exception as e_:
            print(f"   neighbouring-EEZ check skipped ({e_})")
    zone.loc[on_land] = "On land"
    return zone, over_ecs, on_land


NEIGHBOUR_STYLE = dict(color="#c9c8c2", lw=0.6, ls="-")
LAND_COLOUR = "#ebe8e1"                     # light warm grey: land clearly different from the (white) sea
_GEO_CACHE = {}


def neighbour_eez_names(lat, lon, layers):
    """Names of the neighbouring countries whose EEZ contains these positions (for the M07 legend); [] if unknown."""
    try:
        import geopandas as gpd
        nb_ = [L["gdf_other"] for L in layers if L["kind"] == "eez" and L["geom"] == "poly" and len(L["gdf_other"])]
        ok_ = pd.Series(lat).notna() & pd.Series(lon).notna()
        if not nb_ or not ok_.any():
            return []
        g_ = pd.concat(nb_)
        col_ = next((c for c in ("TERRITORY1", "SOVEREIGN1", "territory1", "sovereign1", "GEONAME", "geoname", "NAME", "name")
                     if c in g_.columns), None)
        if col_ is None:
            return []
        pts_ = gpd.GeoDataFrame(geometry=gpd.points_from_xy(pd.Series(lon)[ok_], pd.Series(lat)[ok_]), crs=4326)
        j_ = gpd.sjoin(pts_, g_[[col_, "geometry"]], predicate="within", how="inner")
        return sorted(str(x).replace(" Exclusive Economic Zone", "") for x in j_[col_].dropna().unique())
    except Exception:
        return []


def _land_mask(layers):
    """Thin band (about 4 km) along the coast: zone outlines are not drawn inside it, so EEZ / internal-waters edges
    that run along the coastline (Indus delta creeks) do not appear as heavy black lines over the coast."""
    k_ = ("mask", id(layers))
    if k_ in _GEO_CACHE:
        return _GEO_CACHE[k_]
    m_ = None
    try:
        land_ = [L["gdf"] for L in layers if L["kind"] == "land" and len(L["gdf"])]
        if land_:
            gs_ = pd.concat([g_.geometry for g_ in land_])
            gs_ = gs_.clip_by_rect(*LAYER_BBOX) if hasattr(gs_, "clip_by_rect") else gs_
            gs_ = gs_[gs_.notna() & ~gs_.is_empty].simplify(0.003)
            u_ = gs_.union_all() if hasattr(gs_, "union_all") else gs_.unary_union
            m_ = u_.buffer(0.04, resolution=2)
    except Exception as e_:
        print(f"   coast band for zone outlines not built ({e_}); outlines drawn in full")
        m_ = None
    _GEO_CACHE[k_] = m_
    return m_


def _sea_union(layers):
    """Union of every sea polygon (Pakistan's and neighbours' zones, ECS, high seas), used to clip grid cells."""
    k_ = ("sea", id(layers))
    if k_ in _GEO_CACHE:
        return _GEO_CACHE[k_]
    u_ = None
    try:
        sea_ = [g_.geometry for L in layers if L["geom"] == "poly" and L["kind"] not in ("land", "other")
                for g_ in (L["gdf"], L["gdf_other"]) if len(g_)]
        if sea_:
            gs_ = pd.concat(sea_)
            gs_ = gs_[gs_.notna() & ~gs_.is_empty].buffer(0)
            u_ = gs_.union_all() if hasattr(gs_, "union_all") else gs_.unary_union
    except Exception as e_:
        print(f"   sea area for clipping grid cells not built ({e_})")
        u_ = None
    _GEO_CACHE[k_] = u_
    return u_


def _geom_to_path(geom):
    from matplotlib.path import Path as _MP
    from shapely.geometry.polygon import orient
    verts, codes = [], []
    def add_poly(p):
        p = orient(p, 1.0)                                  # exterior anticlockwise, holes clockwise (non-zero rule)
        for ring in [p.exterior, *p.interiors]:
            xy = np.asarray(ring.coords)
            if len(xy) < 4:
                continue
            verts.extend(xy.tolist()); codes.extend([_MP.MOVETO] + [_MP.LINETO] * (len(xy) - 2) + [_MP.CLOSEPOLY])
    def walk(g):
        if g.geom_type == "Polygon":
            add_poly(g)
        elif hasattr(g, "geoms"):
            for x in g.geoms:
                walk(x)
    walk(geom)
    return _MP(verts, codes) if verts else None


def clip_cells_to_sea(ax, layers):
    """Grid cells (pcolormesh) and their outlines are clipped so they never colour the land.
    With a land layer (LAND_SHP, or land derived from the coastline): cells are cut by the land polygons.
    Without one: cells are clipped to the union of the sea layers, skipped (cells drawn whole) if those layers miss
    more than 10 % of the cells with data. Skipped quietly if shapely is not available."""
    from matplotlib.collections import QuadMesh
    if not layers:                                   # no shapefiles: nothing to clip against
        return
    meshes = [c for c in ax.collections if (isinstance(c, QuadMesh) or getattr(c, "_grid_outline", False))
              and not getattr(c, "_sea_clipped", False)]
    if not meshes:
        return
    try:
        from shapely.geometry import box
        x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
        frame_ = box(min(x0, x1) - 1, min(y0, y1) - 1, max(x0, x1) + 1, max(y0, y1) + 1)
        land_ = [L["gdf"] for L in layers if L["kind"] == "land" and L["geom"] == "poly" and len(L["gdf"])]
        if land_:                                                   # sea = map frame minus land
            k_ = ("landu", id(layers))
            if k_ not in _GEO_CACHE:
                gs_ = pd.concat([g_.geometry for g_ in land_])
                gs_ = gs_[~(gs_.isna() | gs_.is_empty)].buffer(0)
                _GEO_CACHE[k_] = gs_.union_all() if hasattr(gs_, "union_all") else gs_.unary_union
            sea_ = frame_.difference(_GEO_CACHE[k_])
            check_share = False
        else:
            sea_ = _sea_union(layers)
            if sea_ is None or sea_.is_empty:
                return
            sea_ = sea_.intersection(frame_)
            check_share = True
        path_ = _geom_to_path(sea_)
        if path_ is None:
            return
        if check_share:
            try:
                from shapely import contains_xy as _cxy
                inside_ = lambda x, y: _cxy(sea_, x, y)
            except ImportError:                                     # shapely < 2
                from shapely.prepared import prep
                from shapely.geometry import Point
                pr_ = prep(sea_)
                inside_ = lambda x, y: np.array([pr_.contains(Point(a, b)) for a, b in zip(x, y)])
            for m_ in [c for c in meshes if isinstance(c, QuadMesh)]:
                C_ = m_.get_coordinates()
                ny_, nx_ = C_.shape[0] - 1, C_.shape[1] - 1
                A_ = np.ma.masked_invalid(np.ma.asarray(m_.get_array()).reshape(ny_, nx_))
                has_ = ~np.ma.getmaskarray(A_)
                if has_.sum() == 0:
                    continue
                # a coastal cell has its centre on land but its sea side in the sea: test 5 x 5 points in each cell
                touch_ = np.zeros(int(has_.sum()), bool)
                x0_, y0_ = C_[:-1, :-1, 0][has_], C_[:-1, :-1, 1][has_]
                x1_, y1_ = C_[1:, 1:, 0][has_], C_[1:, 1:, 1][has_]
                for fx_ in (0.1, 0.3, 0.5, 0.7, 0.9):
                    for fy_ in (0.1, 0.3, 0.5, 0.7, 0.9):
                        touch_ |= np.asarray(inside_(x0_ + fx_ * (x1_ - x0_), y0_ + fy_ * (y1_ - y0_)), bool)
                share_ = float(touch_.mean())
                if share_ < 0.9:
                    print(f"   grid cells not clipped to the sea: only {100 * share_:.0f}% of cells with data touch the sea layers")
                    return
        for m_ in meshes:
            m_.set_clip_path(path_, ax.transData); m_._sea_clipped = True
    except Exception as e_:
        print(f"   grid cells not clipped to the sea ({type(e_).__name__}: {e_})")


def count_norm(Z):
    """Log colour scale for count maps (records, fishing days, sets, fish measured): cells with a few records stay
    visible next to the busiest cells (a linear scale makes them almost white)."""
    from matplotlib.colors import LogNorm
    vmax_ = float(np.nanmax(Z)) if np.isfinite(np.asarray(Z, float)).any() else 10.0
    return LogNorm(vmin=1, vmax=max(vmax_, 10.0))


def format_count_colorbar(cb):
    """Plain numbers (1, 10, 100, 1000) on a log colour bar instead of 10^0, 10^1 ..."""
    from matplotlib.ticker import FuncFormatter
    cb.ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _p: f"{v:,.0f}"))
    cb.ax.yaxis.set_minor_formatter(FuncFormatter(lambda v, _p: ""))


def grid_mesh(ax, lons, lats, Z, deg, cmap=None, norm=None, vmin=None, vmax=None, zorder=2, edge="white", lw=0.5):
    """
    Grid-cell map layer (IOTC-style cells): pcolormesh of Z (rows = lats, columns = lons, NaN = no data) with thin
    white outlines around the cells WITH data only (empty cells stay fully transparent: no grid drawn over the sea
    or the high seas where nothing was observed). Returns the mesh (for the colour bar).
    """
    from matplotlib.collections import PolyCollection
    X = np.append(lons, lons[-1] + deg); Y = np.append(lats, lats[-1] + deg)
    Zm = np.ma.masked_invalid(np.asarray(Z, float))
    kw_ = dict(norm=norm) if norm is not None else dict(vmin=vmin, vmax=vmax)
    m = ax.pcolormesh(X, Y, Zm, cmap=cmap, edgecolor="none", linewidth=0, zorder=zorder, **kw_)
    ii, jj = np.where(~np.ma.getmaskarray(Zm))
    if len(ii) and edge:
        polys = [[(X[j], Y[i]), (X[j + 1], Y[i]), (X[j + 1], Y[i + 1]), (X[j], Y[i + 1])] for i, j in zip(ii, jj)]
        pc = PolyCollection(polys, facecolor="none", edgecolor=edge, linewidth=lw, zorder=zorder + 0.01)
        pc._grid_outline = True
        ax.add_collection(pc)
    return m


def draw_layers(ax, layers, top=False):
    """
    Draw every layer:
      high seas       light grey fill            ECS          light violet fill + dash-dot limit
      internal waters light blue fill            12 nm        thin solid line      24 nm  dotted line
      EEZ             dashed black limit         boundaries   Pakistan dark, neighbours light grey
      land            grey fill                  other files  thin grey outline (file name in legend)
    top=True redraws land only (above grid cells). Returns legend handles (one per label).
    """
    from matplotlib.patches import Patch
    handles, seen, geo_ = [], set(), {}
    cur_ = []                                        # geometries of the layer being drawn (legend: visible layers only)
    def add(h):
        geo_.setdefault(h.get_label(), []).extend(cur_)
        if h.get_label() not in seen:
            handles.append(h); seen.add(h.get_label())
    mask_ = _land_mask(layers)
    def outline(g, geom, trim=False):
        o_ = g.boundary if geom == "poly" else g
        if trim and mask_ is not None:               # zone edges along the coastline: not drawn (the coast is)
            try:
                o_ = o_.difference(mask_)
                o_ = o_[~(o_.isna() | o_.is_empty)]
            except Exception:
                pass
        return o_
    order = {"high_seas": 0, "ecs": 1, "internal_waters": 2, "land": 3, "eez": 4, "eez_boundaries": 5,
             "ecs_boundaries": 6, "cz_24nm": 7, "ts_12nm": 8, "other": 9}
    for L in sorted(layers, key=lambda L: order.get(L["kind"], 9)):
        g, oth, kind, geom = L["gdf"], L["gdf_other"], L["kind"], L["geom"]
        cur_[:] = [x for x in (g, oth) if len(x)]
        if kind == "land":
            if geom == "poly":
                g.plot(ax=ax, color=LAND_COLOUR, edgecolor="none" if L.get("derived") else "#8a8984",
                       linewidth=0.6, zorder=6 if top else 1)
                add(Patch(facecolor=LAND_COLOUR, edgecolor="#8a8984", label="Land"))
            else:                                    # coastline given as lines (no land fill)
                g.plot(ax=ax, color="#8a8984", linewidth=0.6, zorder=6 if top else 1)
                add(plt.Line2D([], [], color="#8a8984", lw=0.8, label="Coastline"))
            continue
        if top:
            continue
        st = L["style"] or dict(color="#8a8984", lw=0.6, ls="-")
        trim_ = kind in ("eez", "internal_waters", "ts_12nm", "cz_24nm", "eez_boundaries")
        if kind in ("eez_boundaries", "ecs_boundaries") and any(
                L2["kind"] == kind.split("_")[0] and L2["geom"] == "poly" and len(L2["gdf"]) for L2 in layers):
            g = g.iloc[0:0]                                # Pakistan's limit already drawn from the polygon layer
        if len(oth):                                       # neighbouring countries, for context
            cur_[:] = [oth]
            outline(oth, geom, trim_).plot(ax=ax, color=NEIGHBOUR_STYLE["color"], linewidth=NEIGHBOUR_STYLE["lw"], zorder=0.9)
            add(plt.Line2D([], [], color=NEIGHBOUR_STYLE["color"], lw=NEIGHBOUR_STYLE["lw"], label="Neighbouring countries' zones"))
        cur_[:] = [g] if len(g) else []
        if kind == "high_seas":
            if geom == "poly":
                g.plot(ax=ax, color="#f1f0ec", edgecolor="none", zorder=0.5)
            add(Patch(facecolor="#f1f0ec", label="High seas"))
            continue
        if kind == "ecs" and geom == "poly":
            g.plot(ax=ax, color="#6250d6", alpha=0.08, edgecolor="none", zorder=0.6)
            add(Patch(facecolor="#6250d6", alpha=0.25, label="Extended continental shelf (ECS)"))
        if kind == "internal_waters" and geom == "poly":
            g.plot(ax=ax, color="#dce9f8", edgecolor="none", zorder=0.7)
        if not len(g):
            pass
        elif geom == "point":
            g.plot(ax=ax, color=st["color"], markersize=5, zorder=4)
        else:
            outline(g, geom, trim_).plot(ax=ax, color=st["color"], linewidth=st["lw"], linestyle=st["ls"], zorder=4)
        add(plt.Line2D([], [], color=st["color"], lw=st["lw"], ls=st["ls"],
                       label=L["label"] if kind != "ecs" else "ECS limit"))
    for h_ in handles:
        h_._layer_geoms = geo_.get(h_.get_label(), [])
    if top:
        clip_cells_to_sea(ax, layers)                # grid maps: cells on the coast do not colour the land
    return handles


def base_map(layers, xlim, ylim, title, ax=None, figsize=(7.5, 6)):
    fig = None
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    ax.layer_handles = draw_layers(ax, layers)
    ax.set_xlim(xlim); ax.set_ylim(ylim); ax.set_aspect(1 / np.cos(np.radians(np.mean(ylim))))
    ax.set_title(title)                      # kept for the caption log; removed from the saved map (fig_style)
    style_map_axes(ax)                       # 62°E / 24°N ticks, dotted graticule
    ax._place_labels = PLACE_LABELS          # country / sea names, placed by fig_style where they hide no data
    return fig, ax


def add_locator_inset(ax, xlim, ylim, size=0.3):
    """Small locator map of the western Indian Ocean in a free corner of the map, with the study area outlined.
    Needs geopandas and a land layer (LAND_SHP, e.g. Natural Earth ne_10m_land.shp); otherwise skipped with a note."""
    if not LAND_SHP:
        print("   locator inset skipped: set LAND_SHP (Natural Earth land) in cbop_config.py to add it")
        return None
    try:
        import geopandas as gpd
        land = gpd.read_file(LAND_SHP, bbox=(25, -40, 110, 32))
    except Exception as e:
        print(f"   locator inset skipped ({type(e).__name__}: {e})")
        return None
    from matplotlib.patches import Rectangle as _R
    fig_ = ax.figure; fig_.canvas.draw(); r_ = fig_.canvas.get_renderer()
    P = fig_style._data_xy(ax, r_); axb = ax.get_window_extent(r_)
    best, h_ = None, size * 0.95
    for x0, y0 in [(1 - size - 0.01, 1 - h_ - 0.01), (0.01, 1 - h_ - 0.01), (1 - size - 0.01, 0.01), (0.01, 0.01)]:
        bx0, by0 = axb.x0 + x0 * axb.width, axb.y0 + y0 * axb.height
        bx1, by1 = bx0 + size * axb.width, by0 + h_ * axb.height
        n_ = int(((P[:, 0] > bx0) & (P[:, 0] < bx1) & (P[:, 1] > by0) & (P[:, 1] < by1)).sum()) if len(P) else 0
        if best is None or n_ < best[0]:
            best = (n_, x0, y0)
    ins = ax.inset_axes([best[1], best[2], size, h_], zorder=8)
    ins.set_facecolor("#eef4fa")
    land.plot(ax=ins, color="#d9d8d3", edgecolor="#8a8984", lw=0.25)
    ins.add_patch(_R((xlim[0], ylim[0]), xlim[1] - xlim[0], ylim[1] - ylim[0], fill=False, ec="#d62728", lw=1.2, zorder=5))
    ins.set_xlim(30, 105); ins.set_ylim(-35, 30); ins.set_aspect("equal")
    ins.text(72, -12, "Indian\nOcean", fontsize=6.5, style="italic", color="#7f9fbf", ha="center", va="center")
    ins.set_xticks([]); ins.set_yticks([])
    for sp_ in ins.spines.values():
        sp_.set_visible(True); sp_.set_color("#8a8984"); sp_.set_linewidth(0.6)
    ins._is_inset = True
    return ins


# Place names on the maps: (text, kind, candidate positions lon/lat). fig_style puts each name at the first candidate
# inside the map where it covers no data (cells, points, pies) - or leaves it out. Land names in capitals, seas italic.
PLACE_LABELS = [("PAKISTAN", "land", [(65.0, 25.75), (64.0, 25.7), (66.2, 25.8), (63.2, 25.65)]),
                ("IRAN", "land", [(60.4, 26.3), (60.6, 25.8), (61.0, 26.5)]),
                ("INDIA", "land", [(69.6, 23.6), (69.5, 24.4), (70.5, 23.0), (70.0, 22.4)]),
                ("OMAN", "land", [(58.3, 22.5), (58.6, 21.5)]),
                ("Arabian Sea", "sea", [(64.6, 18.6), (66.6, 18.8), (63.0, 18.5), (67.5, 19.6), (64.0, 19.5), (66.5, 20.3)]),
                ("Gulf of Oman", "sea", [(58.8, 24.6), (59.3, 24.3)])]


LAYER_SOURCE = "Maritime zones (VLIZ Marine Regions)"


def layer_legend(ax, where="below", fig=None, y=-0.075):
    """
    Legend of map layers, never over the map:
      where="below"  under the map (single map)            where="right"  right of the map (when a second legend
      fig=<Figure>   one figure-level legend under all       is already below, e.g. C_M09)
                     panels (multi-panel maps: M06, C_M10)
    """
    h = getattr(ax, "layer_handles", [])
    if not h:
        return None
    labs_ = {x.get_label() for x in h}                     # same line drawn twice under two names: keep one entry
    drop_ = {"EEZ boundary"} if "EEZ (200 nm)" in labs_ else set()
    drop_ |= {"ECS boundary"} if "ECS limit" in labs_ else set()
    h = [x for x in h if x.get_label() not in drop_]
    h = [x for x in h if _visible_in(ax, x)]              # only layers that appear in this map's extent
    # compact legend (7 Dec 2026): land and coastline are self-evident on the map; the ECS fill and its limit are one
    # entry (violet fill with the dash-dot edge), so the legend is short enough to sit inside the map
    try:
        from matplotlib.patches import Patch
        lim_ = next((x for x in h if x.get_label() == "ECS limit"), None)
        out_ = []
        for x in h:
            lb_ = x.get_label()
            if lb_ in ("Land", "Coastline", "ECS limit"):
                continue
            if lb_.startswith("Extended continental shelf") and lim_ is not None:
                x = Patch(facecolor=x.get_facecolor(), edgecolor=lim_.get_color(), linestyle="-.", linewidth=1.1,
                          label="Extended continental shelf (ECS)")
            out_.append(x)
        h = out_ or h
    except Exception:
        pass
    if not h:
        return None
    kw = dict(handles=h, frameon=False, fontsize=7, title=LAYER_SOURCE, title_fontsize=7)
    if fig is not None:                                   # multi-panel maps: one row-pair under all panels
        kw.update(fontsize=8.5, title_fontsize=8.5)       # readable when the figure is reduced to page width
        lg_ = fig.legend(loc="lower center", bbox_to_anchor=(0.5, -0.01), ncol=4, **kw)
        lg_._keep_outside = True
        return lg_
    if where == "right":
        return ax.add_artist(ax.legend(loc="upper left", bbox_to_anchor=(1.02, 0.42), ncol=1, **kw))
    kw.update(frameon=True, facecolor="white", edgecolor="#d0d0d0", framealpha=0.92)   # boxed: reads as a map key
    return ax.add_artist(ax.legend(loc="upper center", bbox_to_anchor=(0.5, y), ncol=2, **kw))


def _visible_in(ax, handle):
    """True if any geometry behind a legend entry lies inside the axes extent (True when unknown)."""
    gs_ = getattr(handle, "_layer_geoms", None)
    if not gs_:
        return True
    try:
        from shapely.geometry import box
        x0, x1 = sorted(ax.get_xlim()); y0, y1 = sorted(ax.get_ylim())
        b_ = box(x0, y0, x1, y1)
        return any(bool(g_.intersects(b_).any()) for g_ in gs_)
    except Exception:
        return True


def map_extent(lat, lon, layers=None, pad=0.3):
    """Map area = fishing positions + Pakistan's EEZ/ECS limits (so the outer limits are never cut off)."""
    lat, lon = pd.Series(lat).dropna(), pd.Series(lon).dropna()
    if MAP_EXTENT:                                   # one fixed area for every map (thesis: maps directly comparable)
        xlim, ylim = tuple(MAP_EXTENT[0]), tuple(MAP_EXTENT[1])
        if len(lon):
            lo_, la_ = lon.reindex(lat.index), lat
            outside = int((~(lo_.between(*xlim) & la_.between(*ylim))).sum())
            if outside:
                print(f"  map area {xlim[0]:.0f}-{xlim[1]:.0f} °E, {ylim[0]:.0f}-{ylim[1]:.0f} °N: {outside} positions fall "
                      "outside it (stray GPS values; listed in QC_02e)")
        return xlim, ylim
    q = MAP_POS_QUANTILE
    x0, x1 = (lon.quantile(q), lon.quantile(1 - q)) if len(lon) else REGION_LON
    y0, y1 = (lat.quantile(q), lat.quantile(1 - q)) if len(lat) else REGION_LAT
    for L in layers or []:
        zone_kinds = ("eez", "eez_boundaries", "ecs", "ecs_boundaries", "cz_24nm", "ts_12nm", "internal_waters")
        if L["kind"] in zone_kinds and len(L["gdf"]):
            if not L.get("pak_matched", False):
                continue      # no Pakistan features identified: a whole-region layer must not set the extent
            bx0, by0, bx1, by1 = L["gdf"].total_bounds
            x0, y0, x1, y1 = min(x0, bx0), min(y0, by0), max(x1, bx1), max(y1, by1)
    x0, y0 = max(x0, LAYER_BBOX[0]), max(y0, LAYER_BBOX[1])
    x1, y1 = min(x1, LAYER_BBOX[2]), min(y1, LAYER_BBOX[3])
    xlim = (np.floor(x0 - pad), np.ceil(x1 + pad))
    ylim = (np.floor(y0 - pad), max(np.ceil(y1 + pad), 25.8))
    if len(lon):
        lo_, la_ = lon.reindex(lat.index), lat
        outside = int((~(lo_.between(*xlim) & la_.between(*ylim))).sum())
        if outside:
            print(f"  map area {xlim[0]:.0f}-{xlim[1]:.0f} °E, {ylim[0]:.0f}-{ylim[1]:.0f} °N: {outside} positions fall outside "
                  f"it (stray GPS values; listed in QC_02e)")
    return xlim, ylim


# Published growth (verified against the papers, straight FL). Used as published (the analysis is in FL).
LIT_GROWTH_SFL = {"Farley et al. (2023), IOTC otoliths": (169.8, 0.35),
                  "Kaymaram et al. (2014), Oman Sea": (183.3, 0.45),
                  "Hashemi et al. (2020), Oman Sea": (171.0, 0.54)}
LIT_GROWTH = {k_: (float(L_), K_) for k_, (L_, K_) in LIT_GROWTH_SFL.items()}   # Linf FL, as published

# Which growth feeds mortality (09) and the Froese indicators (10):
#   "published"  (DEFAULT, decided 24 Nov 2026) -> PUBLISHED_GROWTH_MAIN (Farley et al. 2023, below; Linf in FL as published).
#                 Reason: K is not identifiable from the observer length frequencies (run D jumps between Rn peaks:
#                 K 0.43 with Linf 177 SFL, 1.13 with Linf 189 CFL in the curved-length run; bootstrap and jackknife K 0.21-1.37). Hashemi et al. (2020)
#                 and ELEFAN run D are sensitivity rows in 09 and 10.
#   "linf_fixed" -> ELEFAN run D: Linf fixed at 177 cm FL, K estimated from the observer data.
#   "free"       -> ELEFAN run A: Linf and K both estimated.
GROWTH_FOR_DOWNSTREAM = "published"
# MAIN growth (changed 2 Dec 2026 after the scientific review): Farley et al. (2023), otolith-based growth for Indian Ocean
# yellowfin (IOTC-2023-WPTT25-20), the biological study behind the growth of the 2024 IOTC stock assessment. This keeps
# ages, mortality and indicators comparable with IOTC advice. The Oman Sea length-based curves (Kaymaram 2014,
# Hashemi 2020) are regional sensitivity runs. To go back to the regional curve as main, set
# PUBLISHED_GROWTH_MAIN = "Kaymaram et al. (2014), Oman Sea".
PUBLISHED_GROWTH_MAIN = "Farley et al. (2023), IOTC otoliths"

# Natural mortality, MAIN (changed 2 Dec 2026): the M-at-age prepared for the 2024 IOTC yellowfin assessment
# (Artetxe-Arrate et al. 2024, IOTC-2024-WPTT26(DP)-09): composite M = 0.45 /yr (Hamel & Cope 2022 longevity and growth
# estimators, Then et al. 2015), spread over age with the Lorenzen (2005) method, Farley et al. (2023) growth, maximum
# age 11.7 yr. Values per year at the end of each year of age (first value: age 0.25). Each fish gets M at its age from
# Farley et al. (2023) growth; the catch-curve M is the catch-weighted mean over the descending-limb fish.
# M_MAIN = "IOTC2024" (default) or "Then2015" (one value from growth, the earlier main method; kept as sensitivity).
M_AT_AGE_IOTC2024 = {0.25: 1.301, 1: 0.813, 2: 0.601, 3: 0.508, 4: 0.459, 5: 0.429, 6: 0.411, 7: 0.399, 8: 0.391,
                     9: 0.385, 10: 0.381, 11: 0.379, 12: 0.377}
M_COMPOSITE_IOTC2024 = 0.45          # adult (age-independent) value, used for M/K in Lopt (script 10)
M_SOURCE_IOTC2024 = "IOTC 2024 M-at-age (Artetxe-Arrate et al. 2024, Lorenzen)"
M_MAIN = "IOTC2024"


def m_then(Linf, K):
    """Then et al. (2015) M from Linf (FL, the length type of Then's data set) and K."""
    return 4.118 * K ** 0.73 * float(Linf) ** -0.33


def m_iotc2024_at_length(L):
    """M (per year) of fish of fork length L (cm FL) from the IOTC 2024 M-at-age and Farley et al. (2023) growth."""
    Li_, Ki_, t0_ = 169.8, 0.35, -0.30
    L_ = np.minimum(np.asarray(L, float), 0.999 * Li_)
    age_ = t0_ - np.log(1 - L_ / Li_) / Ki_
    a_, m_ = np.array(list(M_AT_AGE_IOTC2024)), np.array(list(M_AT_AGE_IOTC2024.values()))
    return np.interp(age_, a_, m_)          # ages < 0.25 take the age-0.25 value, ages > 12 the age-12 value


def m_for_lopt(Linf, K, main=True):
    """M used in M/K for Lopt (script 10): IOTC composite adult M for the main run, Then et al. (2015) otherwise."""
    return M_COMPOSITE_IOTC2024 if (main and M_MAIN == "IOTC2024") else m_then(Linf, K)

# Age of each fish (script 07b, cohort slicing): a = t0 - ln(1 - L/Linf) / K on FL.
# t0: as published (Kaymaram et al. 2014: -0.184; Hashemi et al. 2020: -0.18; same values as script 11); None would
# use the Pauly (1979) equation. Farley et al. (2023) = otolith-based (daily and annual increments) von Bertalanffy fit for Indian Ocean
# yellowfin presented to the IOTC Working Party on Tropical Tunas (IOTC-2023-WPTT25-20, Table 2: Linf 169.8 cm FL,
# k 0.35 /yr, a0 -0.30 yr; their 2-stage VB fitted fish < 55 cm slightly better).
AGE_GROWTH_SFL = {                                  # name: (Linf SFL, K, t0; None = Pauly 1979)
    "Kaymaram et al. (2014), Oman Sea": (183.3, 0.45, -0.184),
    "Hashemi et al. (2020), Oman Sea": (171.0, 0.54, -0.18),
    "Farley et al. (2023), IOTC otoliths": (169.8, 0.35, -0.30),
}
AGE_GROWTH_MAIN = PUBLISHED_GROWTH_MAIN              # same growth as mortality (09) and indicators (10)
AGE_PLUS = 4                                         # age classes 0, 1, 2, 3, 4+ (years)


def get_growth():
    """(Linf in cm FL, K, description) following GROWTH_FOR_DOWNSTREAM.
    For the ELEFAN options it reads script 07's outputs and falls back to the provisional LINF, K above."""
    if GROWTH_FOR_DOWNSTREAM == "published":
        Li_, Ki_ = LIT_GROWTH[PUBLISHED_GROWTH_MAIN]
        return Li_, Ki_, f"{PUBLISHED_GROWTH_MAIN} (Linf {Li_:.1f} cm FL)"
    g00, g01 = TAB_DIR / "G00_vbgm_main_parameters.csv", TAB_DIR / "G01_vbgm_all_runs.csv"
    if GROWTH_FOR_DOWNSTREAM == "linf_fixed" and g01.exists():
        a = pd.read_csv(g01); d = a[(a["run"] == "D") & a["K"].notna()]
        if len(d):
            return float(d["Linf"].iloc[0]), float(d["K"].iloc[0]), "ELEFAN run D (Linf fixed)"
    if g00.exists():
        p = pd.read_csv(g00).iloc[0]
        return float(p["Linf"]), float(p["K"]), "ELEFAN run A (Linf and K estimated)"
    return LINF, K, "PROVISIONAL config values - run 07 first"


def get_elefan_run(run_="D", plausible_only=True):
    """(Linf cm FL, K) of an ELEFAN run from script 07's G01 table, or (None, None) if not available."""
    g01 = TAB_DIR / "G01_vbgm_all_runs.csv"
    if not g01.exists():
        return None, None
    a_ = pd.read_csv(g01)
    r_ = a_[(a_["run"] == run_) & a_["K"].notna()]
    if plausible_only and "plausible" in r_.columns:
        r_ = r_[~r_["plausible"].astype(str).str.startswith("NO")]
    return (float(r_["Linf"].iloc[0]), float(r_["K"].iloc[0])) if len(r_) else (None, None)


def get_elefan_sensitivity():
    """First plausible ELEFAN run (D = Linf fixed, then A = Linf and K estimated): (label, Linf cm FL, K) or (None, None, None).
    Implausible runs (K > K_MAX_PLAUSIBLE or phi_prime outside PHI_PRIME_PLAUSIBLE_SFL) are never used downstream."""
    for run_, lab_ in (("D", "ELEFAN run D (07, Linf fixed)"), ("A", "ELEFAN run A (07, Linf and K estimated)")):
        L_, K_ = get_elefan_run(run_)
        if L_:
            return lab_, L_, K_
    return None, None, None


def load_all():
    return pd.read_pickle(CLEAN_ALL)


def load_clean():
    rec = pd.read_pickle(CLEAN_RECORDS)
    lng = pd.read_pickle(CLEAN_LENGTHS)
    for d_ in (rec, lng):                      # clean files from an older script 01: no uncertain-position flag
        if "flag_pos_uncertain" not in d_:
            d_["flag_pos_uncertain"] = False
    if "w_catch" not in lng:                   # older script 01: fall back to record-level raising
        print("NOTE: clean lengths have no w_catch column - rerun script 01. Using record-level raising.")
        lng["w_catch"] = lng["raise_w"]
        lng["w_catch_capped"] = lng["raise_w"]
        lng["w_catch_alt"] = lng["raise_w"]
    lng["w_main"] = lng["w_catch"] if WEIGHTING_MAIN == "catch" else 1.0
    return rec, lng


_UNIT_TXT = {"record": "record", "vessel_day": "vessel-day"}
WEIGHT_LABEL = (f"catch-weighted (raised to {_UNIT_TXT[RAISE_UNIT]} and stratum catch of the observed vessels; not raised to the fleet)" if WEIGHTING_MAIN == "catch"
                else "unweighted (each measured fish once)")
OTHER_LABEL = ("unweighted (each measured fish once)" if WEIGHTING_MAIN == "catch"
               else f"catch-weighted (raised to {_UNIT_TXT[RAISE_UNIT]} and stratum catch)")
ALT_UNIT = "vessel_day" if RAISE_UNIT == "record" else "record"
ALT_LABEL = f"catch-weighted, raised to {_UNIT_TXT[ALT_UNIT]} instead (sensitivity)"


def wmean(x, w):
    x = np.asarray(x, float); w = np.asarray(w, float)
    ok = np.isfinite(x) & np.isfinite(w)
    return float(np.sum(x[ok] * w[ok]) / np.sum(w[ok])) if ok.any() and np.sum(w[ok]) > 0 else np.nan


def wquantile(x, w, q):
    """Weighted quantile(s) (q in 0-1), linear interpolation on the cumulative weight."""
    x = np.asarray(x, float); w = np.asarray(w, float)
    ok = np.isfinite(x) & np.isfinite(w) & (w > 0)
    x, w = x[ok], w[ok]
    if not len(x):
        return np.full(np.size(q), np.nan) if np.ndim(q) else np.nan
    o = np.argsort(x); x, w = x[o], w[o]
    c = (np.cumsum(w) - 0.5 * w) / w.sum()
    return np.interp(q, c, x)


def pct_below_by(d, by, l50=None):
    """% of fish below L50 per group, with the main weighting (column w_main from load_clean)."""
    l50 = L50 if l50 is None else l50
    return d.groupby(by)[["FL_cm", "w_main"]].apply(lambda g: wshare(g["FL_cm"].to_numpy() < l50, g["w_main"].to_numpy()))


def wshare(mask, w):
    """Weighted percentage of fish where mask is True."""
    m = np.asarray(mask, bool); w = np.asarray(w, float)
    return float(100 * w[m].sum() / w.sum()) if w.sum() > 0 else np.nan


# ------------------------------------------------------------------ linear models (NumPy / SciPy only)
# Used by script 05 (length model) and script 12 (standardised CPUE). Categorical factors are dummy-coded with the
# most common level as reference; standard errors are clustered by vessel (CR1), as in T09c.
def glm_design(d, factors, numeric=()):
    """Design matrix with intercept. Returns X, column names and {term: column indices}."""
    cols, names, terms = [np.ones(len(d))], ["intercept"], {}
    for f in factors:
        v = d[f].astype(str).fillna("missing")
        ref = v.value_counts().index[0]
        lev = [l_ for l_ in sorted(v.unique()) if l_ != ref]
        start = len(names)
        for l_ in lev:
            cols.append((v == l_).to_numpy(float)); names.append(f"{f}[{l_}]")
        terms[f] = list(range(start, len(names)))
    for f in numeric:
        cols.append(d[f].to_numpy(float)); names.append(f); terms[f] = [len(names) - 1]
    return np.column_stack(cols), names, terms


def wls_cluster(X, y, w, clusters, ridge=0.0):
    """Weighted least squares with cluster-robust (CR1) covariance. Returns dict(beta, V, sse, G, n, resid)."""
    X = np.asarray(X, float); y = np.asarray(y, float); w = np.asarray(w, float)
    bad = ~(np.isfinite(y) & np.isfinite(w) & (w > 0) & np.isfinite(X).all(axis=1))
    if bad.any():
        raise ValueError(f"wls_cluster: {int(bad.sum())} of {len(y)} rows have a missing/invalid value or weight "
                         f"(y: {int((~np.isfinite(y)).sum())}, weight: {int((~(np.isfinite(w) & (w > 0))).sum())}, "
                         f"X: {int((~np.isfinite(X).all(axis=1)).sum())}); remove them before fitting")
    w = w / np.mean(w)
    sw = np.sqrt(w)
    Xw, yw = X * sw[:, None], y * sw
    XtX = Xw.T @ Xw + ridge * np.eye(X.shape[1])
    XtX_inv = np.linalg.pinv(XtX)
    beta = XtX_inv @ Xw.T @ yw
    e = yw - Xw @ beta
    g = pd.Series(clusters).astype(str).to_numpy()
    groups = pd.unique(g); G = len(groups); n, k = X.shape
    meat = np.zeros((k, k))
    for gg in groups:
        m = g == gg
        s = Xw[m].T @ e[m]
        meat += np.outer(s, s)
    adj = (G / (G - 1)) * ((n - 1) / max(n - k, 1)) if G > 1 else np.nan
    V = XtX_inv @ meat @ XtX_inv * adj
    return {"beta": beta, "V": V, "sse": float(e @ e), "G": G, "n": n, "resid": y - X @ beta}


def wild_cluster_boot_p(X, y, w, clusters, j, B=9999, seed=2026, batch=400):
    """Wild cluster restricted bootstrap (WCR) p-value for H0: beta_j = 0 in weighted least squares with CR1 standard
    errors (Cameron, Gelbach & Miller 2008; MacKinnon & Webb 2017). Webb six-point weights, recommended with few
    clusters (here about 27 vessels), where the CR1 t-test tends to give p-values that are too small.
    Returns (p, t_observed, B)."""
    X = np.asarray(X, float); y = np.asarray(y, float); w = np.asarray(w, float)
    w = w / np.mean(w); sw = np.sqrt(w)
    Xw, yw = X * sw[:, None], y * sw
    g = pd.Series(clusters).astype(str).to_numpy()
    groups, gi = np.unique(g, return_inverse=True); G = len(groups); n, k = X.shape
    XtX_inv = np.linalg.pinv(Xw.T @ Xw)
    A = XtX_inv @ Xw.T                                     # beta = A @ yw
    adj = (G / (G - 1)) * ((n - 1) / max(n - k, 1))
    def t_stats(Yw):                                       # Yw: n x m  ->  t of coefficient j for each column
        Bt = A @ Yw; E = Yw - Xw @ Bt
        S = np.zeros((G, k, Yw.shape[1]))                  # cluster scores X_g' e_g
        for c in range(G):
            m = gi == c
            S[c] = Xw[m].T @ E[m]
        v = (XtX_inv[j] @ S)                               # G x m: row j of (X'X)^-1 times scores
        se = np.sqrt(adj * (v ** 2).sum(axis=0))
        return Bt[j] / se
    t_obs = float(t_stats(yw[:, None])[0])
    keep = [c for c in range(k) if c != j]                  # restricted model (beta_j = 0)
    br = np.linalg.pinv(Xw[:, keep].T @ Xw[:, keep]) @ Xw[:, keep].T @ yw
    fit_r = Xw[:, keep] @ br; e_r = yw - fit_r
    rng_ = np.random.default_rng(seed)
    webb = np.array([-np.sqrt(1.5), -1.0, -np.sqrt(0.5), np.sqrt(0.5), 1.0, np.sqrt(1.5)])
    exceed, done = 0, 0
    while done < B:
        m_ = min(batch, B - done)
        v_ = webb[rng_.integers(0, 6, size=(G, m_))][gi]   # n x m: one weight per cluster and draw
        ts = t_stats(fit_r[:, None] + e_r[:, None] * v_)
        exceed += int((np.abs(ts) >= abs(t_obs)).sum()); done += m_
    return (exceed + 1) / (B + 1), t_obs, B


def wald_term(fit, idx):
    """Cluster-robust Wald F test that all coefficients in idx are zero: F, df1, df2, p."""
    b = fit["beta"][idx]; V = fit["V"][np.ix_(idx, idx)]
    q = len(idx)
    if q == 0 or fit["G"] < 2:
        return np.nan, q, np.nan, np.nan
    F = float(b @ np.linalg.pinv(V) @ b) / q
    df2 = fit["G"] - 1
    return F, q, df2, float(stats_sf_f(F, q, df2))


def stats_sf_f(F, d1, d2):
    from scipy import stats as _st
    return _st.f.sf(F, d1, d2)


def adjusted_means(d, factors, numeric, fit, term, w):
    """Model-adjusted (marginal) mean for each level of `term`: every record is predicted with `term` set to that
    level and the predictions averaged with weights w. SE by the delta method from the clustered covariance."""
    from scipy import stats as _st
    out = []
    w = np.asarray(w, float)
    for lev in sorted(d[term].astype(str).unique()):
        d2 = d.copy(); d2[term] = lev
        X2, _, _ = glm_design_like(d2, d, factors, numeric)
        a = (X2 * (w / w.sum())[:, None]).sum(axis=0)
        est = float(a @ fit["beta"]); se = float(np.sqrt(max(a @ fit["V"] @ a, 0)))
        t_ = _st.t.ppf(0.975, max(fit["G"] - 1, 1))
        out.append({"level": lev, "adjusted_mean": est, "SE": se, "CI95_low": est - t_ * se, "CI95_high": est + t_ * se})
    return pd.DataFrame(out)


def glm_design_like(d_new, d_ref, factors, numeric=()):
    """Design matrix for d_new using the levels and reference levels of d_ref (for predictions)."""
    cols, names = [np.ones(len(d_new))], ["intercept"]
    for f in factors:
        vref = d_ref[f].astype(str).fillna("missing")
        ref = vref.value_counts().index[0]
        lev = [l_ for l_ in sorted(vref.unique()) if l_ != ref]
        v = d_new[f].astype(str).fillna("missing")
        for l_ in lev:
            cols.append((v == l_).to_numpy(float)); names.append(f"{f}[{l_}]")
    for f in numeric:
        cols.append(d_new[f].to_numpy(float)); names.append(f)
    return np.column_stack(cols), names, None


def logit_irls(X, y, w=None, ridge=1e-3, maxit=100, tol=1e-8):
    """Logistic regression by iteratively reweighted least squares with a small ridge penalty (avoids divergence
    when a vessel or cell has only positive or only zero sets). Returns coefficients."""
    w = np.ones(len(y)) if w is None else np.asarray(w, float)
    beta = np.zeros(X.shape[1])
    P = ridge * np.eye(X.shape[1]); P[0, 0] = 0
    for _ in range(maxit):
        eta = np.clip(X @ beta, -30, 30)
        p = 1 / (1 + np.exp(-eta))
        W = w * p * (1 - p) + 1e-12
        z = eta + (y - p) / (p * (1 - p) + 1e-12)
        XtW = X.T * W
        new = np.linalg.solve(XtW @ X + P, XtW @ z)
        if np.max(np.abs(new - beta)) < tol:
            beta = new; break
        beta = new
    return beta
