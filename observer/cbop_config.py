"""
cbop_config.py  -  shared settings and helper functions for Chapter 4 (observer data)
MPhil thesis: Yellowfin tuna length frequency, Pakistan tuna gillnet crew-based observer data

Keep this file in the SAME folder as scripts 00-12 and elefan_py.py.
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
OUT_DIR = Path(os.environ.get("CBOP_OUT", r"G:\Research_Projects\Mphil\Output"))

# Map layers: every .shp in this folder (and sub-folders) is read, cut to the map area and drawn.
# Needs geopandas:  pip install geopandas
# Layers are recognised from the file name (Marine Regions naming); see MAP_LAYER_RULES below.
# Script 01 prints the files found and how each was recognised.
MARINE_REGIONS_DIR = os.environ.get("CBOP_LAYERS", r"G:\Research_Projects\Blue_Corridors\Reference_Data\Geo_Marine_Regions")
EEZ_COUNTRY = "Pakistan"          # zone layers are cut to features whose attributes mention this
SKIP_LAYERS = ["ecs_v01", "ecs_boundaries_v01"]   # older duplicates of ecs_v02 / ecs_boundaries_v02; file names without .shp
# Marine Regions has no land layer. For a coastline / land fill and the "position on land" check,
# point this to a land or Pakistan boundary shapefile (e.g. Natural Earth ne_10m_land.shp).
LAND_SHP = None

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
FL_MIN, FL_MAX = 20, 200                     # [CONFIRM] plausible fork-length range (cm)
# Plausible area for a fishing position (western Indian Ocean). Wide on purpose: gillnetters fish in Pakistan's
# EEZ, over its extended continental shelf and on the high seas. Positions outside are treated as GPS errors.
REGION_LAT = (0.0, 27.0)                     # [CONFIRM]
REGION_LON = (50.0, 75.0)
CORE_LAT, CORE_LON = (19.0, 26.0), (60.5, 69.0)   # used only to flag far-offshore positions in QC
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

# ----------------------------------------------------------------------------
# 5. ANALYSIS SETTINGS
# ----------------------------------------------------------------------------
BIN_WIDTH = 5            # [CONFIRM after resolution check] length class width (cm)
ALPHA = 0.05
SIZE_CLASSES = [0, 50, 75, 100, 125, 250]                 # for maps (cm FL)
SIZE_LABELS = ["<50", "50-74", "75-99", "100-124", ">=125"]
GRID_DEG = 0.5                                            # [CONFIRM] hotspot grid cell size

# ----------------------------------------------------------------------------
# LENGTH TYPE. Crew measured fork length with a flexible tape along the body: observer lengths are CURVED
# fork length (CFL) and are analysed as recorded. Every published value based on STRAIGHT fork length (SFL)
# that is used as an input (L50, fixed Linf, published growth, published LWR, Hampton M classes) is converted
# to CFL with the laboratory equation (lab Table L2, n = 1,894, r2 = 0.997, valid CFL 40.0-102.5 cm):
#     SFL = 0.781 + 0.9326 * CFL        ->      CFL = (SFL - 0.781) / 0.9326
# Values above 102.5 cm CFL (L50 100 cm SFL, Linf) are extrapolations of this equation - stated in Chapter 3.
# ----------------------------------------------------------------------------
OBS_LENGTH_TYPE = "CFL"
SFL_FROM_CFL = (0.781, 0.9326)           # [from lab Table L2] intercept, slope
LAB_CONV_RANGE_CFL = (40.0, 102.5)

def cfl_to_sfl(x):
    return SFL_FROM_CFL[0] + SFL_FROM_CFL[1] * np.asarray(x, dtype=float)

def sfl_to_cfl(x):
    return (np.asarray(x, dtype=float) - SFL_FROM_CFL[0]) / SFL_FROM_CFL[1]

# Length-weight relationships used to predict observer weights (script 08), W in kg:
#  main      = laboratory LWR fitted on CURVED fork length (applies directly to observer lengths)
#  secondary = Kaymaram, Hosseini & Darvishi (2014), straight FL (observer CFL converted to SFL first)
LAB_LWR_CFL = dict(a_kg=1.661e-05, b=3.002, b_ci=(2.989, 3.015), range_cm=LAB_CONV_RANGE_CFL,
                   source="Laboratory LWR on curved fork length (this study, lab Table L4)")
# range_cm = lengths treated as "inside the lab range" in 08 (W05e/W05f). If W05f differs slightly from lab L05,
# set it to the CFL range shown in L05 sheet KEY, row "Lab LWR on CFL" (the fitted range after outliers).
# Laboratory LWR on STRAIGHT fork length (lab Table L4, final run 24 Nov 2026): the biological LWR of this study,
# comparable with published LWRs (script 11, L_F04). Not used to predict observer weights (observer lengths are CFL).
LAB_LWR_SFL = dict(a_kg=1.684e-05, b=3.040, b_ci=(3.025, 3.055), n=1886, range_cm=(38.0, 96.5),
                   source="Laboratory LWR on straight fork length (this study, lab Table L4)")
KAYMARAM_LWR_SFL = dict(a_kg=0.000034, b=2.838, source="Kaymaram, Hosseini & Darvishi (2014), Oman Sea, straight FL")

# Life-history inputs (scripts 04-12). Published values are SFL; the scripts use the CFL equivalents.
L50_SFL = 100.0        # [CONFIRM source] length at 50% maturity, straight FL (Zudaire et al. 2013, vitellogenic)
L50_SENS_SFL = 75.0    # sensitivity (Zudaire et al. 2013, cortical alveolar)
L50 = float(np.round(sfl_to_cfl(L50_SFL), 1))            # 106.4 cm CFL
L50_SENS = float(np.round(sfl_to_cfl(L50_SENS_SFL), 1))  # 79.6 cm CFL
LINF_FIXED_SFL = 177.0                                     # Oman Sea centre (Kaymaram 2014 / Hashemi 2020), SFL
LINF_FIXED = float(np.round(sfl_to_cfl(LINF_FIXED_SFL), 1))  # 189.0 cm CFL (used in script 07, run D)
OMAN_RANGE_SFL = {"Linf": (171.0, 183.3), "K": (0.45, 0.54)}

# PROVISIONAL fallback if script 07 has not been run (CFL)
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
# 6. PLOT STYLE (thesis figures: thin marks, recessive grid, single-hue sequential)
# ----------------------------------------------------------------------------
import matplotlib
import matplotlib.pyplot as plt
matplotlib.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 300, "savefig.bbox": "tight",
    "font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#8a8984", "axes.grid": True, "grid.color": "#e4e3df",
    "grid.linewidth": 0.6, "axes.axisbelow": True,
    "xtick.color": "#52514e", "ytick.color": "#52514e", "axes.labelcolor": "#0b0b0b",
})
C_BAR = "#2a78d6"                     # single series
C_CAT = ["#2a78d6", "#eb6834", "#1baf7a"]   # Sindh, Balochistan, third group (max 3 on maps)
C_TEXT2 = "#52514e"


def savefig(fig, name, folder=None):
    folder = folder or FIG_DIR
    p = Path(folder) / f"{name}.png"
    fig.savefig(p)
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
    edges = np.arange(np.floor(x.min() / bin_width) * bin_width, x.max() + bin_width, bin_width)
    counts, edges = np.histogram(x, bins=edges)
    modal_mid = edges[np.argmax(counts)] + bin_width / 2
    return pd.Series({
        "n": len(x), "mean": x.mean(), "SD": x.std(ddof=1), "median": x.median(),
        f"mode_{bin_width}cm_class_mid": modal_mid, "min": x.min(), "max": x.max(),
        "P5": x.quantile(0.05), "P95": x.quantile(0.95)})


# (kind, test on the lower-case file name, legend label, line style, zone priority for positions)
# Order matters: the first rule that matches wins.
MAP_LAYER_RULES = [
    ("land",            lambda n, t: any(x.startswith(w) for x in t for w in ("land", "coast", "countr", "admin", "continent")),
                        "Land", None, None),
    ("internal_waters", lambda n, t: "internal" in n,   "Internal waters",              dict(color="#2a78d6", lw=0.6, ls="-"),  1),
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
# Order from the coast outwards; used in every table, map and growth grouping
ZONE_ORDER = ["Internal waters", "Territorial sea (0-12 nm)", "Contiguous zone (12-24 nm)", "EEZ (24-200 nm)",
              ZONE_ECS, ZONE_HIGH_SEAS, "Not in a mapped zone"]
ZONES_IN_PAK_EEZ = ZONE_ORDER[:4]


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
    if verbose and layers and "land" not in {L['kind'] for L in layers}:
        print("  (no land layer: coast not filled, on-land check skipped; set LAND_SHP to add one)")
    return layers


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
    for L in layers:
        if L["kind"] == "land" and L["geom"] == "poly":
            on_land.loc[list(inside(L["gdf"]))] = True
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
    zone.loc[on_land] = "On land"
    return zone, over_ecs, on_land


NEIGHBOUR_STYLE = dict(color="#c9c8c2", lw=0.6, ls="-")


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
    handles, seen = [], set()
    def add(h):
        if h.get_label() not in seen:
            handles.append(h); seen.add(h.get_label())
    def outline(g, geom):
        return g.boundary if geom == "poly" else g
    order = {"high_seas": 0, "ecs": 1, "internal_waters": 2, "land": 3, "eez": 4, "eez_boundaries": 5,
             "ecs_boundaries": 6, "cz_24nm": 7, "ts_12nm": 8, "other": 9}
    for L in sorted(layers, key=lambda L: order.get(L["kind"], 9)):
        g, oth, kind, geom = L["gdf"], L["gdf_other"], L["kind"], L["geom"]
        if kind == "land":
            if geom == "poly":
                g.plot(ax=ax, color="#e8e6e0", edgecolor="#8a8984", linewidth=0.6, zorder=6 if top else 1)
            else:
                g.plot(ax=ax, color="#8a8984", linewidth=0.6, zorder=6 if top else 1)
            add(Patch(facecolor="#e8e6e0", edgecolor="#8a8984", label="Land"))
            continue
        if top:
            continue
        st = L["style"] or dict(color="#8a8984", lw=0.6, ls="-")
        if len(oth):                                       # neighbouring countries, for context
            outline(oth, geom).plot(ax=ax, color=NEIGHBOUR_STYLE["color"], linewidth=NEIGHBOUR_STYLE["lw"], zorder=0.9)
            add(plt.Line2D([], [], color=NEIGHBOUR_STYLE["color"], lw=NEIGHBOUR_STYLE["lw"], label="Neighbouring countries' zones"))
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
        if geom == "point":
            g.plot(ax=ax, color=st["color"], markersize=5, zorder=4)
        else:
            outline(g, geom).plot(ax=ax, color=st["color"], linewidth=st["lw"], linestyle=st["ls"], zorder=4)
        add(plt.Line2D([], [], color=st["color"], lw=st["lw"], ls=st["ls"],
                       label=L["label"] if kind != "ecs" else "ECS limit"))
    return handles


def base_map(layers, xlim, ylim, title, ax=None, figsize=(7.5, 6)):
    fig = None
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    ax.layer_handles = draw_layers(ax, layers)
    ax.axvline(HUB_RIVER_LON, color=C_TEXT2, ls=":", lw=0.8, zorder=2)
    ax.set_xlim(xlim); ax.set_ylim(ylim); ax.set_aspect(1 / np.cos(np.radians(np.mean(ylim))))
    ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°N)"); ax.set_title(title)
    return fig, ax


def layer_legend(ax):
    """Legend of map layers placed BELOW the map so it never covers fishing positions."""
    h = getattr(ax, "layer_handles", [])
    if h:
        ax.add_artist(ax.legend(handles=h, frameon=False, fontsize=7, loc="upper center",
                                bbox_to_anchor=(0.5, -0.1), ncol=3, title="Marine Regions layers",
                                title_fontsize=7))


def map_extent(lat, lon, layers=None, pad=0.3):
    """Map area = fishing positions + Pakistan's EEZ/ECS limits (so the outer limits are never cut off)."""
    lat, lon = pd.Series(lat).dropna(), pd.Series(lon).dropna()
    x0, x1 = (lon.min(), lon.max()) if len(lon) else REGION_LON
    y0, y1 = (lat.min(), lat.max()) if len(lat) else REGION_LAT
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
    return xlim, ylim


# Published growth (verified against the papers, straight FL). Linf is converted to CFL before use; K is unchanged.
LIT_GROWTH_SFL = {"Kaymaram et al. (2014), Oman Sea": (183.3, 0.45),
                  "Hashemi et al. (2020), Oman Sea": (171.0, 0.54)}
LIT_GROWTH = {k_: (float(np.round(sfl_to_cfl(L_), 1)), K_) for k_, (L_, K_) in LIT_GROWTH_SFL.items()}

# Which growth feeds mortality (09) and the Froese indicators (10):
#   "published"  (DEFAULT, decided 24 Nov 2026) -> PUBLISHED_GROWTH_MAIN (Kaymaram et al. 2014, Linf converted to CFL).
#                 Reason: K is not identifiable from the observer length frequencies (run D jumps between Rn peaks:
#                 K 0.43 with Linf 177, 1.13 with Linf 189; bootstrap and jackknife K 0.21-1.37). Hashemi et al. (2020)
#                 and ELEFAN run D are sensitivity rows in 09 and 10.
#   "linf_fixed" -> ELEFAN run D: Linf fixed at 177 cm SFL (= 189 cm CFL), K estimated from the observer data.
#   "free"       -> ELEFAN run A: Linf and K both estimated.
GROWTH_FOR_DOWNSTREAM = "published"
PUBLISHED_GROWTH_MAIN = "Kaymaram et al. (2014), Oman Sea"


def get_growth():
    """(Linf in CFL, K, description) following GROWTH_FOR_DOWNSTREAM.
    For the ELEFAN options it reads script 07's outputs and falls back to the provisional LINF, K above."""
    if GROWTH_FOR_DOWNSTREAM == "published":
        Li_, Ki_ = LIT_GROWTH[PUBLISHED_GROWTH_MAIN]
        return Li_, Ki_, f"{PUBLISHED_GROWTH_MAIN} (Linf {LIT_GROWTH_SFL[PUBLISHED_GROWTH_MAIN][0]:.1f} SFL = {Li_:.1f} CFL)"
    g00, g01 = TAB_DIR / "G00_vbgm_main_parameters.csv", TAB_DIR / "G01_vbgm_all_runs.csv"
    if GROWTH_FOR_DOWNSTREAM == "linf_fixed" and g01.exists():
        a = pd.read_csv(g01); d = a[(a["run"] == "D") & a["K"].notna()]
        if len(d):
            return float(d["Linf"].iloc[0]), float(d["K"].iloc[0]), "ELEFAN run D (Linf fixed)"
    if g00.exists():
        p = pd.read_csv(g00).iloc[0]
        return float(p["Linf"]), float(p["K"]), "ELEFAN run A (Linf and K estimated)"
    return LINF, K, "PROVISIONAL config values - run 07 first"


def get_elefan_run(run_="D"):
    """(Linf CFL, K) of an ELEFAN run from script 07's G01 table, or (None, None) if not available."""
    g01 = TAB_DIR / "G01_vbgm_all_runs.csv"
    if not g01.exists():
        return None, None
    a_ = pd.read_csv(g01)
    r_ = a_[(a_["run"] == run_) & a_["K"].notna()]
    return (float(r_["Linf"].iloc[0]), float(r_["K"].iloc[0])) if len(r_) else (None, None)


def load_all():
    return pd.read_pickle(CLEAN_ALL)


def load_clean():
    rec = pd.read_pickle(CLEAN_RECORDS)
    lng = pd.read_pickle(CLEAN_LENGTHS)
    for d_ in (rec, lng):                      # clean files from an older script 01: no uncertain-position flag
        if "flag_pos_uncertain" not in d_:
            d_["flag_pos_uncertain"] = False
    return rec, lng
