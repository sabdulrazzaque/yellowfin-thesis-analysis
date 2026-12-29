"""
01_clean_and_quality_check.py  -  Section 3.5 processing and data-quality assessment (observer data)

Run first. Order: all species are cleaned first (dates, closed season, trips, GPS, maritime zone, province)
and saved for the observer coverage summary (script 02); then yellowfin records are selected and lengths processed.

Outputs (tables/):
  QC_00  records dated in the closed season (Jun-Jul)          QC_01  records kept at each step
  QC_01b exact duplicates removed                              QC_01c lengths removed (range / IOTC maximum size)
  QC_01e length filter summary: accepted range and the IOTC yellowfin size standard (LENGTH_FILTER)
  QC_01d lengths kept but above FL_FLAG_MAX (larger than any yellowfin on record)
  QC_02  GPS parsing flags   QC_02b position source   QC_02c province source
  QC_02d GPS text vs decimal degrees (every record)            QC_02e positions to check
  QC_02f records by maritime zone (all species / yellowfin)    QC_02g GPS values with a single dot
  QC_03  yellowfin catch records repeated on another trip      QC_04 completeness by fishing season
  QC_04b measured fish by fishing season and month
  QC_08  vessel-list check; QC_08b vessels not in the list (excluded); QC_08c possible spellings; QC_08d missing vessels
  QC_05  digit preference   QC_06 length order   QC_07 mean weight per fish
  QC_09  vessel-day sampling (records and lengths per vessel-day; raising factors; fish per tonne)
  QC_09b vessel-days with > 1 yft record or > 3 lengths (check sheets)
  QC_09c how records of the same vessel-day differ (set, Status, time, local name; length vs TN_Count within day)
  QC_09d local names used on vessel-days with > 1 record;  figure QC_F02 within-day records and raising factors
  QC_10  strata (season x quarter x 5° cell): catch, fish measured, fish per tonne
  Lengths: recorded curved FL converted once to straight FL (FL_cm; records FL_1_cm..FL_3_cm); recorded values kept
         (CFL_recorded_cm; Length_1_cm..Length_3_cm) for range, digit-preference and millimetre checks only.
  QC_13  length-based catch weight: TW_calc_kg (TN_Count x lab-predicted mean weight) vs reported TW_kg, by source
         (columns TW_calc_kg, TW_calc_source, n_len_calc, TW_calc_extrapolated, ratio_TW_reported_calc saved with the
         clean records; TW_kg is not changed)
  Catch weights saved with the clean lengths: raise_w (RAISE_UNIT: record by default), w_catch (+ stratum scaling),
  w_catch_capped, w_catch_alt (the other raising unit, sensitivity)
"""
import numpy as np
import pandas as pd
from scipy import stats
import importlib, cbop_config
importlib.reload(cbop_config)          # always use the latest cbop_config.py (Jupyter caches modules)
from cbop_config import *

# A full run starts here: remove figures and maps of earlier runs, so no old-style picture is left in the folders
_old = [p for d in (FIG_DIR, MAP_DIR) for p in list(d.glob("*.png")) + list(d.glob("*.pdf")) + list(d.glob("_figure_titles.csv"))]
for p in _old:
    try:
        p.unlink()
    except OSError:
        print(f"could not delete {p.name} (open in another program?)")
print(f"old figures and maps removed: {len(_old)}")

log = []
def logstep(step, df):
    log.append({"step": step, "records": len(df)})
    print(f"{step:<58s} {len(df):>7d}")

# ================================================================ LOAD
raw = pd.read_excel(DB_PATH, sheet_name=SHEET_NAME)
raw.columns = [str(c).strip() for c in raw.columns]
ALIASES = {"Date": "Fishing_Date", "Rort": "Port", "Time": "Fishing_Time", "Boat Name": "Boat_Name",
           "Reg. no": "Reg_no", "Boat Type": "Boat_Type", "Fish_Name": "Local_Name",
           "SNS_GPS_N": "SNS_GPS_N_Deg", "SNS_GPS_E": "SNS_GPS_E_Deg",
           "HNS_GPS_N": "HNS_GPS_N_Deg", "HNS_GPS_E": "HNS_GPS_E_Deg"}
raw = raw.rename(columns={k: v for k, v in ALIASES.items() if k in raw.columns and v not in raw.columns})
need = ["Fishing_Date", "Reg_no", "Species", "TN_Count", "TW_kg", "Length_1_cm", "Length_2_cm", "Length_3_cm",
        "SNS_GPS_N_Deg", "SNS_GPS_E_Deg"]
missing = [c for c in need if c not in raw.columns]
if missing:
    raise KeyError(f"Columns not found: {missing}\nAvailable: {list(raw.columns)}")
for c in ["Local_Name", "Fishing_Area", "Port", "Fishing_Day", "HNS_GPS_N_Deg", "HNS_GPS_E_Deg",
          "Fishing_Time", "Boat_Name", "Boat_Type", "Vessel_Activity", "Taxon_Group", "Fishing_Gear",
          "Fishing_Method", "Status", "No_Panel", "Length_Net_km_New"]:
    if c not in raw.columns:
        raw[c] = np.nan

df = raw.copy()
df["row_id"] = np.arange(len(df)) + 2          # = Excel row number (header is row 1)
logstep("0. all rows in database (all species)", df)

# ================================================================ DATES, PERIOD, CLOSED SEASON
df["Fishing_Date"] = pd.to_datetime(df["Fishing_Date"], errors="coerce", dayfirst=True)
n_bad_date = int(df["Fishing_Date"].isna().sum())
df = df[df["Fishing_Date"].notna()]
logstep(f"   valid date (dropped {n_bad_date} unparseable)", df)
df = df[(df["Fishing_Date"] >= START_DATE) & (df["Fishing_Date"] <= END_DATE)].copy()
logstep(f"   within {START_DATE} to {END_DATE}", df)

# ================================================================ VESSELS (same period)
df["Reg_no_raw"] = df["Reg_no"]
df["Reg_no"] = df["Reg_no"].map(norm_reg)                     # 'bfd 12345' / 'BFD12345' -> 'BFD-12345'
if USE_VESSEL_LIST:
    look = vessel_lookup()
    df["vessel_listed"] = df["Reg_no"].map(look)
    # QC: every listed vessel, whether found and under which spelling
    found = df[df["vessel_listed"].notna()].groupby("vessel_listed").agg(
        spelling_in_database=("Reg_no_raw", lambda v: ", ".join(sorted(set(map(str, v))))),
        records=("row_id", "size"), first_date=("Fishing_Date", "min"), last_date=("Fishing_Date", "max"))
    vq = pd.DataFrame(index=pd.Index(VESSEL_LIST, name="vessel_in_list")).join(found)
    vq["found_in_period"] = vq["records"].notna()
    vq["records"] = vq["records"].fillna(0).astype(int)
    save_table(vq, "QC_08_vessel_list_check")
    # listed vessels not found: closest registration numbers in the database (possible spelling variants)
    def _lev(a_, b_):
        prev = list(range(len(b_) + 1))
        for i_, ca in enumerate(a_, 1):
            cur = [i_]
            for j_, cb in enumerate(b_, 1):
                cur.append(min(prev[j_] + 1, cur[j_ - 1] + 1, prev[j_ - 1] + (ca != cb)))
            prev = cur
        return prev[-1]
    db_regs = df.loc[df["vessel_listed"].isna(), "Reg_no"].dropna().value_counts()
    near = []
    for v in vq.index[~vq["found_in_period"]]:
        digits = "".join(ch for ch in v if ch.isdigit())
        for reg, n in db_regs.items():
            reg_s = str(reg); rd_ = "".join(ch for ch in reg_s if ch.isdigit())
            d_ = _lev(norm_reg(v), reg_s)
            if d_ <= 2 or (digits and (digits in rd_ or rd_ in digits) and len(rd_) >= 4) or _lev(digits, rd_) <= 1:
                near.append({"listed_vessel": v, "candidate_in_database": reg_s, "records_in_period": int(n),
                             "edit_distance": d_})
    nm = pd.DataFrame(near).sort_values(["listed_vessel", "edit_distance"]) if near else pd.DataFrame(
        columns=["listed_vessel", "candidate_in_database", "records_in_period", "edit_distance"])
    # are the missing vessels in the database at all, but outside the study period?
    allregs = raw.assign(_reg=raw["Reg_no"].map(norm_reg), _date=pd.to_datetime(raw["Fishing_Date"], errors="coerce", dayfirst=True))
    outside = []
    for v in vq.index[~vq["found_in_period"]]:
        keys = {norm_reg(v)} | {norm_reg(a_) for a_ in VESSEL_ALIASES.get(v, [])}
        m_ = allregs[allregs["_reg"].isin(keys)]
        outside.append({"listed_vessel": v, "records_any_date": len(m_),
                        "first_date": m_["_date"].min(), "last_date": m_["_date"].max(),
                        "explanation": ("records only outside Aug 2012 - May 2018 (or in Jun-Jul)" if len(m_)
                                        else "no record under this spelling in the whole database")})
    save_table(pd.DataFrame(outside), "QC_08d_missing_vessels_in_full_database", index=False)
    print(pd.DataFrame(outside).to_string(index=False))
    save_table(nm, "QC_08c_possible_spellings_of_missing_vessels", index=False)
    if len(nm):
        print("   possible spellings of listed vessels not found (check QC_08c, then add to VESSEL_ALIASES):")
        print(nm.to_string(index=False))
    excl = df[df["vessel_listed"].isna()].groupby("Reg_no").size().rename("records_excluded").sort_values(ascending=False)
    save_table(excl.to_frame(), "QC_08b_vessels_not_in_list_excluded")
    print(f"   listed vessels found in period: {int(vq['found_in_period'].sum())} of {len(VESSEL_LIST)}")
    if (~vq["found_in_period"]).any():
        print("   NOT found:", ", ".join(vq.index[~vq["found_in_period"]]))
    print(f"   records of vessels not in the list (excluded): {int(excl.sum())} from {len(excl)} vessels")
    df = df[df["vessel_listed"].notna()].copy()
    df["Reg_no"] = df["vessel_listed"]                       # one consistent name per vessel
    logstep(f"   listed vessels only ({len(VESSEL_LIST)} in list)", df)

df["year"] = df["Fishing_Date"].dt.year
df["month"] = df["Fishing_Date"].dt.month
df["fishing_season"] = df["Fishing_Date"].apply(fishing_season)
df["monsoon_season"] = df["month"].map(SEASON_OF_MONTH)
closed = df["month"].isin(CLOSED_MONTHS)
save_table(df.loc[closed, ["row_id", "Fishing_Date", "Reg_no", "Port", "Species", "TN_Count", "TW_kg"]],
           "QC_00_records_in_closed_season", index=False)
print(f"   records dated in closed season (Jun-Jul): {int(closed.sum())}")
if EXCLUDE_CLOSED_MONTHS and closed.any():
    df = df[~closed].copy()
    logstep("   closed-season (Jun-Jul) records removed", df)

for c in ["TN_Count", "TW_kg", "Length_1_cm", "Length_2_cm", "Length_3_cm", "Fishing_Day"]:
    df[c] = pd.to_numeric(df[c], errors="coerce")

# ================================================================ TRIPS, SETS, FISHING DAYS
# With a Trip_Number column: the number is a code (month, year, sequence) that different vessels reuse, and some
# vessels kept one number for several months. A trip = vessel + Trip_Number, split where two fishing days of that
# vessel are more than TRIP_SPLIT_GAP_DAYS apart (return to port; the June-July closure always splits). Table QC_01g.
# No Trip_Number column: trip start = Fishing_Date - (Fishing_Day - 1); records of one vessel whose estimated start
# dates are within 3 days belong to the same trip.
if "Trip_Number" in df.columns and df["Trip_Number"].notna().any():
    tn_ = df["Trip_Number"].map(lambda v: "" if pd.isna(v) else (str(int(v)) if isinstance(v, (int, float, np.integer, np.floating))
                                                                 and float(v).is_integer() else str(v).strip()))
    key_ = df["Reg_no"].map(str) + "_" + tn_
    o_ = df.assign(_key=key_).sort_values(["_key", "Fishing_Date"])
    gap_ = o_.groupby("_key")["Fishing_Date"].diff().dt.days
    part_ = (gap_ > TRIP_SPLIT_GAP_DAYS).astype(int).groupby(o_["_key"]).cumsum()
    nparts_ = part_.groupby(o_["_key"]).transform("max")
    tid_ = o_["_key"] + np.where(nparts_ > 0, "_" + (part_ + 1).astype(str), "")
    df["trip_id"] = tid_.reindex(df.index)
    df["trip_start_est"] = df.groupby("trip_id")["Fishing_Date"].transform("min")
    _tq = pd.DataFrame({
        "step": ["Trip_Number codes in the data", "Trip_Number codes used by more than one vessel",
                 "vessel + Trip_Number combinations", f"of which split at gaps > {TRIP_SPLIT_GAP_DAYS} days",
                 "trips after splitting (used in all scripts)"],
        "count": [tn_[tn_ != ""].nunique(), int((df.assign(_tn=tn_).groupby("_tn")["Reg_no"].nunique() > 1).sum()),
                  key_.nunique(), int((nparts_.groupby(o_["_key"]).max() > 0).sum()), df["trip_id"].nunique()]})
    save_table(_tq, "QC_01g_trip_definition", index=False)
    _sp = o_.loc[gap_ > TRIP_SPLIT_GAP_DAYS, ["Reg_no", "Trip_Number", "Fishing_Date"]].assign(gap_days=gap_[gap_ > TRIP_SPLIT_GAP_DAYS])
    save_table(_sp, "QC_01h_trip_splits", index=False)
    print(f"   trips: {key_.nunique()} vessel + Trip_Number combinations -> {df['trip_id'].nunique()} trips "
          f"({len(_sp)} splits at gaps > {TRIP_SPLIT_GAP_DAYS} days; QC_01g, QC_01h)")
else:
    fd = df["Fishing_Day"].fillna(1).clip(lower=1)
    df["trip_start_est"] = df["Fishing_Date"] - pd.to_timedelta(fd - 1, unit="D")
    df = df.sort_values(["Reg_no", "trip_start_est", "Fishing_Date"])
    new_trip = (df.groupby("Reg_no")["trip_start_est"].diff().dt.days.abs() > 3) | \
               (df["Reg_no"] != df["Reg_no"].shift())
    df["trip_seq"] = new_trip.cumsum()
    df["trip_start_est"] = df.groupby("trip_seq")["trip_start_est"].transform("min")
    df["trip_id"] = df["Reg_no"].map(str) + "_" + df["trip_start_est"].dt.strftime("%Y%m%d")
df["fishing_day_id"] = df["Reg_no"].map(str) + "_" + df["Fishing_Date"].dt.strftime("%Y%m%d")
df["set_id"] = (df["trip_id"] + "_" + df["Fishing_Date"].dt.strftime("%Y%m%d") + "_" +
                df["SNS_GPS_N_Deg"].map(str) + "_" + df["SNS_GPS_E_Deg"].map(str))
act = df["Vessel_Activity"].astype(str).str.lower()
df["is_fishing_activity"] = act.str.contains("fish", na=False) | df["Vessel_Activity"].isna()

# ================================================================ EXACT DUPLICATES (all species)
dup_cols = ["Reg_no", "Fishing_Date", "Fishing_Time", "SNS_GPS_N_Deg", "SNS_GPS_E_Deg", "Species",
            "Local_Name", "TN_Count", "TW_kg", "Length_1_cm", "Length_2_cm", "Length_3_cm"]
is_dup = df.duplicated(subset=dup_cols, keep="first")
save_table(df.loc[is_dup, ["row_id"] + dup_cols], "QC_01b_exact_duplicates_removed", index=False)
df = df[~is_dup].copy()
logstep("   exact duplicates removed", df)

# ================================================================ GPS -> DECIMAL DEGREES
# All four columns: SNS_GPS_N_Deg, SNS_GPS_E_Deg, HNS_GPS_N_Deg, HNS_GPS_E_Deg ('DD.MM.mmm' text)
gps_flags = {}
for pref in ["SNS", "HNS"]:
    for ax_ in ["N", "E"]:
        col = f"{pref}_GPS_{ax_}_Deg"
        parsed = df[col].apply(parse_gps)
        df[f"{pref}_{'lat' if ax_ == 'N' else 'lon'}"] = [p[0] for p in parsed]
        df[f"{pref}_{ax_}_flag"] = [p[1] for p in parsed]
        gps_flags[col] = df[f"{pref}_{ax_}_flag"].value_counts()
# ---- resolve one-dot ('two_part') values: decimal degrees or degrees.minutes?
# Reference position, in order of preference:
#   1. the other position of the same record (SNS <-> HNS, same axis) if it parsed cleanly
#   2. the median clean position of the same vessel on the same date
#   3. the median clean position of the same trip
# The reading (decimal or deg.min) closer to the reference (within 1 degree) is used.
# If the deg.min reading is impossible (minutes >= 60) the value can only be decimal degrees.
# Otherwise the value is kept as decimal degrees and flagged 'two_part_unresolved'.
clean_pos = {}
for coord, ax_ in [("lat", "N"), ("lon", "E")]:
    v = pd.concat([df[f"SNS_{coord}"].where(df[f"SNS_{ax_}_flag"] == "ok"),
                   df[f"HNS_{coord}"].where(df[f"HNS_{ax_}_flag"] == "ok")], axis=1).mean(axis=1)
    clean_pos[coord] = {"day": v.groupby(df["fishing_day_id"]).transform("median"),
                        "trip": v.groupby(df["trip_id"]).transform("median")}
two_rows = []
for pref, other in [("SNS", "HNS"), ("HNS", "SNS")]:
    for ax_, coord in [("N", "lat"), ("E", "lon")]:
        col, flag = f"{pref}_GPS_{ax_}_Deg", f"{pref}_{ax_}_flag"
        ref_rec = df[f"{other}_{coord}"].where(df[f"{other}_{ax_}_flag"] == "ok")
        idx = df.index[df[flag] == "two_part"]
        for i in idx:
            dd, dm = gps_two_part_options(df.at[i, col])
            r, src = ref_rec.at[i], "other position of record"
            if pd.isna(r):
                r, src = clean_pos[coord]["day"].at[i], "same vessel and date"
            if pd.isna(r):
                r, src = clean_pos[coord]["trip"].at[i], "same trip"
            if pd.isna(r):
                src = "none"
            if pd.notna(r) and pd.notna(dm) and abs(dm - r) < abs(dd - r) and abs(dm - r) < 1:
                val, how = dm, "two_part_as_deg_min"
            elif pd.notna(r) and pd.notna(dd) and abs(dd - r) < 1:
                val, how = dd, "two_part_as_decimal"
            elif pd.isna(dm) and pd.notna(dd):
                val, how = dd, "two_part_as_decimal"          # minutes >= 60: cannot be deg.min
                src = "deg.min impossible (minutes >= 60)"
            else:
                val, how = dd, "two_part_unresolved"
            df.at[i, f"{pref}_{coord}"] = val
            df.at[i, flag] = how
            two_rows.append({"row_id": df.at[i, "row_id"], "column": col, "original": df.at[i, col],
                             "as_decimal_deg": dd, "as_deg_min": dm, "reference": r, "reference_source": src,
                             "used": val, "decision": how})
tw = pd.DataFrame(two_rows)
save_table(tw.round(5), "QC_02g_gps_one_dot_values", index=False)
if len(tw):
    save_table(pd.crosstab(tw["reference_source"], tw["decision"], margins=True), "QC_02h_gps_one_dot_resolution_summary")
gps_flags = {f"{p}_GPS_{a}_Deg": df[f"{p}_{a}_flag"].value_counts() for p in ["SNS", "HNS"] for a in ["N", "E"]}
gps_tab = pd.DataFrame(gps_flags).fillna(0).astype(int)
save_table(gps_tab, "QC_02_gps_flags")
print(gps_tab)

def in_region(lat, lon):
    return lat.between(*REGION_LAT) & lon.between(*REGION_LON)

sns_ok = in_region(df["SNS_lat"], df["SNS_lon"])
hns_ok = in_region(df["HNS_lat"], df["HNS_lon"])
df["lat"] = np.where(sns_ok, df["SNS_lat"], np.where(hns_ok, df["HNS_lat"], np.nan))
df["lon"] = np.where(sns_ok, df["SNS_lon"], np.where(hns_ok, df["HNS_lon"], np.nan))
df["pos_source"] = np.where(sns_ok, "SNS", np.where(hns_ok, "HNS", "none"))
# Position uncertain: the position used (SNS or HNS) contains a one-dot value that could not be resolved.
# Kept in all analyses; spatial results are repeated without these records (sensitivity, scripts 05, 06).
_unres = lambda p: (df[f"{p}_N_flag"] == "two_part_unresolved") | (df[f"{p}_E_flag"] == "two_part_unresolved")
df["flag_pos_uncertain"] = np.where(df["pos_source"] == "SNS", _unres("SNS"),
                                    np.where(df["pos_source"] == "HNS", _unres("HNS"), False)).astype(bool)
df["flag_far_offshore"] = df["lat"].notna() & ~(df["lat"].between(*CORE_LAT) & df["lon"].between(*CORE_LON))
df["sns_hns_km"] = haversine_km(df["SNS_lat"], df["SNS_lon"], df["HNS_lat"], df["HNS_lon"])
df["flag_sns_hns_far"] = (df["sns_hns_km"] > MAX_SNS_HNS_KM).fillna(False)

conv = df[["row_id", "Fishing_Date", "Reg_no", "Species",
           "SNS_GPS_N_Deg", "SNS_lat", "SNS_N_flag", "SNS_GPS_E_Deg", "SNS_lon", "SNS_E_flag",
           "HNS_GPS_N_Deg", "HNS_lat", "HNS_N_flag", "HNS_GPS_E_Deg", "HNS_lon", "HNS_E_flag",
           "sns_hns_km", "pos_source", "lat", "lon"]].copy()
for c in ["SNS_lat", "SNS_lon", "HNS_lat", "HNS_lon", "lat", "lon"]:
    conv[c] = conv[c].round(5)
conv["sns_hns_km"] = conv["sns_hns_km"].round(1)
save_table(conv, "QC_02d_gps_conversion_check", index=False)

# ================================================================ MARITIME ZONE / LAND (Marine Regions layers)
print("Map layers:")
layers = load_map_layers()
zone, over_ecs, on_land = assign_zones(df["lat"], df["lon"], layers)
df["maritime_zone"] = zone
df["over_pak_ecs"] = over_ecs
df["flag_on_land"] = on_land
df["lat_raw"], df["lon_raw"] = df["lat"].copy(), df["lon"].copy()      # as recorded (after DD.MM conversion)

# ---------------------------------------------------------------- POSITION TYPING ERRORS (rule-based, documented)
# A recorded position is IMPOSSIBLE for this fleet if it is on land, west of CORE_LON[0] (Oman side), east of
# CORE_LON[1] or north of CORE_LAT[1]. Positions south of CORE_LAT[0] are possible (far-offshore trips) and are only
# tested, not assumed wrong. For each such record the same vessel's own positions (all species) within +-3, 7 or 15 days
# form its TRACK (positions identical to the record, and other impossible positions, excluded). The usual typing errors
# are tested (latitude +-1/+-2 degree; first two longitude digits swapped, e.g. 56 -> 65; longitude +-10; the other GPS
# column). A candidate is ACCEPTED only if (i) it is at sea inside the fleet area, (ii) it lies within
# POSITION_FIX_MAX_KM of the track and (iii) it is at most half as far from the track as the recorded position
# (a double error must also be 50 km closer than any single error). Impossible positions without an accepted fix are
# set to missing (kept in all non-spatial analyses). Positions confirmed on the datasheet (POSITION_CORRECTIONS) are
# applied first and override the rule. Every decision is listed in QC_02k; the database is never changed.
def _swap2(x):
    if not np.isfinite(x): return np.nan
    i_ = int(abs(x)); f_ = abs(x) - i_
    return (int(str(i_)[::-1]) + f_) if 10 <= i_ <= 99 else np.nan
def _km(a1, o1, a2, o2):
    return float(haversine_km(pd.Series([a1]), pd.Series([o1]), pd.Series([a2]), pd.Series([o2])).iloc[0])
_in_fleet_box = lambda a_, o_: (POSITION_FLEET_LAT[0] <= a_ <= CORE_LAT[1]) and (CORE_LON[0] <= o_ <= CORE_LON[1])
_impossible = df["lat"].notna() & (df["flag_on_land"] | (df["lat"] > CORE_LAT[1]) |
                                   (df["lon"] < CORE_LON[0]) | (df["lon"] > CORE_LON[1]))
_far_south = df["lat"].notna() & ~_impossible & (df["lat"] < CORE_LAT[0])
_trk_all = df.loc[df["lat"].notna() & ~_impossible, ["row_id", "Reg_no", "Fishing_Date", "lat", "lon"]]
_conf = {int(k_): v_ for k_, v_ in POSITION_CORRECTIONS.items()}
_pk, _fix = [], {}
for idx_, r_ in df.loc[_impossible | _far_south | df["row_id"].isin(_conf)].iterrows():
    la_r, lo_r = r_["lat"], r_["lon"]
    prob_ = ("on land" if r_["flag_on_land"] else f"north of {CORE_LAT[1]}N" if la_r > CORE_LAT[1] else
             f"west of {CORE_LON[0]}E (Oman side)" if lo_r < CORE_LON[0] else f"east of {CORE_LON[1]}E" if lo_r > CORE_LON[1]
             else f"south of {CORE_LAT[0]}N (far offshore)" if la_r < CORE_LAT[0] else "listed in POSITION_CORRECTIONS")
    row_ = {"row_id": r_["row_id"], "Fishing_Date": r_["Fishing_Date"], "Reg_no": r_["Reg_no"], "Species": r_.get("Species"),
            "SNS_GPS_N_Deg": r_.get("SNS_GPS_N_Deg"), "SNS_GPS_E_Deg": r_.get("SNS_GPS_E_Deg"),
            "HNS_GPS_N_Deg": r_.get("HNS_GPS_N_Deg"), "HNS_GPS_E_Deg": r_.get("HNS_GPS_E_Deg"),
            "lat_recorded": round(la_r, 4), "lon_recorded": round(lo_r, 4), "problem": prob_}
    nb_, win_ = _trk_all.iloc[0:0], "none within 15 days"
    for days_ in (3, 7, 15):
        nb_ = _trk_all[(_trk_all["Reg_no"] == r_["Reg_no"]) & (_trk_all["row_id"] != r_["row_id"]) &
                       ~(np.isclose(_trk_all["lat"], la_r) & np.isclose(_trk_all["lon"], lo_r)) &
                       ((_trk_all["Fishing_Date"] - r_["Fishing_Date"]).abs().dt.days <= days_)]
        if len(nb_):
            win_ = f"+-{days_} days"; break
    row_.update({"track_positions": len(nb_), "track_window": win_})
    if len(nb_):
        la0, lo0 = float(nb_["lat"].median()), float(nb_["lon"].median())
        d_rec = _km(la_r, lo_r, la0, lo0)
        row_.update({"track_median_lat": round(la0, 3), "track_median_lon": round(lo0, 3), "km_recorded_to_track": round(d_rec)})
    if r_["row_id"] in _conf:                                         # confirmed on the datasheet
        v_ = _conf[r_["row_id"]]
        row_.update({"rule": "confirmed on the datasheet", "lat_corrected": v_[0], "lon_corrected": v_[1],
                     "note": v_[2] if len(v_) > 2 else "", "decision": "corrected (datasheet)"})
        if len(nb_): row_["km_corrected_to_track"] = round(_km(v_[0], v_[1], la0, lo0))
        _fix[r_["row_id"]] = (v_[0], v_[1]); _pk.append(row_); continue
    if not len(nb_):
        row_["decision"] = "position set to missing (impossible, no track to test a fix)" if bool(_impossible.loc[idx_]) else "kept as recorded (no track to test)"
        _pk.append(row_); continue
    cands = {"other GPS column (HNS)": (r_.get("HNS_lat"), r_.get("HNS_lon")),
             "other GPS column (SNS)": (r_.get("SNS_lat"), r_.get("SNS_lon"))}
    for dl_ in (-2, -1, 1, 2):
        cands[f"latitude {dl_:+d} degree"] = (la_r + dl_, lo_r)
    for nm_, lo_ in (("longitude digits swapped", _swap2(lo_r)), ("longitude +10 degrees", lo_r + 10),
                     ("longitude -10 degrees", lo_r - 10)):
        cands[nm_] = (la_r, lo_)
        for dl_ in (-2, -1, 1, 2):
            cands[f"{nm_} and latitude {dl_:+d} degree"] = (la_r + dl_, lo_)
    ok_ = [(nm_, a_, b_) for nm_, (a_, b_) in cands.items()
           if a_ is not None and b_ is not None and np.isfinite(a_) and np.isfinite(b_) and _in_fleet_box(a_, b_)
           and not (np.isclose(a_, la_r) and np.isclose(b_, lo_r))]
    if ok_ and layers:                                                # candidate must be at sea
        _z_, _e_, land_ = assign_zones(pd.Series([c[1] for c in ok_]), pd.Series([c[2] for c in ok_]), layers)
        ok_ = [c for c, l_ in zip(ok_, land_) if not l_]
    best_ = None
    for nm_, a_, b_ in ok_:
        d_ = _km(a_, b_, la0, lo0); sc_ = d_ + (50 if " and latitude" in nm_ else 0)
        if best_ is None or sc_ < best_[4]: best_ = (nm_, a_, b_, d_, sc_)
    _at_port = bool(r_["flag_on_land"]) and any(_km(la_r, lo_r, v_[0], v_[1]) <= PORT_MATCH_KM for v_ in PORTS.values())
    accept_ = (not _at_port and best_ is not None and best_[3] <= POSITION_FIX_MAX_KM and best_[3] <= 0.5 * d_rec
               and (bool(_impossible.loc[idx_]) or d_rec > POSITION_FAR_SOUTH_MIN_KM))
    if best_ is not None:
        row_.update({"rule": best_[0], "lat_candidate": round(best_[1], 4), "lon_candidate": round(best_[2], 4),
                     "km_candidate_to_track": round(best_[3])})
    if best_ is not None:                                         # independent check: does the other GPS column agree?
        oth_ = [(r_.get(f"{c_}_lat"), r_.get(f"{c_}_lon")) for c_ in ("SNS", "HNS")
                if not (np.isclose(r_.get(f"{c_}_lat", np.nan), la_r, equal_nan=False)
                        and np.isclose(r_.get(f"{c_}_lon", np.nan), lo_r, equal_nan=False))]
        oth_ = [(a_, b_) for a_, b_ in oth_ if a_ is not None and b_ is not None and np.isfinite(a_) and np.isfinite(b_)]
        if oth_ and not best_[0].startswith("other GPS column"):
            dk_ = min(_km(best_[1], best_[2], a_, b_) for a_, b_ in oth_)
            row_["km_candidate_to_other_GPS_column"] = round(dk_)
            row_["other_GPS_column_agrees"] = "yes (< 50 km)" if dk_ < 50 else "no"
    if accept_:
        row_.update({"lat_corrected": round(best_[1], 4), "lon_corrected": round(best_[2], 4),
                     "km_corrected_to_track": round(best_[3]), "decision": "corrected (rule)"})
        _fix[r_["row_id"]] = (best_[1], best_[2])
    elif bool(_impossible.loc[idx_]):
        row_["decision"] = "position set to missing (impossible; no fix close enough to the vessel's track)"
        if any(_km(la_r, lo_r, v_[0], v_[1]) <= PORT_MATCH_KM for v_ in PORTS.values()):
            row_["decision"] = "position set to missing (port / landing-site position, not a fishing position)"
    else:
        row_["decision"] = "kept as recorded (consistent with the vessel's track)" if d_rec <= POSITION_FIX_MAX_KM \
            else "kept as recorded (far offshore; no fix supported) - check sheet"
    _pk.append(row_)
_pk = pd.DataFrame(_pk)
if len(_pk):                                                   # name the nearest port (port / landing-site positions)
    def _near_port(a_, b_):
        if not (np.isfinite(a_) and np.isfinite(b_)): return ""
        d_ = {k_: _km(a_, b_, v_[0], v_[1]) for k_, v_ in PORTS.items()}
        k_ = min(d_, key=d_.get)
        return f"{k_} ({d_[k_]:.0f} km)" if d_[k_] <= PORT_MATCH_KM else ""
    _pk["near_port"] = [_near_port(a_, b_) for a_, b_ in zip(_pk["lat_recorded"], _pk["lon_recorded"])]
if len(_pk):
    _setmiss = _pk.loc[_pk["decision"].str.startswith("position set to missing"), "row_id"]
    for rid_, (a_, b_) in _fix.items():
        df.loc[df["row_id"] == rid_, ["lat", "lon", "pos_source"]] = [a_, b_, "corrected"]
    df.loc[df["row_id"].isin(_setmiss), ["lat", "lon"]] = np.nan
    df.loc[df["row_id"].isin(_setmiss), "pos_source"] = "impossible_set_missing"
    _ch = df["row_id"].isin(list(_fix) + list(_setmiss))
    z2_, e2_, l2_ = assign_zones(df.loc[_ch, "lat"], df.loc[_ch, "lon"], layers)
    df.loc[_ch, "maritime_zone"], df.loc[_ch, "over_pak_ecs"], df.loc[_ch, "flag_on_land"] = z2_, e2_, l2_
    df["flag_far_offshore"] = df["lat"].notna() & ~(df["lat"].between(*CORE_LAT) & df["lon"].between(*CORE_LON))
    save_table(_pk, "QC_02k_position_checks_and_corrections", index=False)
    print("   position checks (QC_02k):", _pk["decision"].str.split(" \\(").str[0].value_counts().to_dict())
# ---------------------------------------------------------------- TRACK CHECK OF EVERY POSITION (fishing-day sequence)
# A typing error can also put a position at sea but in the wrong place. Every position of a trip is therefore compared
# with the same vessel's positions on the previous and next fishing days of that trip (within POSITION_TRACK_GAP_DAYS).
# A position is a TRACK OUTLIER when reaching it from the previous day AND leaving it to the next day would need more
# than POSITION_MAX_KM_PER_DAY per day, while the previous and next days are consistent with each other (a single
# spike in an otherwise smooth track). The same typing errors are tested; a candidate is accepted only if it is at sea
# in the fleet area and reachable from both neighbouring days within the speed limit (the closest one wins; a double
# error must be > 50 km better). Unresolved spikes are kept but flagged (flag_track_outlier) and listed in QC_02k.
def _cands(r_, la_r, lo_r):
    c_ = {"other GPS column (HNS)": (r_.get("HNS_lat"), r_.get("HNS_lon")),
          "other GPS column (SNS)": (r_.get("SNS_lat"), r_.get("SNS_lon"))}
    for dl_ in (-2, -1, 1, 2):
        c_[f"latitude {dl_:+d} degree"] = (la_r + dl_, lo_r)
    for nm_, lo_ in (("longitude digits swapped", _swap2(lo_r)), ("longitude +10 degrees", lo_r + 10),
                     ("longitude -10 degrees", lo_r - 10)):
        c_[nm_] = (la_r, lo_)                                  # single typing errors only (conservative)
    out_ = [(nm_, a_, b_) for nm_, (a_, b_) in c_.items()
            if a_ is not None and b_ is not None and np.isfinite(a_) and np.isfinite(b_) and _in_fleet_box(a_, b_)
            and not (np.isclose(a_, la_r) and np.isclose(b_, lo_r))]
    if out_ and layers:
        _z_, _e_, land_ = assign_zones(pd.Series([c[1] for c in out_]), pd.Series([c[2] for c in out_]), layers)
        out_ = [c for c, l_ in zip(out_, land_) if not l_]
    return out_
df["flag_track_outlier"] = False
_tp = (df.loc[df["lat"].notna() & df["Fishing_Date"].notna(), ["trip_id", "Reg_no", "Fishing_Date", "lat", "lon"]]
         .groupby(["trip_id", "Fishing_Date"], as_index=False)
         .agg(Reg_no=("Reg_no", "first"), lat=("lat", "median"), lon=("lon", "median"))
         .sort_values(["trip_id", "Fishing_Date"]).reset_index(drop=True))
_tk, _tfix = [], {}
_mv = []                                                      # observed day-to-day moves within trips (QC_02l)
for tid_, g_ in _tp.groupby("trip_id", sort=False):
    if len(g_) > 1:
        gg_ = g_.sort_values("Fishing_Date")
        dd_ = gg_["Fishing_Date"].diff().dt.days.iloc[1:].to_numpy()
        kk_ = haversine_km(gg_["lat"].iloc[:-1].reset_index(drop=True), gg_["lon"].iloc[:-1].reset_index(drop=True),
                           gg_["lat"].iloc[1:].reset_index(drop=True), gg_["lon"].iloc[1:].reset_index(drop=True)).to_numpy()
        _mv += [k_ / d_ for k_, d_ in zip(kk_, dd_) if 1 <= d_ <= POSITION_TRACK_GAP_DAYS]
_mv = np.array(_mv) if _mv else np.array([])
if POSITION_MAX_KM_PER_DAY == "auto":                         # larger than 95% of the fleet's observed moves (min 100 km)
    V_ = float(max(100.0, np.percentile(_mv, POSITION_SPEED_PERCENTILE))) if len(_mv) >= 50 else 150.0
else:
    V_ = float(POSITION_MAX_KM_PER_DAY)
print(f"   track check speed limit: {V_:.0f} km per fishing day ({POSITION_MAX_KM_PER_DAY}, P{POSITION_SPEED_PERCENTILE})")
if len(_mv):
    save_table(pd.DataFrame({"statistic": ["pairs of fishing days (same trip, <= gap)", "median km per day", "P75", "P90",
                                           "P95", "P99", "maximum", f"share > {V_:.0f} km per day (%)"],
                             "value": [len(_mv), np.median(_mv), *np.percentile(_mv, [75, 90, 95, 99]), _mv.max(),
                                       100 * (_mv > V_).mean()]}).round(1)
                 .pipe(lambda t_: pd.concat([t_, pd.DataFrame({"statistic": ["speed limit used (km per day)"], "value": [round(V_)]})])),
               "QC_02l_day_to_day_vessel_moves", index=False)
    print(f"   day-to-day moves within trips: median {np.median(_mv):.0f} km, P95 {np.percentile(_mv, 95):.0f} km, "
          f"P99 {np.percentile(_mv, 99):.0f} km; > {V_} km/day: {100 * (_mv > V_).mean():.1f}% (QC_02l)")
_recpos = df.loc[df["lat"].notna() & df["Fishing_Date"].notna()].groupby(["trip_id", "Fishing_Date", "lat", "lon"])
_tp_by_trip = {k_: v_ for k_, v_ in _tp.groupby("trip_id", sort=False)}
for (tid_, dte_, la_r, lo_r), rr_ in _recpos:
    g_ = _tp_by_trip[tid_]
    pv_ = g_[g_["Fishing_Date"] < dte_].tail(1); nx_ = g_[g_["Fishing_Date"] > dte_].head(1)
    if not (len(pv_) and len(nx_)):
        continue
    p_, n_ = pv_.iloc[0], nx_.iloc[0]
    g1 = (dte_ - p_["Fishing_Date"]).days; g2 = (n_["Fishing_Date"] - dte_).days
    if g1 > POSITION_TRACK_GAP_DAYS or g2 > POSITION_TRACK_GAP_DAYS:
        continue
    e1 = _km(p_["lat"], p_["lon"], la_r, lo_r); e2 = _km(la_r, lo_r, n_["lat"], n_["lon"])
    d13 = _km(p_["lat"], p_["lon"], n_["lat"], n_["lon"])
    if not (e1 > V_ * g1 and e2 > V_ * g2 and d13 <= V_ * (g1 + g2)):
        continue
    if True:
            r0_ = rr_.iloc[0]
            best_ = None
            # If the record's OTHER GPS column (typed separately) agrees with the recorded position (< 50 km), the
            # position is corroborated by two entries: a typing error is then unlikely, so only the other column
            # could be used (it cannot, as it agrees) -> the position is kept and flagged, never "corrected".
            oth_ = [(r0_.get(f"{c_}_lat"), r0_.get(f"{c_}_lon")) for c_ in ("SNS", "HNS")]
            oth_ = [(a_, b_) for a_, b_ in oth_ if a_ is not None and b_ is not None and np.isfinite(a_) and np.isfinite(b_)
                    and not (np.isclose(a_, la_r) and np.isclose(b_, lo_r))]
            corrob_ = any(_km(a_, b_, la_r, lo_r) < 50 for a_, b_ in oth_) or \
                (len(oth_) == 0 and all(np.isfinite(r0_.get(f"{c_}_lat", np.nan)) for c_ in ("SNS", "HNS")))
            for nm_, a_, b_ in _cands(r0_, la_r, lo_r):
                if corrob_ and not nm_.startswith("other GPS column"):
                    continue
                f1 = _km(p_["lat"], p_["lon"], a_, b_); f2 = _km(a_, b_, n_["lat"], n_["lon"])
                if f1 <= V_ * g1 and f2 <= V_ * g2 and f1 <= e1 / 2 and f2 <= e2 / 2:
                    sc_ = f1 + f2
                    if best_ is None or sc_ < best_[3]:
                        best_ = (nm_, a_, b_, sc_, f1, f2)
            for _, r_ in rr_.iterrows():
                row_ = {"row_id": r_["row_id"], "Fishing_Date": r_["Fishing_Date"], "Reg_no": r_["Reg_no"],
                        "Species": r_.get("Species"), "SNS_GPS_N_Deg": r_.get("SNS_GPS_N_Deg"),
                        "SNS_GPS_E_Deg": r_.get("SNS_GPS_E_Deg"), "HNS_GPS_N_Deg": r_.get("HNS_GPS_N_Deg"),
                        "HNS_GPS_E_Deg": r_.get("HNS_GPS_E_Deg"), "lat_recorded": round(la_r, 4), "lon_recorded": round(lo_r, 4),
                        "problem": f"track outlier: > {V_:.0f} km per day from both the previous and the next fishing day",
                        "track_positions": 2, "track_window": f"previous day -{g1} d, next day +{g2} d",
                        "track_median_lat": round((p_["lat"] + n_["lat"]) / 2, 3), "track_median_lon": round((p_["lon"] + n_["lon"]) / 2, 3),
                        "km_recorded_to_track": round(min(e1, e2)),
                        "km_from_previous_day": round(e1), "km_to_next_day": round(e2)}
                if best_:
                    row_.update({"rule": best_[0], "lat_candidate": round(best_[1], 4), "lon_candidate": round(best_[2], 4),
                                 "lat_corrected": round(best_[1], 4), "lon_corrected": round(best_[2], 4),
                                 "km_corrected_to_track": round(min(best_[4], best_[5])),
                                 "decision": "corrected (rule, track)"})
                    _tfix[r_["row_id"]] = (best_[1], best_[2])
                else:
                    row_["decision"] = ("kept, flagged as track outlier (both GPS columns agree: possibly real) - check sheet"
                                        if corrob_ else "kept, flagged as track outlier (no typing error fits) - check sheet")
                _tk.append(row_)
if _tk:
    _tk = pd.DataFrame(_tk)
    for rid_, (a_, b_) in _tfix.items():
        df.loc[df["row_id"] == rid_, ["lat", "lon", "pos_source"]] = [a_, b_, "corrected"]
    df.loc[df["row_id"].isin(_tk.loc[_tk["decision"].str.startswith("kept, flagged"), "row_id"]), "flag_track_outlier"] = True
    _ch = df["row_id"].isin(list(_tfix))
    if _ch.any():
        z2_, e2_, l2_ = assign_zones(df.loc[_ch, "lat"], df.loc[_ch, "lon"], layers)
        df.loc[_ch, "maritime_zone"], df.loc[_ch, "over_pak_ecs"], df.loc[_ch, "flag_on_land"] = z2_, e2_, l2_
    df["flag_far_offshore"] = df["lat"].notna() & ~(df["lat"].between(*CORE_LAT) & df["lon"].between(*CORE_LON))
    _pk = pd.concat([_pk, _tk], ignore_index=True) if len(_pk) else _tk
    save_table(_pk, "QC_02k_position_checks_and_corrections", index=False)
    print(f"   track check (QC_02k): {len(_tk)} records at track outliers; {len(_tfix)} corrected, "
          f"{int(df['flag_track_outlier'].sum())} kept and flagged")
else:
    print("   track check: no track outliers")
if not any(L["kind"] == "land" for L in layers):
    print("   WARNING: no land layer recognised - positions on land cannot be found. Name the land file with "
          "'land', 'coast', 'country', 'adm' or 'province', or set LAND_SHP in cbop_config.py")
if df["flag_on_land"].any():
    print(f"   positions on land (removed from maps, province from Fishing_Area/Port): {int(df['flag_on_land'].sum())}")
    df.loc[df["flag_on_land"], ["lat", "lon"]] = np.nan
    df.loc[df["flag_on_land"], "pos_source"] = "on_land"
pos_summary = df["pos_source"].value_counts().rename("records").to_frame()
pos_summary.loc[f"SNS-HNS > {MAX_SNS_HNS_KM} km"] = int(df["flag_sns_hns_far"].sum())
pos_summary.loc["position uncertain (unresolved one-dot value; kept, spatial sensitivity)"] = int(df["flag_pos_uncertain"].sum())
pos_summary.loc["track outlier (too far from both neighbouring fishing days; kept, flagged)"] = int(df["flag_track_outlier"].sum())
pos_summary.loc[f"outside {CORE_LAT[0]}-{CORE_LAT[1]}N, {CORE_LON[0]}-{CORE_LON[1]}E (kept, far offshore)"] = int(df["flag_far_offshore"].sum())
save_table(pos_summary, "QC_02b_position_source")
_chk = df.loc[df["flag_on_land"] | df["flag_sns_hns_far"] | df["flag_far_offshore"],
             ["row_id", "Fishing_Date", "Reg_no", "SNS_GPS_N_Deg", "SNS_GPS_E_Deg", "HNS_GPS_N_Deg",
              "HNS_GPS_E_Deg", "lat", "lon", "sns_hns_km", "flag_on_land", "flag_sns_hns_far", "flag_far_offshore"]].copy()
# a longitude 10° too small or large (e.g. 56.2 written for 66.2) is a common one-digit slip: show it for the sheet check
_lon10 = [lo_ for lo_ in (_chk["lon"] + 10, _chk["lon"] - 10)]
_chk["hint"] = np.where(_chk["lon"].notna() & (_lon10[0].between(*CORE_LON) | _lon10[1].between(*CORE_LON)) &
                        ~_chk["lon"].between(*CORE_LON),
                        "longitude may have one wrong digit (±10°): check the sheet", "")
save_table(_chk, "QC_02e_positions_to_check", index=False)

# ================================================================ PROVINCE
df["province"] = np.where(df["lon"].notna(), np.where(df["lon"] >= HUB_RIVER_LON, "Sindh", "Balochistan"), None)
df["province_source"] = np.where(df["lon"].notna(), "GPS", None)
fb = df["province"].isna()
area_key = df["Fishing_Area"].astype(str).str.strip().str.lower()
port_key = df["Port"].astype(str).str.strip().str.lower()
fallback = area_key.map(AREA_PROVINCE).fillna(port_key.map(AREA_PROVINCE))
df.loc[fb & fallback.notna(), "province_source"] = "Fishing_Area/Port"
df.loc[fb, "province"] = fallback[fb]
df["province"] = df["province"].fillna("Unknown")

df["mean_w_kg"] = np.where(df["TN_Count"] > 0, df["TW_kg"] / df["TN_Count"], np.nan)

# ---- save ALL species (for observer coverage, script 02)
df.to_pickle(CLEAN_ALL)
print(f"   all-species clean records: {len(df)} | vessels {df['Reg_no'].nunique()} | "
      f"trips {df['trip_id'].nunique()} | fishing days {df['fishing_day_id'].nunique()}")

# ================================================================ YELLOWFIN SELECTION
sp = df["Species"].astype(str).str.lower()
ln = df["Local_Name"].astype(str).str.lower()
is_yft_sp = sp.str.contains("|".join(YFT_SPECIES_PATTERNS), na=False)
sp_blank = df["Species"].isna() | sp.str.strip().isin(["", "nan"])
is_yft_local = sp_blank & ln.str.contains("|".join(YFT_LOCAL_PATTERNS), na=False)
not_yft = sp.str.contains("|".join(NOT_YFT_PATTERNS), na=False)
yft_mask = (is_yft_sp | is_yft_local) & ~not_yft
save_table(df.loc[~yft_mask, "Species"].fillna("(blank)").value_counts().rename("records").to_frame(),
           "QC_01d_other_species_records")
df["species_source"] = np.where(is_yft_sp, "Species", "Local_Name")
df = df[yft_mask].copy()
logstep("1. yellowfin records", df)

# ---- gear, method and fate of the yellowfin records (QC_09) + optional filters
gm = df.assign(n_lengths=df[["Length_1_cm", "Length_2_cm", "Length_3_cm"]].notna().sum(axis=1)).groupby(
    [df["Fishing_Gear"].fillna("(blank)"), df["Fishing_Method"].fillna("(blank)"), df["Status"].fillna("(blank)")]).agg(
    records=("row_id", "size"), fish_counted=("TN_Count", "sum"), fish_measured=("n_lengths", "sum"),
    first_date=("Fishing_Date", "min"), last_date=("Fishing_Date", "max"))
save_table(gm, "QC_09_gear_method_status")
print(gm[["records", "fish_measured"]].to_string())
for col, keep_ in [("Fishing_Gear", FISHING_GEAR_INCLUDE), ("Fishing_Method", FISHING_METHOD_INCLUDE), ("Status", STATUS_INCLUDE)]:
    if keep_:
        df = df[df[col].astype(str).str.strip().str.lower().isin([k.lower() for k in keep_])].copy()
        logstep(f"   {col} in {keep_}", df)

# zone and province of records
zt = pd.DataFrame({"all_species": pd.read_pickle(CLEAN_ALL)["maritime_zone"].fillna("(no layers / no position)").value_counts(),
                   "yellowfin": df["maritime_zone"].fillna("(no layers / no position)").value_counts()}).fillna(0).astype(int)
save_table(zt, "QC_02f_records_by_maritime_zone")
save_table(pd.crosstab(df["province"], df["province_source"].fillna("none"), margins=True), "QC_02c_province_source")

# ---- repeated catch "signatures" across different trips (same count, weight and >=2 identical lengths)
sig_cols = ["TN_Count", "TW_kg", "Length_1_cm", "Length_2_cm", "Length_3_cm"]
has2 = df[["Length_1_cm", "Length_2_cm"]].notna().all(axis=1)
sig = df.loc[has2].copy()
sig["signature"] = sig[sig_cols].apply(lambda r: "|".join(str(v) for v in r), axis=1)
n_trips = sig.groupby("signature")["trip_id"].nunique()
rep = sig[sig["signature"].isin(n_trips[n_trips > 1].index)]
rep = rep.sort_values(["signature", "Fishing_Date"])[["signature", "row_id", "trip_id", "Fishing_Date", "Reg_no"] + sig_cols]
save_table(rep, "QC_03_repeated_catch_signatures", index=False)
print(f"   yellowfin records whose count+weight+lengths repeat on another trip: {len(rep)} "
      f"({rep['signature'].nunique()} signatures) -> check against original data sheets")
if DROP_REPEATED_SIGNATURES and len(rep):
    keep_first = rep.drop_duplicates("signature", keep="first")["row_id"]
    df = df[~df["row_id"].isin(set(rep["row_id"]) - set(keep_first))].copy()
    logstep("   repeated cross-trip signatures removed", df)

# ================================================================ LENGTHS: long format, conversion to FL, range check
# Crew lengths are CURVED fork length (tape over the body). Every analysis uses STRAIGHT fork length (FL): each
# recorded length is converted once here, FL = 0.781 + 0.9326 x CFL (lab Table L2; cbop_config.py, LENGTH TYPE).
# Records keep the recorded values (Length_1_cm..Length_3_cm) and get the converted ones (FL_1_cm..FL_3_cm);
# lengths (one row per fish) keep the recorded value in CFL_recorded_cm, and FL_cm is straight FL.
L_COLS = ["Length_1_cm", "Length_2_cm", "Length_3_cm"]          # as recorded (curved FL)
FL_COLS = ["FL_1_cm", "FL_2_cm", "FL_3_cm"]                    # converted (straight FL)
for c_rec, c_fl in zip(L_COLS, FL_COLS):
    df[c_fl] = recorded_cfl_to_fl(pd.to_numeric(df[c_rec], errors="coerce"))
keep = ["row_id", "trip_id", "set_id", "fishing_day_id", "Reg_no", "Port", "Fishing_Area", "Fishing_Date",
        "Fishing_Gear", "Fishing_Method", "Status",
        "year", "month", "fishing_season", "monsoon_season", "lat", "lon", "province", "province_source",
        "maritime_zone", "flag_pos_uncertain", "TN_Count", "TW_kg", "mean_w_kg"]
lng = df[keep + L_COLS].melt(id_vars=keep, value_vars=L_COLS, var_name="length_slot", value_name="CFL_recorded_cm")
lng = lng[lng["CFL_recorded_cm"].notna()].copy()
lng["FL_cm"] = recorded_cfl_to_fl(lng["CFL_recorded_cm"])        # straight fork length, used in every analysis
lng["length_slot"] = lng["length_slot"].str.extract(r"(\d)", expand=False).astype(int)
n_meas_before = len(lng)
# Length filter on Length_1_cm, Length_2_cm, Length_3_cm (one fish each):
#   (a) accepted range FL_MIN_RECORDED-FL_MAX_RECORDED (cm, applied to the RECORDED value);
#   (b) LENGTH_FILTER = "IOTC": the IOTC yellowfin size standard (FL; first class 10 cm, interval 2 cm,
#       maximum 239 cm): FL above 239 cm is removed, below 10 cm goes to the first class (no fish removed).
lng["SFL_cm"] = lng["FL_cm"]                                      # same as FL_cm (kept for older tables)
r_user = ~lng["CFL_recorded_cm"].between(FL_MIN_RECORDED, FL_MAX_RECORDED)
r_iotc = (lng["SFL_cm"] > IOTC_YFT_SFL_MAX) if LENGTH_FILTER == "IOTC" else pd.Series(False, index=lng.index)
out_range = r_user | r_iotc
qc_ = lng.loc[out_range, ["row_id", "Fishing_Date", "length_slot", "CFL_recorded_cm", "FL_cm"]].copy()
qc_["reason"] = np.where(r_user[out_range], f"recorded length outside the accepted range {FL_MIN_RECORDED}-{FL_MAX_RECORDED} cm",
                         f"above the IOTC maximum size for yellowfin ({IOTC_YFT_SFL_MAX} cm FL = "
                         f"{IOTC_YFT_CFL_MAX:.0f} cm recorded)")
save_table(qc_, "QC_01c_lengths_out_of_range", index=False)
lng = lng[~out_range].copy()
lng["iotc_class_SFL"] = iotc_class_sfl(lng["FL_cm"]) if LENGTH_FILTER == "IOTC" else np.nan
save_table(pd.DataFrame([
    {"rule": f"accepted range {FL_MIN_RECORDED}-{FL_MAX_RECORDED} cm (recorded curved FL; {FL_MIN:.1f}-{FL_MAX:.1f} cm FL)",
     "fish_removed": int(r_user.sum())},
    {"rule": f"IOTC maximum size {IOTC_YFT_SFL_MAX} cm FL ({IOTC_YFT_CFL_MAX:.0f} cm recorded)"
             + ("" if LENGTH_FILTER == "IOTC" else " - not applied (LENGTH_FILTER = 'user')"),
     "fish_removed": int((r_iotc & ~r_user).sum())},
    {"rule": f"below the IOTC first class ({IOTC_YFT_SFL_MIN} cm FL): assigned to the first class, kept",
     "fish_removed": 0, "fish_assigned_to_first_class": int((lng["SFL_cm"] < IOTC_YFT_SFL_MIN).sum())},
    {"rule": "measured fish kept", "fish_removed": np.nan, "fish_kept": len(lng)}]).assign(source=IOTC_YFT_SOURCE),
    "QC_01e_length_filter_IOTC", index=False)
big = lng["FL_cm"] > FL_FLAG_MAX
save_table(lng.loc[big, ["row_id", "Fishing_Date", "Reg_no", "length_slot", "CFL_recorded_cm", "FL_cm", "TN_Count", "TW_kg"]],
           "QC_01d_lengths_above_known_maximum", index=False)
print(f"   lengths kept but above {FL_FLAG_MAX} cm FL (larger than any yellowfin on record; check sheets): {int(big.sum())}")
print(f"   measured fish: {n_meas_before}, removed: {int(out_range.sum())} (recorded outside {FL_MIN_RECORDED}-{FL_MAX_RECORDED} cm: "
      f"{int(r_user.sum())}; above IOTC maximum {IOTC_YFT_SFL_MAX} cm FL: {int((r_iotc & ~r_user).sum())}), kept: {len(lng)}")
# Length-weight consistency (uses the lab LWR on FL, LWR_MAIN). The recorded catch weight of a record limits what its fish can be:
#   (c) a measured fish whose predicted weight alone is > WCHK_HEAVIER_THAN_RECORD x the whole record's recorded weight
#       cannot belong to that record (e.g. a 220 cm fish in a record of 2 fish, 10 kg): the length is removed;
#   (d) a measured fish whose predicted weight is > WCHK_UNREPRESENTATIVE x the record's mean weight per fish is not
#       representative of the record's catch (e.g. one 253 cm fish in a record of 360 fish, 1,440 kg): it is kept but
#       NOT raised (raising factor 1), so it cannot stand for hundreds of fish.
# Recorded weights run ~0.7 of predicted, so both factors are deliberately generous.
lng["pred_w_kg"] = LWR_MAIN["a_kg"] * lng["FL_cm"] ** LWR_MAIN["b"]
# Only very large fish are tested: for ordinary sizes the crew's recorded weight is less reliable than the length
# (recorded weights run ~0.7 of predicted, and some records give < 0.1 kg per fish), so a mismatch there says the
# WEIGHT is wrong, not the length. Large fish (>= WCHK_MIN_SFL cm straight FL) are rare, carry big raising factors,
# and drive Pmega, the catch curve and the large-fish modes, so their lengths must agree with the record's weight.
_big = lng["FL_cm"] >= WCHK_MIN_SFL
heavy_ = _big & (lng["TW_kg"] > 0) & (lng["pred_w_kg"] > WCHK_HEAVIER_THAN_RECORD * lng["TW_kg"])
unrep_ = _big & (lng["mean_w_kg"] > 0) & (lng["pred_w_kg"] > WCHK_UNREPRESENTATIVE * lng["mean_w_kg"]) & ~heavy_
wchk = lng.loc[heavy_ | unrep_, ["row_id", "Fishing_Date", "length_slot", "FL_cm", "SFL_cm", "TN_Count", "TW_kg",
                                 "mean_w_kg", "pred_w_kg"]].copy()
wchk["decision"] = np.where(heavy_[heavy_ | unrep_],
                            f"removed: fish alone > {WCHK_HEAVIER_THAN_RECORD}x the record's recorded weight",
                            f"kept, not raised: fish > {WCHK_UNREPRESENTATIVE}x the record's mean weight per fish")
save_table(wchk.round(2), "QC_01f_length_weight_consistency", index=False)
lng = lng[~heavy_].copy()
lng["flag_unrepresentative"] = unrep_[~heavy_]
_q1e = pd.read_csv(TAB_DIR / "QC_01e_length_filter_IOTC.csv", encoding="utf-8-sig") if (TAB_DIR / "QC_01e_length_filter_IOTC.csv").exists() else None
if _q1e is not None:
    _q1e = _q1e[_q1e["rule"] != "measured fish kept"]
    _q1e = pd.concat([_q1e, pd.DataFrame([
        {"rule": f"length-weight consistency (fish >= {WCHK_MIN_SFL} cm SFL): fish alone > {WCHK_HEAVIER_THAN_RECORD}x the record's recorded weight (removed)",
         "fish_removed": int(heavy_.sum()), "source": "lab LWR on FL"},
        {"rule": f"length-weight consistency (fish >= {WCHK_MIN_SFL} cm SFL): fish > {WCHK_UNREPRESENTATIVE}x the record's mean weight (kept, raising factor 1)",
         "fish_removed": 0, "fish_not_raised": int(unrep_.sum()), "source": "lab LWR on FL"},
        {"rule": "measured fish kept", "fish_removed": np.nan, "fish_kept": int((~heavy_).sum()), "source": ""}])], ignore_index=True)
    save_table(_q1e, "QC_01e_length_filter_IOTC", index=False)
print(f"   length-weight consistency: {int(heavy_.sum())} lengths removed (heavier than the whole record), "
      f"{int(unrep_.sum())} kept but not raised (QC_01f)")
n_meas = lng.groupby("row_id")["FL_cm"].transform("size")
lng["n_measured"] = n_meas
# record-level raising (kept for comparison)
lng["raise_w_record"] = np.where(lng["TN_Count"] >= n_meas, lng["TN_Count"] / n_meas, 1.0)
lng.loc[lng["flag_unrepresentative"], "raise_w_record"] = 1.0

# ================================================================ CATCH WEIGHTS (see cbop_config.py, "catch weighting")
# 1. Vessel-day raising: one net set per day, so the day's yellowfin catch (all yft records of that vessel-date)
#    is raised from the lengths measured that day. Same as record-level raising when a day has one record.
day = df.groupby("fishing_day_id").agg(day_records=("row_id", "size"), day_TN=("TN_Count", "sum"))
day["day_lengths"] = lng.groupby("fishing_day_id")["FL_cm"].size().reindex(day.index).fillna(0).astype(int)
lng = lng.merge(day, left_on="fishing_day_id", right_index=True, how="left")
lng["raise_w_day"] = np.where(lng["day_TN"] >= lng["day_lengths"], lng["day_TN"] / lng["day_lengths"], 1.0)
lng.loc[lng["flag_unrepresentative"], "raise_w_day"] = 1.0
lng["raise_w"] = lng["raise_w_record"] if RAISE_UNIT == "record" else lng["raise_w_day"]
lng["raise_w_alt"] = lng["raise_w_day"] if RAISE_UNIT == "record" else lng["raise_w_record"]
cap_ = float(np.percentile(lng["raise_w"], RAISE_CAP_PCTL))
lng["raise_w_capped"] = np.minimum(lng["raise_w"], cap_)

# 2. Stratum scaling: fishing season x calendar quarter x 5-degree cell (IOTC size-data strata). Raised numbers are
#    scaled to the stratum's total yellowfin catch, which includes records (and days) with no lengths.
def stratum_of(d_):
    q_ = pd.to_datetime(d_["Fishing_Date"]).dt.quarter.astype(str)
    clat = np.floor(d_["lat"] / STRATUM_CELL_DEG) * STRATUM_CELL_DEG
    clon = np.floor(d_["lon"] / STRATUM_CELL_DEG) * STRATUM_CELL_DEG
    cell = np.where(d_["lat"].notna() & d_["lon"].notna(),
                    clat.map(lambda v: f"{v:.0f}") + "N_" + clon.map(lambda v: f"{v:.0f}") + "E", "no position")
    return d_["fishing_season"].astype(str) + " | Q" + q_ + " | " + pd.Series(cell, index=d_.index)
df["stratum"] = stratum_of(df)
lng["stratum"] = stratum_of(lng)
st_tn = df.groupby("stratum")["TN_Count"].sum()
st = pd.DataFrame({"catch_fish": st_tn, "catch_kg": df.groupby("stratum")["TW_kg"].sum(),
                   "records": df.groupby("stratum").size(),
                   "vessel_days": df.groupby("stratum")["fishing_day_id"].nunique()})
for wc_, out_ in [("raise_w", "w_catch"), ("raise_w_capped", "w_catch_capped"), ("raise_w_alt", "w_catch_alt")]:
    sumw = lng.groupby("stratum")[wc_].sum()
    lng[out_] = lng[wc_] * (lng["stratum"].map(st_tn) / lng["stratum"].map(sumw))
st["fish_measured"] = lng.groupby("stratum").size().reindex(st.index).fillna(0).astype(int)
st["fish_per_tonne"] = st["fish_measured"] / (st["catch_kg"] / 1000)
st["sampled"] = st["fish_measured"] > 0
save_table(st.round(2), "QC_10_strata_catch_and_sampling", )
uns = st[~st["sampled"]]
print(f"   strata: {len(st)}; with lengths {int(st['sampled'].sum())}; unsampled strata catch "
      f"{int(uns['catch_fish'].sum())} fish ({100 * uns['catch_fish'].sum() / max(st['catch_fish'].sum(), 1):.1f}% of yft catch)")

# ================================================================ LENGTH-BASED CATCH WEIGHT (TW_calc_kg)
# TW_kg = crew's visual estimate (kept unchanged); TN_Count = fish counted (used as recorded). TW_calc_kg = TN_Count x
# mean predicted weight of the record's measured fish (lab LWR on FL, CALC_LWR in cbop_config.py); records
# without lengths get their stratum's mean weight per fish. Lengths removed in QC_01f are not used. Compared with
# TW_kg in script 08 (W10) and used for CPUE in kg in script 12 (sensitivity). Reliable summed over many days only.
_cw = calc_catch_weight(df, lng)
for c_ in _cw.columns:
    df[c_] = _cw[c_].to_numpy()
df["ratio_TW_reported_calc"] = np.where(df["TW_calc_kg"] > 0, df["TW_kg"] / df["TW_calc_kg"], np.nan)
_both = (df["TW_kg"] > 0) & (df["TW_calc_kg"] > 0)
qc13 = df.groupby(df["TW_calc_source"].replace("", "not calculated")).agg(
    records=("row_id", "size"), fish_counted=("TN_Count", "sum"), reported_TW_kg=("TW_kg", "sum"),
    calculated_TW_kg=("TW_calc_kg", "sum"), records_extrapolated=("TW_calc_extrapolated", "sum"))
qc13.loc["all records"] = qc13.sum(numeric_only=True)
qc13["calculated_over_reported"] = qc13["calculated_TW_kg"] / qc13["reported_TW_kg"]
qc13["note"] = (f"{CALC_LWR['source']}; W = {CALC_LWR['a_kg']:.4g} x FL^{CALC_LWR['b']:.4g}; extrapolated = a measured "
                f"fish above the lab range ({CALC_LWR['range_cm'][1]} cm FL); TW_kg unchanged")
save_table(qc13.round(3), "QC_13_length_based_catch_weight")
print(f"   length-based catch weight: {_both.sum()} records with both weights; calculated {df.loc[_both, 'TW_calc_kg'].sum()/1000:,.1f} t "
      f"vs reported {df.loc[_both, 'TW_kg'].sum()/1000:,.1f} t (x {df.loc[_both, 'TW_calc_kg'].sum() / df.loc[_both, 'TW_kg'].sum():.2f}); "
      f"{int((df['TW_calc_source'] == 'own lengths').sum())} from own lengths, "
      f"{int(df['TW_calc_source'].str.contains('mean').sum())} from a group mean (QC_13)")

# 3. Day-level checks: with one set per day there should normally be one yft record per vessel-day.
dchk = day.copy()
L_by_row = df.set_index("row_id")[L_COLS]
def same_lengths_repeated(ids):
    sets_ = [tuple(sorted(L_by_row.loc[i].dropna().tolist())) for i in ids]
    sets_ = [t_ for t_ in sets_ if len(t_)]
    return len(sets_) != len(set(sets_))
multi = dchk.index[dchk["day_records"] > 1]
rep_ = {fd: same_lengths_repeated(df.loc[df["fishing_day_id"] == fd, "row_id"]) for fd in multi}
dchk["identical_lengths_in_two_records"] = [bool(rep_.get(fd_, False)) for fd_ in dchk.index]
qc9 = pd.DataFrame({"value": {
    "vessel-days with yellowfin": len(dchk),
    "vessel-days with 1 yft record": int((dchk["day_records"] == 1).sum()),
    "vessel-days with > 1 yft record": int((dchk["day_records"] > 1).sum()),
    "vessel-days with > 3 lengths": int((dchk["day_lengths"] > 3).sum()),
    "vessel-days with 0 lengths": int((dchk["day_lengths"] == 0).sum()),
    "vessel-days where two records have identical lengths": int(dchk["identical_lengths_in_two_records"].sum()),
    "mean yft records per vessel-day": round(float(dchk["day_records"].mean()), 3),
    f"raising factor (fish per measured fish): median / P{RAISE_CAP_PCTL} / max":
        f"{np.median(lng['raise_w']):.1f} / {cap_:.1f} / {lng['raise_w'].max():.1f}",
    "measured fish per tonne of observed yft catch": round(len(lng) / (df["TW_kg"].sum() / 1000), 1)}})
save_table(qc9, "QC_09_vessel_day_sampling")
# QC_09c: what separates the records of one vessel-day? (decides record- vs vessel-day raising)
mr = df[df["fishing_day_id"].isin(multi)].copy()
if len(mr):
    mr["rec_meanL"] = mr[FL_COLS].where((mr[FL_COLS] >= FL_MIN) & (mr[FL_COLS] <= FL_MAX_ANALYSIS)).mean(axis=1)
    g_ = mr.groupby("fishing_day_id")
    def n_distinct(col):
        return int((g_[col].nunique(dropna=False) > 1).sum()) if col in mr else np.nan
    dm = mr["rec_meanL"] - g_["rec_meanL"].transform("mean")
    tn_dm = np.log(mr["TN_Count"].clip(lower=1)) - g_["TN_Count"].transform(lambda v: np.log(v.clip(lower=1)).mean())
    okc = dm.notna() & tn_dm.notna()
    rho_w, p_w = (stats.spearmanr(tn_dm[okc], dm[okc]) if okc.sum() > 10 else (np.nan, np.nan))
    rng_ = g_["rec_meanL"].agg(lambda v: v.max() - v.min() if v.notna().sum() > 1 else np.nan)
    qc9c = pd.DataFrame({"value": {
        "vessel-days with > 1 yft record": len(multi),
        "  of which records have different set_id": n_distinct("set_id"),
        "  of which records have different Status": n_distinct("Status"),
        "  of which records have different Fishing_Time": n_distinct("Fishing_Time"),
        "  of which records have different Fishing_Method": n_distinct("Fishing_Method"),
        "  of which records have different Local_Name (local size names?)": n_distinct("Local_Name"),
        "  of which records have different Species text": n_distinct("Species"),
        "  of which records have different SNS position text": n_distinct("SNS_GPS_N_Deg"),
        "median difference in mean length between records of the same day (cm)": round(float(rng_.median()), 1),
        "Spearman rho, within day: record TN_Count vs record mean length": round(float(rho_w), 3),
        "p value": float(p_w)}})
    save_table(qc9c, "QC_09c_records_within_vessel_day")
    if "Local_Name" in mr:
        ln_ = mr.groupby("Local_Name", dropna=False).agg(records=("row_id", "size"), mean_TN_Count=("TN_Count", "mean"),
                                                         mean_length_cm=("rec_meanL", "mean")).sort_values("records", ascending=False)
        save_table(ln_.round(1), "QC_09d_local_names_on_multi_record_days")
    # QC_F02: within-day relation of record size and fish size;  QC_F03: raising factors
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    axes[0].scatter(tn_dm[okc], dm[okc], s=6, alpha=0.3, color=C_BAR)
    axes[0].axhline(0, color=C_TEXT2, lw=0.8); axes[0].axvline(0, color=C_TEXT2, lw=0.8)
    axes[0].set_xlabel("log TN_Count of record, minus the day's mean"); axes[0].set_ylabel("Record mean FL minus day mean (cm)")
    axes[0].set_title(f"Records on the same vessel-day (Spearman ρ = {rho_w:.2f})", fontsize=9)
    axes[1].hist(np.log10(lng["raise_w_record"]), bins=40, color=C_BAR, edgecolor="white")
    axes[1].set_xlabel("log10 raising factor (fish represented by one measured fish)"); axes[1].set_ylabel("Measured fish")
    axes[1].set_title("Raising factors, record level", fontsize=9)
    fig.tight_layout()
    savefig(fig, "QC_F02_within_day_records_and_raising")
    print(qc9c.to_string())
flag_d = dchk[(dchk["day_records"] > 1) | (dchk["day_lengths"] > 3)].sort_values("day_records", ascending=False)
save_table(flag_d, "QC_09b_vessel_days_to_check")
print(qc9.to_string())

# ================================================================ QC TABLES
w = df[L_COLS]
order = pd.DataFrame({
    "pairs_compared": [w[["Length_1_cm", "Length_2_cm"]].dropna().shape[0], w[["Length_2_cm", "Length_3_cm"]].dropna().shape[0]],
    "first_>=_second": [int((w["Length_1_cm"] >= w["Length_2_cm"]).sum()), int((w["Length_2_cm"] >= w["Length_3_cm"]).sum())]},
    index=["L1 vs L2", "L2 vs L3"])
order["share_%"] = 100 * order["first_>=_second"] / order["pairs_compared"]
order["note"] = "lengths are written largest first; fish were sampled at random"
save_table(order, "QC_06_length_order")

comp = df.groupby("fishing_season").agg(
    records=("row_id", "size"), trips=("trip_id", "nunique"), vessels=("Reg_no", "nunique"),
    fishing_days=("fishing_day_id", "nunique"), fish_counted=("TN_Count", "sum"),
    pct_records_with_length=("Length_1_cm", lambda s: 100 * s.notna().mean()),
    pct_valid_position=("lat", lambda s: 100 * s.notna().mean()))
comp["fish_measured"] = lng.groupby("fishing_season").size()
comp["pct_fish_measured"] = 100 * comp["fish_measured"] / comp["fish_counted"]
save_table(comp.round(1), "QC_04_completeness_by_season")
monthly = pd.crosstab(lng["fishing_season"], lng["month"]).reindex(columns=[8, 9, 10, 11, 12, 1, 2, 3, 4, 5], fill_value=0)
save_table(monthly, "QC_04b_measured_fish_by_season_month")
print(comp.round(1).to_string())

digits = (np.round(lng["CFL_recorded_cm"]) % 10).astype(int)          # recorded values (recording quality)
obs = digits.value_counts().reindex(range(10), fill_value=0)
chi2, p_chi = stats.chisquare(obs)
n05 = obs[0] + obs[5]
binom = stats.binomtest(int(n05), int(obs.sum()), 0.2, alternative="greater")
dp = pd.DataFrame({"count": obs.astype(float), "percent": 100 * obs / obs.sum()})
dp.loc["share_0_or_5_%"] = [n05, 100 * n05 / obs.sum()]
dp.loc["chi2_uniform_10_digits (stat, p)"] = [chi2, p_chi]
dp.loc["binomial_0/5_>20% (p)"] = [np.nan, binom.pvalue]
dp.loc["share_non_integer_lengths_%"] = [np.nan, 100 * ((lng["CFL_recorded_cm"] % 1) > 0).mean()]
save_table(dp.round(4), "QC_05_digit_preference")

fig, ax = plt.subplots(figsize=(5.5, 3.2))
ax.bar(obs.index, 100 * obs / obs.sum(), color=C_BAR, width=0.7)
ax.axhline(10, color=C_TEXT2, lw=1, ls="--")
ax.text(2.5, 10.4, "expected 10% (no rounding)", ha="center", va="bottom", color=C_TEXT2, fontsize=8, bbox=TXT_BOX)   # over digits 1-4 (low bars)
ax.set_xticks(range(10)); ax.set_xlabel("Last digit of recorded length (cm, curved FL as measured)"); ax.set_ylabel("Measured fish (%)")
ax.set_title("Digit preference in recorded lengths")
savefig(fig, "QC_digit_preference")

mw = df.groupby("fishing_season")["mean_w_kg"].describe(percentiles=[0.05, 0.5, 0.95])
save_table(mw.round(2), "QC_07_mean_weight_per_fish")

# ================================================================ RECORDS TO CHECK ON THE DATASHEETS (QC_12)
# One list of the records that most affect the results and look unusual. Nothing is removed here: check each
# against the original sheet, correct the database if needed, and re-run. PRIVATE (contains vessel numbers).
chk = []
def _add(d_, issue, action):
    if len(d_):
        chk.append(d_.assign(issue=issue, action=action))
c1 = ["row_id", "Fishing_Date", "Reg_no", "fishing_season", "lat", "lon", "TN_Count", "TW_kg"]
_pk = pd.read_csv(TAB_DIR / "QC_02k_position_checks_and_corrections.csv", encoding="utf-8-sig") \
    if (TAB_DIR / "QC_02k_position_checks_and_corrections.csv").exists() else pd.DataFrame(columns=["row_id"])
_pk = _pk[[c for c in _pk.columns if c in ("row_id", "problem", "decision", "rule", "lat_corrected", "lon_corrected",
                                            "km_recorded_to_track", "km_corrected_to_track")]]
_left = df.loc[df["flag_far_offshore"] | df["flag_on_land"] | df["row_id"].isin(_pk["row_id"]), c1 + ["lat_raw", "lon_raw"]]
_add(_left.merge(_pk, on="row_id", how="left"),
     "position checked against the vessel's track (decision in QC_02k)",
     "if the decision is not 'corrected', check latitude/longitude on the sheet; a confirmed fix goes in POSITION_CORRECTIONS")
c2 = ["row_id", "Fishing_Date", "Reg_no", "fishing_season", "lat", "lon", "TN_Count", "TW_kg", "length_slot", "CFL_recorded_cm", "FL_cm", "raise_w", "w_catch"]
w95 = float(np.percentile(lng["w_catch"], 95))
_add(lng.loc[lng["SFL_cm"] > CHECK_SFL_LARGE, c2],
     f"very large fish (> {CHECK_SFL_LARGE} cm straight FL)" ,
     "check length on the sheet; if it carries a high weight (w_catch) it moves Pmega and the catch curve")
_add(lng.loc[(lng["SFL_cm"] < CHECK_SFL_SMALL) & (lng["w_catch"] > w95), c2],
     f"very small fish (< {CHECK_SFL_SMALL} cm straight FL) with a high catch weight (> P95 = {w95:.0f})",
     "check species (skipjack, kawakawa, frigate tuna?) and length on the sheet")
mm_ = qc_[qc_["CFL_recorded_cm"].between(MM_LIKE_RANGE[0], MM_LIKE_RANGE[1])]
_add(mm_.merge(df[["row_id", "Reg_no", "fishing_season", "lat", "lon", "TN_Count", "TW_kg"]], on="row_id", how="left")
        .assign(recorded_cm_if_mm=lambda d: d["CFL_recorded_cm"] / 10),
     "removed length looks like millimetres",
     "if the sheet shows millimetres, enter recorded_cm_if_mm in the database (cm) and re-run")
qc12 = pd.concat(chk, ignore_index=True) if chk else pd.DataFrame(columns=c2 + ["issue", "action"])
save_table(qc12, "QC_12_records_to_check_on_sheets", index=False)
print(f"   records/fish to check on the sheets (QC_12, private): {len(qc12)} "
      + str(qc12["issue"].str.split(" \\(").str[0].value_counts().to_dict() if len(qc12) else ""))

# ================================================================ SAVE
save_table(pd.DataFrame(log), "QC_01_filter_log", index=False)
df.to_pickle(CLEAN_RECORDS)
lng.to_pickle(CLEAN_LENGTHS)
lng.to_csv(DAT_DIR / "cbop_yft_lengths_long.csv", index=False, encoding="utf-8-sig")
print(f"\nDone. Yellowfin records: {len(df)} | measured fish: {len(lng)} | trips with yellowfin: {df['trip_id'].nunique()}")
