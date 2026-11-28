"""
01_clean_and_quality_check.py  -  Section 3.5 processing and data-quality assessment (observer data)

Run first. Order: all species are cleaned first (dates, closed season, trips, GPS, maritime zone, province)
and saved for the observer coverage summary (script 02); then yellowfin records are selected and lengths processed.

Outputs (tables/):
  QC_00  records dated in the closed season (Jun-Jul)          QC_01  records kept at each step
  QC_01b exact duplicates removed                              QC_01c lengths outside FL range
  QC_02  GPS parsing flags   QC_02b position source   QC_02c province source
  QC_02d GPS text vs decimal degrees (every record)            QC_02e positions to check
  QC_02f records by maritime zone (all species / yellowfin)
  QC_03  yellowfin catch records repeated on another trip      QC_04 completeness by fishing season
  QC_05  digit preference   QC_06 length order   QC_07 mean weight per fish
"""
import numpy as np
import pandas as pd
from scipy import stats
import importlib, cbop_config
importlib.reload(cbop_config)          # always use the latest cbop_config.py (Jupyter caches modules)
from cbop_config import *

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
# No Trip_Number column: trip start = Fishing_Date - (Fishing_Day - 1).
# Records of one vessel whose estimated start dates are within 3 days belong to the same trip.
if "Trip_Number" in df.columns and df["Trip_Number"].notna().any():
    df["trip_id"] = df["Trip_Number"].map(str)
    df["trip_start_est"] = df.groupby("trip_id")["Fishing_Date"].transform("min")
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
if df["flag_on_land"].any():
    print(f"   positions on land (removed from maps, province from Fishing_Area/Port): {int(df['flag_on_land'].sum())}")
    df.loc[df["flag_on_land"], ["lat", "lon"]] = np.nan
    df.loc[df["flag_on_land"], "pos_source"] = "on_land"
pos_summary = df["pos_source"].value_counts().rename("records").to_frame()
pos_summary.loc[f"SNS-HNS > {MAX_SNS_HNS_KM} km"] = int(df["flag_sns_hns_far"].sum())
pos_summary.loc["position uncertain (unresolved one-dot value; kept, spatial sensitivity)"] = int(df["flag_pos_uncertain"].sum())
pos_summary.loc[f"outside {CORE_LAT[0]}-{CORE_LAT[1]}N, {CORE_LON[0]}-{CORE_LON[1]}E (kept, far offshore)"] = int(df["flag_far_offshore"].sum())
save_table(pos_summary, "QC_02b_position_source")
save_table(df.loc[df["flag_on_land"] | df["flag_sns_hns_far"],
                  ["row_id", "Fishing_Date", "Reg_no", "SNS_GPS_N_Deg", "SNS_GPS_E_Deg", "HNS_GPS_N_Deg",
                   "HNS_GPS_E_Deg", "sns_hns_km", "flag_on_land", "flag_sns_hns_far"]],
           "QC_02e_positions_to_check", index=False)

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

# ================================================================ LENGTHS: long format + range check
L_COLS = ["Length_1_cm", "Length_2_cm", "Length_3_cm"]
keep = ["row_id", "trip_id", "set_id", "fishing_day_id", "Reg_no", "Port", "Fishing_Area", "Fishing_Date",
        "Fishing_Gear", "Fishing_Method", "Status",
        "year", "month", "fishing_season", "monsoon_season", "lat", "lon", "province", "province_source",
        "maritime_zone", "flag_pos_uncertain", "TN_Count", "TW_kg", "mean_w_kg"]
lng = df[keep + L_COLS].melt(id_vars=keep, value_vars=L_COLS, var_name="length_slot", value_name="FL_cm")
lng = lng[lng["FL_cm"].notna()].copy()
lng["length_slot"] = lng["length_slot"].str.extract(r"(\d)", expand=False).astype(int)
n_meas_before = len(lng)
out_range = ~lng["FL_cm"].between(FL_MIN, FL_MAX)
save_table(lng.loc[out_range, ["row_id", "Fishing_Date", "length_slot", "FL_cm"]], "QC_01c_lengths_out_of_range", index=False)
lng = lng[~out_range].copy()
print(f"   measured fish: {n_meas_before}, outside {FL_MIN}-{FL_MAX} cm removed: {int(out_range.sum())}, kept: {len(lng)}")
n_meas = lng.groupby("row_id")["FL_cm"].transform("size")
lng["n_measured"] = n_meas
lng["raise_w"] = np.where(lng["TN_Count"] >= n_meas, lng["TN_Count"] / n_meas, 1.0)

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

digits = (np.round(lng["FL_cm"]) % 10).astype(int)
obs = digits.value_counts().reindex(range(10), fill_value=0)
chi2, p_chi = stats.chisquare(obs)
n05 = obs[0] + obs[5]
binom = stats.binomtest(int(n05), int(obs.sum()), 0.2, alternative="greater")
dp = pd.DataFrame({"count": obs.astype(float), "percent": 100 * obs / obs.sum()})
dp.loc["share_0_or_5_%"] = [n05, 100 * n05 / obs.sum()]
dp.loc["chi2_uniform_10_digits (stat, p)"] = [chi2, p_chi]
dp.loc["binomial_0/5_>20% (p)"] = [np.nan, binom.pvalue]
dp.loc["share_non_integer_lengths_%"] = [np.nan, 100 * ((lng["FL_cm"] % 1) > 0).mean()]
save_table(dp.round(4), "QC_05_digit_preference")

fig, ax = plt.subplots(figsize=(5.5, 3.2))
ax.bar(obs.index, 100 * obs / obs.sum(), color=C_BAR, width=0.7)
ax.axhline(10, color=C_TEXT2, lw=1, ls="--")
ax.text(9.4, 10.4, "expected 10%", ha="right", color=C_TEXT2, fontsize=8)
ax.set_xticks(range(10)); ax.set_xlabel("Last digit of curved fork length (cm)"); ax.set_ylabel("Measured fish (%)")
ax.set_title("Digit preference in recorded fork lengths")
savefig(fig, "QC_digit_preference")

mw = df.groupby("fishing_season")["mean_w_kg"].describe(percentiles=[0.05, 0.5, 0.95])
save_table(mw.round(2), "QC_07_mean_weight_per_fish")

# ================================================================ SAVE
save_table(pd.DataFrame(log), "QC_01_filter_log", index=False)
df.to_pickle(CLEAN_RECORDS)
lng.to_pickle(CLEAN_LENGTHS)
lng.to_csv(DAT_DIR / "cbop_yft_lengths_long.csv", index=False, encoding="utf-8-sig")
print(f"\nDone. Yellowfin records: {len(df)} | measured fish: {len(lng)} | trips with yellowfin: {df['trip_id'].nunique()}")
