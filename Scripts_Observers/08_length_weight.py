"""
08_length_weight.py  -  Section 3.6.4 length-weight relationship (LWR), condition and weight cross-check
from the crew-based observer data (TN_Count, TW_kg, Length_1-3)
Run after 01. (Laboratory LWR is a separate analysis.)

Records used
  single-fish records   : TN_Count = 1, one length, TW_kg > 0          -> direct (FL, W) pairs
  fully measured records: TN_Count = number of lengths (1-3), TW_kg > 0 -> TW = a * sum(FL_i^b)

Analyses
  W = a FL^b by log-log regression (single fish); outliers |studentised residual| > 3 removed and listed;
  95% CI of a and b; t-test b = 3 (isometry); same model fitted to all fully measured records (non-linear);
  ANCOVA: does b / a differ among monsoon seasons, fishing seasons, provinces? (common slope test, then intercepts)
  Fulton's K = 100 W(g) / FL(cm)^3 and relative condition Kn = W / (a FL^b) by month, season, province
  Robust Theil-Sen fit (log-log) as a check on the OLS b
  QC cross-check (Section 3.5 step 9): recorded mean weight per fish (TW_kg / TN_Count) vs weight predicted from the
  record's fork lengths (FL) with the INDEPENDENT laboratory LWR on FL (LWR_MAIN, main) and with
  Kaymaram et al. (2014) on FL (secondary); own LWR shown alongside -> by season,
  record size (W05c), vessel (W05d), and record size x lab length range (W05e: fully measured and all lengths in
  the lab range / partly measured with measured lengths in range / some lengths outside);
  records < 0.5x or > 2x listed; weight-recording precision (W08)
  Observer lengths are fork length (FL, converted from the recorded curved length in script 01); the own LWR is on FL.
  W10 = reported TW_kg vs length-based catch weight TW_calc_kg (script 01: TN_Count x lab-predicted mean weight) by
  fishing season with bootstrap CI over fishing days; W10b by catch size; W10c sensitivity (own lengths only, inside
  lab range, largest catches removed, other LWRs); W10d every fishing day (private, for sheet checks); figure W_F05
  W05f = the same four numbers as lab script L05 (all records / fully measured inside lab range; all / single fish).
  W09 = mean measured length and recorded vs predicted weight by record size: if measured fish are larger in big
  catches while recorded/predicted falls, the unweighted size composition overstates fish size (see T11d raised).
Outputs: tables/W01-W09 (W05-W05g), figures/W_F01-W_F04
"""
import importlib, cbop_config
importlib.reload(cbop_config)          # always use the latest cbop_config.py (Jupyter caches modules)
from cbop_config import *
from scipy import stats
from scipy.optimize import least_squares

# Independent references for the weight cross-check (cbop_config.py):
#   main      : laboratory LWR on fork length (LWR_MAIN) -> applied to the observer FL
#   secondary : Kaymaram et al. (2014), fork length -> applied to the observer FL
REF_LWR = LWR_MAIN
REF2_LWR = KAYMARAM_LWR_SFL

rec, lng = load_clean()
L_COLS = ["FL_1_cm", "FL_2_cm", "FL_3_cm"]               # fork length (FL) of the measured fish, from script 01
if not all(c_ in rec for c_ in L_COLS):                   # clean records from an older script 01: convert here
    for c_rec, c_fl in zip(["Length_1_cm", "Length_2_cm", "Length_3_cm"], L_COLS):
        rec[c_fl] = recorded_cfl_to_fl(pd.to_numeric(rec[c_rec], errors="coerce"))
r = rec.copy()
r["n_len"] = r[L_COLS].notna().sum(axis=1)
# FL_MAX_ANALYSIS (IOTC maximum, 239 cm FL): the same upper limit as the length table of script 01
r["valid_len"] = r[L_COLS].apply(lambda row: all((FL_MIN <= v <= FL_MAX_ANALYSIS) for v in row.dropna()), axis=1)
ok = (r["TW_kg"] > 0) & (r["TN_Count"] > 0) & r["valid_len"] & (r["n_len"] > 0)
single = r[ok & (r["TN_Count"] == 1) & (r["n_len"] == 1)].copy()
single["FL"] = single[L_COLS].max(axis=1)
single["W"] = single["TW_kg"]
full = r[ok & (r["TN_Count"] == r["n_len"])].copy()
print(f"yellowfin records: {len(r)} | single-fish records: {len(single)} | fully measured records (1-3 fish): {len(full)}")
save_table(pd.Series({"yellowfin_records": len(r), "records_with_weight_and_length": int(ok.sum()),
                      "single_fish_records": len(single), "fully_measured_records_1to3_fish": len(full)}).to_frame("n"),
           "W01_records_used")

# ---------------------------------------------------------------- OLS helper (numpy; no statsmodels needed)
def ols(X, y):
    X = np.column_stack(X); n, p = X.shape
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ beta; df = n - p; s2 = res @ res / df
    cov = s2 * np.linalg.inv(X.T @ X)
    h = np.einsum("ij,jk,ik->i", X, np.linalg.inv(X.T @ X), X)
    stud = res / np.sqrt(s2 * (1 - h))
    return dict(beta=beta, se=np.sqrt(np.diag(cov)), df=df, s2=s2, rss=res @ res, res=res, stud=stud, n=n,
                r2=1 - (res @ res) / ((y - y.mean()) @ (y - y.mean())))

def fit_lwr(d, label):
    """
    log-log LWR with outlier screening in three steps, so that a few impossible length-weight pairs cannot pull b:
      1. lengths above FL_FLAG_MAX (larger than any yellowfin on record, e.g. 280-315 cm) are not used;
      2. robust screen: residuals from a Theil-Sen line (insensitive to bad points); points more than 3 robust SD
         (1.4826 x MAD) away are removed (e.g. a 240 cm fish recorded as 30 kg);
      3. one pass of |studentised residual| > 3 on the OLS fit of the rest.
    """
    x, y = np.log(d["FL"].to_numpy()), np.log(d["W"].to_numpy())
    keep = d["FL"].to_numpy() <= FL_FLAG_MAX
    if keep.sum() >= 10:
        ts_ = stats.theilslopes(y[keep], x[keep])
        rr_ = y - (ts_[1] + ts_[0] * x)
        mad_ = 1.4826 * np.median(np.abs(rr_[keep] - np.median(rr_[keep])))
        if mad_ > 0:
            keep &= np.abs(rr_ - np.median(rr_[keep])) <= 3 * mad_
    m = ols([np.ones_like(x[keep]), x[keep]], y[keep])
    k2_ = np.abs(m["stud"]) <= 3
    idx_ = np.flatnonzero(keep)
    keep[idx_[~k2_]] = False
    out = d[~keep]
    m = ols([np.ones_like(x[keep]), x[keep]], y[keep])
    tcrit = stats.t.ppf(0.975, m["df"])
    lna, b = m["beta"]; se_a, se_b = m["se"]
    t_iso = (b - 3) / se_b
    p_iso = 2 * stats.t.sf(abs(t_iso), m["df"])
    cf = np.exp(m["s2"] / 2)                           # log back-transformation bias correction (Sprugel 1983)
    row = {"model": label, "n": m["n"], "outliers_removed": int((~keep).sum()),
           "FL_min_cm": d["FL"][keep].min(), "FL_max_cm": d["FL"][keep].max(),
           "a_kg": np.exp(lna), "a_95CI_low": np.exp(lna - tcrit * se_a), "a_95CI_high": np.exp(lna + tcrit * se_a),
           "a_g": np.exp(lna) * 1000, "b": b, "b_SE": se_b, "b_95CI_low": b - tcrit * se_b,
           "b_95CI_high": b + tcrit * se_b, "r2": m["r2"], "t_b_eq_3": t_iso, "p_b_eq_3": p_iso,
           "growth_type": ("isometric" if p_iso >= ALPHA else ("positive allometric" if b > 3 else "negative allometric")),
           "bias_correction_factor": cf}
    return row, d[keep], out

rows = []
if len(single) >= 10:
    row, single_k, outl = fit_lwr(single, "single-fish records (log-log OLS)")
    rows.append(row)
    save_table(outl[["row_id", "Fishing_Date", "Reg_no", "FL", "W"]], "W02b_lwr_outliers_removed", index=False)
    A_KG, B = row["a_kg"], row["b"]
else:
    single_k = single
    A_KG = B = np.nan
    print("Too few single-fish records for the LWR.")

# Fully measured records: TW = a * sum(FL_i^b), fitted on the log scale
if len(full) >= 10:
    Lm = full[L_COLS].to_numpy(float); W = full["TW_kg"].to_numpy(float)
    def resid(p):
        a, b = np.exp(p[0]), p[1]
        return np.log(W) - np.log(a * np.nansum(Lm ** b, axis=1))
    p0 = [np.log(A_KG) if np.isfinite(A_KG) else np.log(2e-5), B if np.isfinite(B) else 3.0]
    fit = least_squares(resid, p0)
    J = fit.jac; dof = len(W) - 2; s2 = (fit.fun @ fit.fun) / dof
    cov = s2 * np.linalg.inv(J.T @ J); se = np.sqrt(np.diag(cov)); tcrit = stats.t.ppf(0.975, dof)
    b2 = fit.x[1]; t_iso = (b2 - 3) / se[1]
    rows.append({"model": "fully measured records 1-3 fish (TW = a·ΣFL^b)", "n": len(W), "outliers_removed": 0,
                 "FL_min_cm": np.nanmin(Lm), "FL_max_cm": np.nanmax(Lm),
                 "a_kg": np.exp(fit.x[0]), "a_95CI_low": np.exp(fit.x[0] - tcrit * se[0]),
                 "a_95CI_high": np.exp(fit.x[0] + tcrit * se[0]), "a_g": np.exp(fit.x[0]) * 1000,
                 "b": b2, "b_SE": se[1], "b_95CI_low": b2 - tcrit * se[1], "b_95CI_high": b2 + tcrit * se[1],
                 "r2": np.nan, "t_b_eq_3": t_iso, "p_b_eq_3": 2 * stats.t.sf(abs(t_iso), dof),
                 "growth_type": "isometric" if 2 * stats.t.sf(abs(t_iso), dof) >= ALPHA else
                                ("positive allometric" if b2 > 3 else "negative allometric"),
                 "bias_correction_factor": np.exp(s2 / 2)})
# Robust check: Theil-Sen slope on log-log (insensitive to a minority of bad weights), all single-fish records
if len(single) >= 10:
    ts = stats.theilslopes(np.log(single["W"]), np.log(single["FL"]), alpha=0.95)
    rows.append({"model": "single-fish records, robust Theil-Sen (no outlier removal)", "n": len(single),
                 "outliers_removed": 0, "FL_min_cm": single["FL"].min(), "FL_max_cm": single["FL"].max(),
                 "a_kg": np.exp(ts[1]), "a_g": np.exp(ts[1]) * 1000, "b": ts[0], "b_95CI_low": ts[2], "b_95CI_high": ts[3],
                 "growth_type": "isometric" if ts[2] <= 3 <= ts[3] else ("positive allometric" if ts[0] > 3 else "negative allometric")})
rows.append({"model": "REFERENCE (FL): " + REF_LWR["source"], "a_kg": REF_LWR["a_kg"], "a_g": REF_LWR["a_kg"] * 1000,
             "b": REF_LWR["b"], "FL_min_cm": REF_LWR["range_cm"][0], "FL_max_cm": REF_LWR["range_cm"][1]})
rows.append({"model": "REFERENCE (SFL, not directly comparable): " + REF2_LWR["source"], "a_kg": REF2_LWR["a_kg"],
             "a_g": REF2_LWR["a_kg"] * 1000, "b": REF2_LWR["b"]})
lwr = pd.DataFrame(rows)
save_table(lwr.round(6), "W02_length_weight_relationship", index=False)
print(lwr[["model", "n", "a_kg", "b", "b_95CI_low", "b_95CI_high", "r2", "p_b_eq_3", "growth_type"]].round(5).to_string(index=False))

# ---------------------------------------------------------------- ANCOVA (single fish): season / province effects
def ancova(d, factor):
    d = d[d[factor].notna()].copy()
    lv = [g for g, s in d.groupby(factor) if len(s) >= 5]
    d = d[d[factor].isin(lv)]
    if len(lv) < 2:
        return None
    x, y = np.log(d["FL"].to_numpy()), np.log(d["W"].to_numpy())
    D = pd.get_dummies(d[factor]).astype(float).to_numpy()[:, 1:]
    m0 = ols([np.ones_like(x), x], y)                                     # common line
    m1 = ols([np.ones_like(x), x] + [D[:, i] for i in range(D.shape[1])], y)                # separate intercepts
    m2 = ols([np.ones_like(x), x] + [D[:, i] for i in range(D.shape[1])] +
             [D[:, i] * x for i in range(D.shape[1])], y)                 # separate slopes
    def F(ma, mb):
        df1 = ma["df"] - mb["df"]; Fv = ((ma["rss"] - mb["rss"]) / df1) / (mb["rss"] / mb["df"])
        return Fv, df1, mb["df"], stats.f.sf(Fv, df1, mb["df"])
    Fs, d1s, d2s, ps = F(m1, m2); Fi, d1i, d2i, pi = F(m0, m1)
    return {"factor": factor, "groups": len(lv), "n": len(d),
            "F_slopes": Fs, "df_slopes": f"{d1s},{d2s}", "p_slopes_differ": ps,
            "F_intercepts": Fi, "df_intercepts": f"{d1i},{d2i}", "p_intercepts_differ": pi}

if len(single_k) >= 20:
    anc = [a for a in (ancova(single_k, f) for f in ["monsoon_season", "fishing_season", "province"]) if a]
    if anc:
        save_table(pd.DataFrame(anc).round(5), "W03_lwr_ancova", index=False)
    by = []
    for f_ in ["monsoon_season", "fishing_season", "province"]:
        for g, s_ in single_k.groupby(f_):
            if len(s_) >= 10:
                rr, _, _ = fit_lwr(s_, f"{f_}: {g}")
                by.append(rr)
    if by:
        save_table(pd.DataFrame(by).round(6), "W03b_lwr_by_group", index=False)

# ---------------------------------------------------------------- condition
if len(single_k) and np.isfinite(A_KG):
    c = single_k.copy()
    c["Fulton_K"] = 100 * (c["W"] * 1000) / c["FL"] ** 3
    c["Kn"] = c["W"] / (A_KG * c["FL"] ** B)
    tabs = []
    for f_ in ["month", "monsoon_season", "fishing_season", "province", "maritime_zone"]:
        if f_ in c and c[f_].notna().any():
            t = c.groupby(f_).agg(n=("Fulton_K", "size"), Fulton_K_mean=("Fulton_K", "mean"), Fulton_K_SD=("Fulton_K", "std"),
                                  Kn_mean=("Kn", "mean"), Kn_SD=("Kn", "std"), FL_mean=("FL", "mean")).reset_index()
            t.insert(0, "grouping", f_); t = t.rename(columns={f_: "level"})
            samples = [s_["Kn"].values for _, s_ in c.groupby(f_) if len(s_) >= 3]
            if len(samples) >= 2:
                H, p = stats.kruskal(*samples); t["KW_H_Kn"] = H; t["KW_p_Kn"] = p
            tabs.append(t)
    W04 = pd.concat(tabs).round(4)
    W04["note"] = "indicative only: condition from rounded recorded weights"
    save_table(W04, "W04_condition_by_group", index=False)

# ---------------------------------------------------------------- QC cross-check: observed vs predicted mean weight
# Main check against the laboratory FL relationship (REF_LWR); Kaymaram (FL) and own LWR alongside.
if True:
    # Same record rules as lab script L05 (so W05f reproduces lab Table L12): a length outside FL_MIN-FL_MAX_ANALYSIS is
    # dropped on its own (the record keeps its other lengths); records need TW_kg > 0, TN_Count >= 1, >= 1 valid length.
    Lall_ = r[L_COLS].to_numpy(float)
    Lall_ = np.where((Lall_ >= FL_MIN) & (Lall_ <= FL_MAX_ANALYSIS), Lall_, np.nan)
    nval_ = (~np.isnan(Lall_)).sum(axis=1)
    xok = ((r["TW_kg"] > 0) & (r["TN_Count"] >= 1) & (nval_ >= 1)).to_numpy()
    x = r[xok].copy()
    Lm_ = Lall_[xok]
    x["n_valid_len"] = nval_[xok]
    x["obs_mean_w_kg"] = x["TW_kg"] / x["TN_Count"]
    x["pred_ref_kg"] = np.nanmean(REF_LWR["a_kg"] * Lm_ ** REF_LWR["b"], axis=1)
    x["ratio_obs_ref"] = x["obs_mean_w_kg"] / x["pred_ref_kg"]
    x["pred_kaymaram_kg"] = np.nanmean(REF2_LWR["a_kg"] * Lm_ ** REF2_LWR["b"], axis=1)
    x["ratio_obs_kaymaram"] = x["obs_mean_w_kg"] / x["pred_kaymaram_kg"]
    lo_, hi_ = REF_LWR["range_cm"]
    in_rng = np.all(np.isnan(Lm_) | ((Lm_ >= lo_) & (Lm_ <= hi_)), axis=1)
    fully = (x["n_valid_len"] == x["TN_Count"]).to_numpy()
    # "fully measured, all in lab range" = same subset as L05 'Fully measured, all fish inside lab length range'
    more = (x["n_valid_len"] > x["TN_Count"]).to_numpy()          # data error: more lengths than fish counted
    x["lengths_in_lab_range"] = np.where(more, "more lengths than TN_Count (check sheet)",
                                np.where(in_rng & fully, "fully measured, all in lab range",
                                np.where(in_rng, "partly measured, measured lengths in lab range",
                                         "some lengths outside lab range")))
    save_table(x.loc[more, ["row_id", "Fishing_Date", "Reg_no", "TN_Count", "TW_kg"] + L_COLS],
               "W05g_records_more_lengths_than_TN_Count", index=False)
    if np.isfinite(A_KG):
        x["pred_own_kg"] = np.nanmean(A_KG * Lm_ ** B, axis=1)
        x["ratio_obs_own"] = x["obs_mean_w_kg"] / x["pred_own_kg"]
    x["pred_mean_w_kg"] = x["pred_ref_kg"]                     # used by the figure below
    x["ratio_obs_pred"] = x["ratio_obs_ref"]
    x["flag"] = np.where(x["ratio_obs_ref"] < 0.5, "observed < half predicted",
                         np.where(x["ratio_obs_ref"] > 2, "observed > double predicted", ""))
    x["record_type"] = np.where(x["TN_Count"] == 1, "1 fish", np.where(x["TN_Count"] <= 3, "2-3 fish",
                                np.where(x["TN_Count"] <= 10, "4-10 fish", "> 10 fish")))
    def summ(g):
        o = g["ratio_obs_ref"].describe(percentiles=[0.05, 0.5, 0.95])
        o["pct_flagged"] = 100 * (g["flag"] != "").mean()
        o["median_ratio_vs_Kaymaram2014"] = g["ratio_obs_kaymaram"].median()
        if "ratio_obs_own" in g:
            o["median_ratio_vs_own_LWR"] = g["ratio_obs_own"].median()
        return o
    def gapply(gb, f):                                     # works on every pandas version
        try:
            return gb.apply(f, include_groups=False)
        except TypeError:
            return gb.apply(f)
    s5 = gapply(x.groupby("fishing_season"), summ)
    s5.loc["all"] = summ(x)
    save_table(s5.round(3), "W05_weight_crosscheck_by_season")
    save_table(gapply(x.groupby("record_type"), summ).round(3), "W05c_weight_crosscheck_by_record_size")
    w5e = gapply(x.groupby(["record_type", "lengths_in_lab_range"]), summ)
    save_table(w5e.round(3), "W05e_weight_crosscheck_by_record_size_and_lab_range")
    # W05f: the four numbers reported in the lab chapter (L05 / lab Table L12) - should agree with them
    fm = x["lengths_in_lab_range"] == "fully measured, all in lab range"
    one = x["TN_Count"] == 1
    w5f = pd.DataFrame([{"subset": s_, "records": int(m_.sum()), "median_ratio_lab_LWR": x.loc[m_, "ratio_obs_ref"].median(),
                         "median_ratio_Kaymaram2014": x.loc[m_, "ratio_obs_kaymaram"].median()}
                        for s_, m_ in [("all records", np.ones(len(x), bool)), ("all records, single-fish", one),
                                       ("fully measured, all in lab range", fm),
                                       ("fully measured, all in lab range, single-fish", fm & one)]])
    save_table(w5f.round(3), "W05f_weight_crosscheck_as_lab_L05", index=False)
    print(w5f.round(3).to_string(index=False))
    # W09: were the measured fish larger in big catches? (would make the unweighted size composition too large)
    x["mean_measured_FL"] = np.nanmean(Lm_, axis=1)
    w9 = x.groupby("record_type").agg(records=("row_id", "size"), mean_TN_Count=("TN_Count", "mean"),
                                      mean_measured_FL_cm=("mean_measured_FL", "mean"),
                                      median_measured_FL_cm=("mean_measured_FL", "median"),
                                      mean_recorded_weight_kg=("obs_mean_w_kg", "mean"),
                                      mean_predicted_weight_kg=("pred_ref_kg", "mean"),
                                      median_ratio_recorded_predicted=("ratio_obs_ref", "median"))
    w9 = w9.reindex(["1 fish", "2-3 fish", "4-10 fish", "> 10 fish"]).dropna(how="all")
    rho9, p9 = stats.spearmanr(x["TN_Count"], x["mean_measured_FL"], nan_policy="omit")
    rho9b, p9b = stats.spearmanr(x["TN_Count"], x["ratio_obs_ref"], nan_policy="omit")
    w9.loc["Spearman vs TN_Count (all records)", "mean_measured_FL_cm"] = rho9
    w9.loc["Spearman vs TN_Count (all records)", "median_ratio_recorded_predicted"] = rho9b
    w9.loc["p value", "mean_measured_FL_cm"] = p9
    w9.loc["p value", "median_ratio_recorded_predicted"] = p9b
    save_table(w9.round(4), "W09_measured_length_and_weight_by_record_size")
    w9p = w9.reindex(["1 fish", "2-3 fish", "4-10 fish", "> 10 fish"]).dropna(subset=["records"])
    # two panels instead of two y-axes: (a) mean measured length, (b) median recorded / predicted weight
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 3.6))
    xt_ = [f"{i_}\n(n = {int(n_)})" for i_, n_ in zip(w9p.index, w9p["records"])]
    ax1.bar(range(len(w9p)), w9p["mean_measured_FL_cm"], color=C_BAR)
    ax1.set_xticks(range(len(w9p)), xt_, fontsize=8)
    ax1.set_ylabel("Mean measured fork length (cm)")
    ax1.set_title(f"Measured length (ρ with fish per record = {rho9:.2f})", fontsize=9, loc="left")
    ax2.plot(range(len(w9p)), w9p["median_ratio_recorded_predicted"], "o-", color="#f28e5b", lw=2)
    ax2.axhline(1, color=C_TEXT2, ls=":", lw=0.8)
    ax2.set_xticks(range(len(w9p)), xt_, fontsize=8); ax2.set_ylim(0, 1.2)
    ax2.set_ylabel("Median recorded / predicted weight")
    ax2.set_title("Crew-recorded weight vs length-based weight", fontsize=9, loc="left")
    for a_ in (ax1, ax2):
        a_.set_xlabel("Fish in the catch record")
    fig.suptitle("Fish size and weight recording by catch size", fontsize=10)
    fig.tight_layout()
    savefig(fig, "W_F04_length_and_weight_by_record_size")
    print(w9.round(3).to_string())
    vs = gapply(x.groupby("Reg_no"), summ)
    save_table(vs.sort_values("50%").round(3), "W05d_weight_crosscheck_by_vessel")
    save_table(x.loc[x["flag"] != "", ["row_id", "Fishing_Date", "Reg_no", "TN_Count", "TW_kg"] + L_COLS +
                     ["obs_mean_w_kg", "pred_ref_kg", "ratio_obs_ref", "lengths_in_lab_range", "flag"]].round(
                   {c: 3 for c in ["obs_mean_w_kg", "pred_ref_kg", "ratio_obs_ref"]}),
               "W05b_weight_crosscheck_flagged_records", index=False)
    print(f"weight cross-check vs {REF_LWR['source']}: median recorded/predicted = {x['ratio_obs_ref'].median():.2f}; "
          f"flagged {int((x['flag'] != '').sum())} of {len(x)} records")

    # How precisely were weights recorded? (rounding of TW_kg)
    tw = r.loc[r["TW_kg"] > 0, "TW_kg"]
    prec = pd.Series({"records_with_weight": len(tw),
                      "pct_whole_kg": 100 * (tw % 1 == 0).mean(),
                      "pct_multiple_of_5_kg": 100 * (tw % 5 == 0).mean(),
                      "pct_multiple_of_10_kg": 100 * (tw % 10 == 0).mean(),
                      "single_fish_records_pct_multiple_of_5_kg": 100 * (single["W"] % 5 == 0).mean() if len(single) else np.nan})
    save_table(prec.round(1).to_frame("value"), "W08_weight_recording_precision")

    # Estimated catch weight of measured fish vs recorded
    tot = pd.DataFrame({"recorded_TW_kg": x.groupby("fishing_season")["TW_kg"].sum(),
                        "predicted_from_lengths_raised_kg": (x["pred_ref_kg"] * x["TN_Count"]).groupby(x["fishing_season"]).sum()})
    tot["ratio"] = tot["recorded_TW_kg"] / tot["predicted_from_lengths_raised_kg"]
    save_table(tot.round(2), "W06_catch_weight_recorded_vs_predicted")

# ---------------------------------------------------------------- figures
if len(single_k) and np.isfinite(A_KG):
    fig, a0 = plt.subplots(figsize=(7, 4.5))           # one panel (the log-log fit gives the same b: table W02)
    a0.scatter(single_k["FL"], single_k["W"], s=10, color=C_BAR, alpha=0.5, edgecolor="none", label=f"single-fish records (n = {len(single_k):,})")
    if "outl" in dir() and len(outl):
        a0.scatter(outl["FL"], outl["W"], s=14, marker="x", color=C_NOTMET, label=f"outliers removed (n = {len(outl)}; impossible lengths or weights)")
    xx = np.linspace(single_k["FL"].min(), single_k["FL"].max(), 100)
    a0.plot(xx, A_KG * xx ** B, color="#0b0b0b", lw=1.5, label=f"W = {A_KG:.2e} × FL$^{{{B:.3f}}}$")
    a0.set_xlabel("Fork length (cm)"); a0.set_ylabel("Recorded weight (kg)")
    a0.legend(loc="upper left", fontsize=8.5)
    a0.set_title("Length-weight check, observer single-fish records (rounded weights)")
    savefig(fig, "W_F01_length_weight")

    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    ax.scatter(x["pred_mean_w_kg"], x["obs_mean_w_kg"], s=8, color=C_BAR, alpha=0.4, edgecolor="none")
    lim = [0, np.nanpercentile(np.r_[x["pred_mean_w_kg"], x["obs_mean_w_kg"]], 99.5)]
    ax.plot(lim, lim, color="#0b0b0b", lw=1); ax.plot(lim, [2 * v for v in lim], color=C_TEXT2, ls=":", lw=0.8)
    ax.plot(lim, [0.5 * v for v in lim], color=C_TEXT2, ls=":", lw=0.8)
    ax.set_xlim(lim); ax.set_ylim(lim)
    n_out_ = int(((x["pred_mean_w_kg"] > lim[1]) | (x["obs_mean_w_kg"] > lim[1])).sum())
    if n_out_:
        ax.text(0.98, 0.02, f"axes end at the 99.5th percentile\n({n_out_} records beyond)", transform=ax.transAxes,
                fontsize=7.5, va="bottom", ha="right", color=C_TEXT2)
    ax.set_xlabel("Predicted mean weight per fish (kg, laboratory LWR on FL)"); ax.set_ylabel("Recorded TW_kg / TN_Count (kg)")
    ax.set_xlabel("Predicted mean weight per fish (kg)"); ax.set_ylabel("Recorded weight per fish (kg)")
    from matplotlib.lines import Line2D as _L
    ax.legend(handles=[_L([], [], color="#0b0b0b", lw=1, label="1:1"), _L([], [], color=C_TEXT2, ls=":", lw=0.8, label="×2 and ×0.5")],
              loc="upper left", fontsize=8.5)
    ax.set_title("Recorded vs predicted weight per fish (laboratory LWR)")
    savefig(fig, "W_F02_weight_crosscheck")

    cm = c.groupby("month")["Kn"].agg(["mean", "std", "size"]).reindex([8, 9, 10, 11, 12, 1, 2, 3, 4, 5]).dropna()
    if len(cm):
        fig, ax = plt.subplots(figsize=(6.5, 3.5))
        lab = {8: "Aug", 9: "Sep", 10: "Oct", 11: "Nov", 12: "Dec", 1: "Jan", 2: "Feb", 3: "Mar", 4: "Apr", 5: "May"}
        xs = np.arange(len(cm))
        ax.errorbar(xs, cm["mean"], yerr=cm["std"] / np.sqrt(cm["size"]) * 1.96, fmt="o-", color=C_BAR, lw=1.5, ms=5, capsize=3)
        ax.axhline(1, color=C_TEXT2, ls="--", lw=0.8)
        ax.set_xticks(xs, [lab[m] for m in cm.index]); ax.set_ylabel("Relative condition Kn (mean ± 95% CI)")
        ax.set_title("Observer Kn from crew-recorded weights (not a biological condition index)", fontsize=9)
        savefig(fig, "W_F03_condition_by_month")

# ---------------------------------------------------------------- W10: reported TW_kg vs length-based catch weight
# TW_calc_kg (script 01) = TN_Count x mean lab-predicted weight of the record's measured fish (stratum mean when the
# record has no lengths). TN_Count is used as recorded; TW_kg is the crew's visual estimate and is not changed.
# Ratios use records with both weights. CI = bootstrap of fishing days (records of one day resampled together).
if "TW_calc_kg" not in rec:
    print("NOTE: clean records have no TW_calc_kg - rerun script 01. Calculating it here (no stratum fallback).")
    _cw = calc_catch_weight(rec, lng)
    for c_ in _cw.columns:
        rec[c_] = _cw[c_].to_numpy()
rng10 = np.random.default_rng(20261205)
N_BOOT_W10 = 1000
cw = rec[(rec["TW_kg"] > 0) & (rec["TW_calc_kg"] > 0)].copy()


def ratio_ci(d):
    """calculated / reported total with a 95% CI from resampling fishing days."""
    dd = d.groupby("fishing_day_id")[["TW_kg", "TW_calc_kg"]].sum().to_numpy(float)
    est = dd[:, 1].sum() / dd[:, 0].sum()
    if len(dd) < 10:
        return est, np.nan, np.nan
    S = dd[rng10.integers(0, len(dd), size=(N_BOOT_W10, len(dd)))].sum(axis=1)
    v = S[:, 1] / S[:, 0]
    return est, np.percentile(v, 2.5), np.percentile(v, 97.5)


def w10_summary(g):
    est, lo, hi = ratio_ci(g)
    return pd.Series({"records": len(g), "fishing_days": g["fishing_day_id"].nunique(), "fish_counted": g["TN_Count"].sum(),
                      "reported_t": g["TW_kg"].sum() / 1000, "calculated_t": g["TW_calc_kg"].sum() / 1000,
                      "calculated_over_reported": est, "CI95_low": lo, "CI95_high": hi,
                      "median_record_ratio_reported_over_calc": (g["TW_kg"] / g["TW_calc_kg"]).median(),
                      "pct_records_own_lengths": 100 * (g["TW_calc_source"] == "own lengths").mean(),
                      "pct_records_extrapolated": 100 * g["TW_calc_extrapolated"].mean()})


w10 = gapply(cw.groupby("fishing_season"), w10_summary)
w10.loc["all seasons"] = w10_summary(cw)
w10.loc["all records with TW_calc_kg (incl. no reported weight)", "calculated_t"] = rec["TW_calc_kg"].sum() / 1000
w10["note"] = ("TW_calc_kg = TN_Count x mean predicted weight (" + CALC_LWR["source"] + "); TN_Count as recorded; "
               "CI = bootstrap of fishing days; use totals, not single days")
save_table(w10.round(3), "W10_reported_vs_length_based_catch_weight_by_season")
print(w10[["records", "reported_t", "calculated_t", "calculated_over_reported", "CI95_low", "CI95_high"]].round(2).to_string())

# W10b: by catch size (where does the difference come from?)
cw["catch_size"] = pd.cut(cw["TN_Count"], [0, 1, 5, 10, 30, 100, np.inf], labels=["1", "2-5", "6-10", "11-30", "31-100", ">100"])
w10b = gapply(cw.groupby("catch_size", observed=True), w10_summary)
w10b["share_of_total_difference_pct"] = 100 * (w10b["calculated_t"] - w10b["reported_t"]) / (
    w10b["calculated_t"].sum() - w10b["reported_t"].sum())
save_table(w10b.round(3), "W10b_reported_vs_length_based_by_catch_size")
print(w10b[["records", "calculated_over_reported", "median_record_ratio_reported_over_calc", "share_of_total_difference_pct"]].round(2).to_string())

# W10c: sensitivity of calculated / reported (records with a reported weight)
_has_w = rec["TW_kg"] > 0
_inrng = ~rec["TW_calc_extrapolated"].astype(bool) & (rec["TW_calc_source"] == "own lengths")
_p99 = rec.loc[_has_w, "TN_Count"].quantile(0.99)
sc10 = [("Main: lab LWR on FL, all records", rec["TW_calc_kg"], _has_w),
        ("Records with their own lengths only (no group mean)", rec["TW_calc_kg"], _has_w & (rec["TW_calc_source"] == "own lengths")),
        (f"Only records with all lengths inside the lab range (<= {CALC_LWR['range_cm'][1]} cm FL)", rec["TW_calc_kg"], _has_w & _inrng),
        (f"Largest 1% of catches removed (TN_Count > {_p99:.0f})", rec["TW_calc_kg"], _has_w & (rec["TN_Count"] <= _p99))]
_alt10 = [("IOTC standard LWR, Chassot et al. 2016 (FL)", IOTC_LWR_SFL, "FL_cm"),
          ("Kaymaram et al. 2014, Oman Sea (FL)", KAYMARAM_LWR_SFL, "FL_cm")]
if "CFL_recorded_cm" in lng:
    _alt10.insert(0, ("Lab LWR on curved FL, applied to the recorded (curved) lengths", LAB_LWR_CFL, "CFL_recorded_cm"))
for lab_, lwr_, col_ in _alt10:
    sc10.append((lab_, calc_catch_weight(rec, lng, lwr=lwr_, length_col=col_)["TW_calc_kg"].set_axis(rec.index), _has_w))
rows10c = []
for lab_, tw_, m_ in sc10:
    m_ = m_ & (tw_ > 0)
    est, lo, hi = ratio_ci(rec.loc[m_].assign(TW_calc_kg=tw_[m_]))
    rows10c.append({"scenario": lab_, "records": int(m_.sum()), "reported_t": rec.loc[m_, "TW_kg"].sum() / 1000,
                    "calculated_t": tw_[m_].sum() / 1000, "calculated_over_reported": est, "CI95_low": lo, "CI95_high": hi})
w10c = pd.DataFrame(rows10c)
w10c["note"] = "scenarios cover different records: compare the ratios, not the totals"
save_table(w10c.round(3), "W10c_length_based_catch_weight_sensitivity", index=False)
print(w10c[["scenario", "records", "calculated_over_reported", "CI95_low", "CI95_high"]].round(2).to_string(index=False))

# W10d: every fishing day (PRIVATE: vessel numbers). For datasheet checks, not for reporting single days.
w10d = rec.groupby("fishing_day_id").agg(Reg_no=("Reg_no", "first"), Fishing_Date=("Fishing_Date", "first"),
                                         fishing_season=("fishing_season", "first"), records=("row_id", "size"),
                                         TN_Count=("TN_Count", "sum"), lengths=("n_len_calc", "sum"),
                                         TW_kg_reported=("TW_kg", "sum"), TW_calc_kg=("TW_calc_kg", "sum"),
                                         sources=("TW_calc_source", lambda s: "; ".join(sorted(set(s) - {""}))))
w10d["ratio_reported_over_calc"] = np.where((w10d["TW_calc_kg"] > 0) & (w10d["TW_kg_reported"] > 0),
                                            w10d["TW_kg_reported"] / w10d["TW_calc_kg"], np.nan)
w10d["check"] = np.where(w10d["ratio_reported_over_calc"] < 0.5, "reported < half calculated",
                         np.where(w10d["ratio_reported_over_calc"] > 2, "reported > double calculated", ""))
save_table(w10d.round({c_: 3 for c_ in ["TW_kg_reported", "TW_calc_kg", "ratio_reported_over_calc"]}).reset_index(),
           "W10d_reported_vs_calculated_by_fishing_day", index=False)

# W_F05: reported vs length-based catch by fishing season (one panel)
_s = w10.drop(index=[i for i in w10.index if str(i).startswith("all")])
fig, ax = plt.subplots(figsize=(7, 4))
xs = np.arange(len(_s))
ax.bar(xs - 0.2, 1000 * _s["reported_t"], width=0.4, color=C_BAR, label="reported by crew (visual estimate)")
ax.bar(xs + 0.2, 1000 * _s["calculated_t"], width=0.4, color="#f28e5b", label="length-based (count x lab-predicted weight)")
ax.set_xticks(xs, _s.index)
ax.set_xlabel("Fishing season (Aug-May)"); ax.set_ylabel("Yellowfin catch of observed vessels (kg)")
ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:,.0f}"))
ax.set_ylim(0, 1300 * float(np.nanmax(_s[["reported_t", "calculated_t"]].to_numpy(float))))
ax.legend(loc="upper left", fontsize=8.5, ncol=1)
ax.set_title("Reported and length-based yellowfin catch weight")
savefig(fig, "W_F05_reported_vs_length_based_catch")

# Save LWR for other scripts
if np.isfinite(A_KG):
    pd.DataFrame([{"a_kg": A_KG, "b": B, "source": "observer single-fish records (recorded weights; not used for conversions)",
                   "ref_a_kg": REF_LWR["a_kg"], "ref_b": REF_LWR["b"],
                   "ref_source": REF_LWR["source"] + " - use for length-to-weight (FL, within its length range)"}]).to_csv(
        TAB_DIR / "W07_lwr_parameters_for_other_scripts.csv", index=False)
print("Done.")
