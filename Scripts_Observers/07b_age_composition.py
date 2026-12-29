"""
07b_age_composition.py  -  Section 3.6.3 / 4.4  age of each fish and catch-at-age (cohort slicing), and a modal
progression check of growth in the observer length frequencies

Why: growth (K) cannot be estimated from these length frequencies (script 07), and the laboratory otoliths have
not been read. Ages can still be given by COHORT SLICING, the standard way tuna catch-at-size is turned into
catch-at-age (as for IOTC assessment inputs before integrated models): each fish's length is converted to an age with
a published growth curve, a = t0 - ln(1 - L/Linf) / K. The observer lengths themselves are then used to TEST the
growth: within each fishing season (Aug-May), the main length mode is followed month by month and its monthly
growth is compared with what each growth curve predicts.

Growth curves (fork length, FL, as published; observer lengths are FL), cbop_config.AGE_GROWTH_SFL:
  MAIN  Farley et al. (2023), IOTC-2023-WPTT25-20: otolith-based VB for the Indian Ocean, Linf 169.8, k 0.35,
        a0 -0.30 (about 60 cm at age 1 and 95 cm at age 2); the growth behind the 2024 IOTC assessment, also used
        in scripts 09 and 10 (AGE_GROWTH_MAIN / PUBLISHED_GROWTH_MAIN in cbop_config.py)
  Oman Sea (regional sensitivity, length-based):
        Kaymaram et al. (2014): Linf 183.3 cm, K 0.45;  Hashemi et al. (2020): Linf 171.0 cm, K 0.54
        (t0 as published: -0.184, -0.18)
Ages are years since hatching; age classes 0, 1, 2, 3, 4+ (AGE_PLUS). Fish at or above Linf go to the plus group.
Weighting: MAIN = WEIGHTING_MAIN (catch-weighted catch-at-length, so shares are shares of the CATCH); unweighted
(each measured fish once) as comparison. Modal progression uses unweighted measured fish (as ELEFAN does).

Caveats (state them in the thesis): cohort slicing ignores the spread of length at age, so neighbouring age
classes are partly mixed (most for ages 2+); results depend on the growth curve, which is why three curves are
shown. The modal check can be disturbed when a new cohort enters the fishery (the main mode then drops back).

Outputs
  tables: A01 growth curves and length at age (FL)               A02 catch-at-age overall, by curve and weighting
          A03 catch-at-age by fishing season (MAIN curve)        A04 by calendar year       A05 by month
          A06 by monsoon season                                  A07 by province and by maritime zone
          A08 age at key lengths (L50 main and sensitivity, catch-weighted mean and median, 95th percentile)
          A09 length modes per season and month (Gaussian mixture)   A10 modal growth per season vs growth curves
  figures: A_F01 growth curves with the observed length range    A_F02 catch-at-age by fishing season
           A_F03 modal progression within seasons, with growth predicted by each curve
           A_F04 age composition by growth curve and weighting
  maps:    A_M01 mean age per 1° cell, A_M02 % age 0 per 1° cell (main curve), A_M03 mean age with the IOTC curve
           (table A11 = the cell values)
  data:    cbop_yft_lengths_with_age.csv (age of every measured fish under each curve; private, like other data files)
Run after 01 (and 07, which it does not need but which explains why published growth is used).
"""
import numpy as np
import pandas as pd
import importlib, cbop_config
importlib.reload(cbop_config)          # always use the latest cbop_config.py (Jupyter caches modules)
from cbop_config import *
from scipy import stats

MPA_MIN_FISH = 50          # measured fish needed in a month to look for modes
MPA_RANGE = (28, 140)      # FL range used for the mixture (= 30-150 cm recorded) (very small and very large fish are rare and spread out)
MPA_MAX_COMP = 3           # up to 3 length modes per month
MPA_MIN_MONTHS = 4         # months with a mode needed for a seasonal growth slope
MONTH_ORDER = [8, 9, 10, 11, 12, 1, 2, 3, 4, 5]
MLAB = {8: "Aug", 9: "Sep", 10: "Oct", 11: "Nov", 12: "Dec", 1: "Jan", 2: "Feb", 3: "Mar", 4: "Apr", 5: "May"}
AGE_LABELS = [str(a) for a in range(AGE_PLUS)] + [f"{AGE_PLUS}+"]
SHORT = {"Kaymaram et al. (2014), Oman Sea": "Kaymaram 2014", "Hashemi et al. (2020), Oman Sea": "Hashemi 2020",
         "Farley et al. (2023), IOTC otoliths": "Farley 2023 (IOTC)"}

rec, lng = load_clean()
lng = lng[np.isfinite(lng["FL_cm"])].copy()
sfl = lng["FL_cm"].to_numpy(float)                 # fork length (FL), the length type of the growth curves
print(f"07b  age composition: {len(lng)} measured fish")


# ---------------------------------------------------------------- growth curves and age of each fish
def t0_of(Linf, K, t0):
    """t0 given, or Pauly (1979) empirical t0 (same equation as script 07)."""
    return t0 if t0 is not None else -10 ** (-0.3922 - 0.2752 * np.log10(Linf) - 1.038 * np.log10(K))


GROWTH = {n_: (L_, K_, t0_of(L_, K_, t_)) for n_, (L_, K_, t_) in AGE_GROWTH_SFL.items()}


def age_of(L_sfl, Linf, K, t0):
    """Age (years) from straight FL; NaN-free: lengths at or above 0.995 Linf get the age of 0.995 Linf (plus group)."""
    Lc = np.minimum(np.asarray(L_sfl, float), 0.995 * Linf)
    return t0 - np.log(1 - Lc / Linf) / K


def age_class(a):
    k_ = np.clip(np.floor(np.asarray(a, float)), 0, AGE_PLUS).astype(int)
    return pd.Categorical([AGE_LABELS[i] for i in k_], categories=AGE_LABELS, ordered=True)


rows = []
for n_, (L_, K_, t0_) in GROWTH.items():
    lng[f"age_{SHORT[n_]}"] = age_of(sfl, L_, K_, t0_)
    r_ = {"growth curve": n_, "Linf_FL": L_, "K": K_, "t0": round(t0_, 3),
          "t0 source": "Pauly (1979) equation" if AGE_GROWTH_SFL[n_][2] is None else "published",
          "fish at or above Linf": int((sfl >= 0.995 * L_).sum())}
    for a_ in range(1, AGE_PLUS + 1):
        Ls = L_ * (1 - np.exp(-K_ * (a_ - t0_)))
        r_[f"FL at age {a_}"] = round(Ls, 1)
    rows.append(r_)
A01 = pd.DataFrame(rows)
A01["used as"] = A01["growth curve"].map(lambda n_: "MAIN (as scripts 09, 10)" if n_ == AGE_GROWTH_MAIN else
                                          ("IOTC otolith-based" if "IOTC" in n_ else "sensitivity"))
save_table(A01, "A01_growth_curves_length_at_age", index=False)
print(A01[["growth curve", "t0"] + [f"FL at age {a}" for a in range(1, AGE_PLUS + 1)]].to_string(index=False))
MAIN_COL = f"age_{SHORT[AGE_GROWTH_MAIN]}"
lng["age_class"] = age_class(lng[MAIN_COL])


# ---------------------------------------------------------------- catch-at-age tables
def age_comp(d, age_col, w=None):
    """Share (%) of fish in each age class, mean and median age (weighted if w given)."""
    w_ = np.ones(len(d)) if w is None else d[w].to_numpy(float)
    cls = age_class(d[age_col])
    tot = w_.sum()
    out = {f"age {lab}": 100 * w_[np.asarray(cls == lab)].sum() / tot if tot > 0 else np.nan for lab in AGE_LABELS}
    out["mean age"] = wmean(d[age_col], w_)
    out["median age"] = wquantile(d[age_col], w_, 0.5)
    out["fish measured"] = len(d)
    if w is not None:
        out["fish in catch (raised)"] = round(tot)
    return out


wt_main = "w_main" if WEIGHTING_MAIN == "catch" else None
wt_other = None if WEIGHTING_MAIN == "catch" else "w_catch"
rows = []
for n_ in GROWTH:
    for lab_, w_ in [(WEIGHT_LABEL + " (MAIN)", wt_main), (OTHER_LABEL, wt_other)]:
        rows.append({"growth curve": n_, "weighting": lab_, **age_comp(lng, f"age_{SHORT[n_]}", w_)})
    rows.append({"growth curve": n_, "weighting": "capped raising factors", **age_comp(lng, f"age_{SHORT[n_]}", "w_catch_capped")})
A02 = pd.DataFrame(rows)
save_table(A02.round(2), "A02_catch_at_age_overall", index=False)
print(A02[["growth curve", "weighting"] + [f"age {l}" for l in AGE_LABELS] + ["mean age"]].round(1).to_string(index=False))


def by_group(col, order=None):
    out = []
    keys = order if order is not None else sorted(lng[col].dropna().unique())
    for g_ in keys:
        d_ = lng[lng[col] == g_]
        if len(d_) == 0:
            continue
        out.append({col: g_, "weighting": "MAIN", **age_comp(d_, MAIN_COL, wt_main)})
        out.append({col: g_, "weighting": "comparison", **age_comp(d_, MAIN_COL, wt_other)})
    t_ = pd.DataFrame(out)
    t_["growth curve"] = AGE_GROWTH_MAIN
    return t_


SEAS = sorted(lng["fishing_season"].dropna().unique())
A03 = by_group("fishing_season", SEAS); save_table(A03.round(2), "A03_catch_at_age_by_fishing_season", index=False)
A04 = by_group("year"); save_table(A04.round(2), "A04_catch_at_age_by_year", index=False)
A05 = by_group("month", [m for m in MONTH_ORDER if m in set(lng["month"])])
A05.insert(1, "month_name", A05["month"].map(MLAB)); save_table(A05.round(2), "A05_catch_at_age_by_month", index=False)
A06 = by_group("monsoon_season", [s for s in SEASON_ORDER if s in set(lng["monsoon_season"])])
save_table(A06.round(2), "A06_catch_at_age_by_monsoon_season", index=False)
parts = []
for c_ in ["province", "maritime_zone"]:
    if c_ in lng and lng[c_].notna().any():
        t_ = by_group(c_).rename(columns={c_: "area"}); t_.insert(0, "grouping", c_); parts.append(t_)
if parts:
    save_table(pd.concat(parts, ignore_index=True).round(2), "A07_catch_at_age_by_area", index=False)

# trend in mean age over fishing seasons (MAIN), for Section 4.3/4.4
ma_ = A03[A03["weighting"] == "MAIN"].reset_index(drop=True)
if len(ma_) >= 3:
    lr_ = stats.linregress(np.arange(len(ma_)), ma_["mean age"])
    print(f"mean age by fishing season (MAIN): {', '.join(f'{v:.2f}' for v in ma_['mean age'])}; "
          f"slope {lr_.slope:+.3f} yr per season, p = {lr_.pvalue:.3f} (season means only, n = {len(ma_)})")

# age at key lengths
keyL = {f"L50 main ({L50:.1f} cm FL)": L50,
        f"L50 sensitivity ({L50_SENS:.1f} cm FL)": L50_SENS,
        "catch-weighted mean length": wmean(lng["FL_cm"], lng["w_main"]),
        "catch-weighted median length": wquantile(lng["FL_cm"], lng["w_main"], 0.5),
        "95th percentile of catch length": wquantile(lng["FL_cm"], lng["w_main"], 0.95)}
rows = []
for k_, Lfl in keyL.items():
    r_ = {"length": k_, "FL_cm": round(Lfl, 1)}
    for n_, (L_, K_, t0_) in GROWTH.items():
        r_[f"age (yr), {SHORT[n_]}"] = round(float(age_of(Lfl, L_, K_, t0_)), 2)
    rows.append(r_)
A08 = pd.DataFrame(rows)
save_table(A08, "A08_age_at_key_lengths", index=False)
print(A08.to_string(index=False))


# ---------------------------------------------------------------- modal progression check
def gmm_1d(x, k, n_init=5, seed=1, iters=300):
    """Gaussian mixture in 1-D by EM (numpy only). Returns (means, sds, weights, loglik)."""
    rng = np.random.default_rng(seed)
    x = np.asarray(x, float); n = len(x)
    best = None
    for _ in range(n_init):
        mu = np.sort(rng.choice(x, k, replace=False)).astype(float)
        sd = np.full(k, max(x.std() / k, 3.0)); wt = np.full(k, 1 / k)
        ll_old = -np.inf
        for _ in range(iters):
            dens = wt * stats.norm.pdf(x[:, None], mu, sd) + 1e-300
            ll = np.log(dens.sum(axis=1)).sum()
            r = dens / dens.sum(axis=1, keepdims=True)
            nk = r.sum(axis=0) + 1e-9
            wt = nk / n
            mu = (r * x[:, None]).sum(axis=0) / nk
            sd = np.sqrt((r * (x[:, None] - mu) ** 2).sum(axis=0) / nk)
            sd = np.maximum(sd, 3.0)          # lengths are rounded to whole cm (and often to 0/5): no spikes
            if abs(ll - ll_old) < 1e-6 * abs(ll):
                break
            ll_old = ll
        if best is None or ll > best[3]:
            o = np.argsort(mu); best = (mu[o], sd[o], wt[o], ll)
    return best


rows = []
for s_ in SEAS:
    prev = None                              # main mode of the previous month in this season (to follow one cohort)
    for mi, m_ in enumerate(MONTH_ORDER):
        x_ = lng.loc[(lng["fishing_season"] == s_) & (lng["month"] == m_), "FL_cm"].to_numpy(float)
        x_ = x_[(x_ >= MPA_RANGE[0]) & (x_ <= MPA_RANGE[1])]
        if len(x_) < MPA_MIN_FISH:
            continue
        fits = []
        for k_ in range(1, MPA_MAX_COMP + 1):
            if len(x_) < 20 * k_:
                break
            mu, sd, wt, ll = gmm_1d(x_, k_)
            bic = -2 * ll + (3 * k_ - 1) * np.log(len(x_))
            if k_ > 1 and wt.min() < 0.10:      # a mode with < 10% of fish is not trusted
                continue
            fits.append((bic, k_, mu, sd, wt))
        bic, k_, mu, sd, wt = min(fits, key=lambda t: t[0])
        juv = [(w_, mu_, sd_) for mu_, sd_, w_ in zip(mu, sd, wt) if 38 <= mu_ <= 103 and w_ >= 0.15]
        if not juv:
            dom = (np.nan, np.nan, np.nan)
        elif prev is None:
            dom = max(juv)                   # first month: the largest juvenile mode
        else:                                # later months: the mode closest to last month's (same cohort)
            dom = min(juv, key=lambda t: abs(t[1] - prev))
        if juv:
            prev = dom[1]
        rows.append({"fishing_season": s_, "month": m_, "month_name": MLAB[m_], "month_index": mi, "n": len(x_),
                     "modes": k_, "mode_means_cm": "; ".join(f"{v:.1f}" for v in mu),
                     "mode_sds_cm": "; ".join(f"{v:.1f}" for v in sd), "mode_shares": "; ".join(f"{v:.2f}" for v in wt),
                     "main_mode_cm": dom[1], "main_mode_sd": dom[2], "main_mode_share": dom[0]})
A09 = pd.DataFrame(rows)
save_table(A09.round(3), "A09_length_modes_by_season_month", index=False)


def expected_cm_per_month(L, Linf, K):
    """VB growth rate at fork length L, in cm FL per month: dL/dt = K (Linf - L)."""
    return K * max(Linf - float(L), 0) / 12


rows = []
pool = []
for s_ in SEAS:
    d_ = A09[(A09["fishing_season"] == s_) & A09["main_mode_cm"].notna()]
    if len(d_) < MPA_MIN_MONTHS:
        continue
    lr_ = stats.linregress(d_["month_index"], d_["main_mode_cm"])
    tq = stats.t.ppf(0.975, len(d_) - 2)
    r_ = {"fishing_season": s_, "months": len(d_), "months_used": ", ".join(d_["month_name"]),
          "mode_first_cm": d_["main_mode_cm"].iloc[0], "mode_last_cm": d_["main_mode_cm"].iloc[-1],
          "observed_cm_per_month": lr_.slope, "CI95_low": lr_.slope - tq * lr_.stderr,
          "CI95_high": lr_.slope + tq * lr_.stderr, "p": lr_.pvalue, "r2": lr_.rvalue ** 2}
    Lbar = d_["main_mode_cm"].mean()
    for n_, (L_, K_, _) in GROWTH.items():
        r_[f"expected cm/month, {SHORT[n_]}"] = expected_cm_per_month(Lbar, L_, K_)
    rows.append(r_)
    pool.append(d_.assign(season=s_))
A10 = pd.DataFrame(rows)
if pool:
    P = pd.concat(pool, ignore_index=True)
    X = np.column_stack([P["month_index"].to_numpy(float)] + [(P["season"] == s_).to_numpy(float) for s_ in P["season"].unique()])
    y = P["main_mode_cm"].to_numpy(float)
    b, res, rk, _ = np.linalg.lstsq(X, y, rcond=None)
    dfree = len(y) - X.shape[1]
    s2 = float(((y - X @ b) ** 2).sum() / max(dfree, 1))
    se = float(np.sqrt(s2 * np.linalg.pinv(X.T @ X)[0, 0]))
    tq = stats.t.ppf(0.975, max(dfree, 1))
    r_ = {"fishing_season": "pooled (season intercepts)", "months": len(y), "months_used": f"{P['season'].nunique()} seasons",
          "observed_cm_per_month": b[0], "CI95_low": b[0] - tq * se, "CI95_high": b[0] + tq * se,
          "p": 2 * stats.t.sf(abs(b[0] / se), max(dfree, 1))}
    for n_, (L_, K_, _) in GROWTH.items():
        r_[f"expected cm/month, {SHORT[n_]}"] = expected_cm_per_month(P["main_mode_cm"].mean(), L_, K_)
    A10 = pd.concat([A10, pd.DataFrame([r_])], ignore_index=True)
    exp_cols = [c for c in A10.columns if c.startswith("expected")]
    A10["consistent with"] = [", ".join(c.replace("expected cm/month, ", "") for c in exp_cols
                                        if pd.notna(r["CI95_low"]) and r["CI95_low"] <= r[c] <= r["CI95_high"]) or "none"
                              for _, r in A10.iterrows()]
A10["note"] = ("main mode = Gaussian-mixture component (38-103 cm FL, >= 15% of fish; unweighted measured fish): "
               "the largest in the first month, then the one closest to the previous month's main mode (follows one "
               "cohort); a flat or negative slope means no cohort could be followed (continuous recruitment)")
save_table(A10.round(3), "A10_modal_growth_vs_growth_curves", index=False)
if len(A10):
    print(A10[["fishing_season", "months", "observed_cm_per_month", "CI95_low", "CI95_high"] +
              [c for c in A10.columns if c.startswith("expected")] + (["consistent with"] if "consistent with" in A10 else [])]
          .round(2).to_string(index=False))

# per-fish ages (private data folder, like the other cleaned data)
keep = ["row_id", "fishing_season", "year", "month", "FL_cm", "w_main"] + [c for c in lng.columns if c.startswith("age_")]
lng[keep].assign(age_class_main=lng["age_class"].astype(str)).to_csv(
    DAT_DIR / "cbop_yft_lengths_with_age.csv", index=False, encoding="utf-8-sig")
print("  saved", DAT_DIR / "cbop_yft_lengths_with_age.csv")


# ---------------------------------------------------------------- figures
AGE_COL = ["#e8f1fa", "#a6cbe8", "#5b9bd5", "#2f6fae", "#1b3f6b"]      # one-hue ramp, clearly different steps (age 0 vs 1)

# A_F01 growth curves with the observed length range
fig, ax = plt.subplots(figsize=(7, 4.2))
ages = np.linspace(0, 8, 200)
styles = {i_: dict(GROWTH_STYLE.get(n_, dict(color=C_TEXT2, ls="-")), lw=2.2 if n_ == AGE_GROWTH_MAIN else 1.4)
          for i_, n_ in enumerate(GROWTH)}      # same colour per curve as G_F04 and the lab figure L04_F06
for i_, (n_, (L_, K_, t0_)) in enumerate(GROWTH.items()):
    Lc = np.maximum(L_ * (1 - np.exp(-K_ * (ages - t0_))), 0)
    ax.plot(ages, Lc, label=f"{n_}" + (" (MAIN)" if n_ == AGE_GROWTH_MAIN else ""), **styles[i_])
q05, q95 = wquantile(lng["FL_cm"], lng["w_main"], 0.05), wquantile(lng["FL_cm"], lng["w_main"], 0.95)
ax.axhspan(q05, q95, color=C_BAR, alpha=0.12, lw=0, label="5-95% of catch length (catch-weighted)")
ax.axhline(L50, color="#0b0b0b", ls=":", lw=1); ax.text(7.9, L50 + 2, f"L50 = {L50:.1f} cm FL", ha="right", fontsize=8, bbox=TXT_BOX)
ax.set_xlabel("Age (years)"); ax.set_ylabel("Fork length (cm)"); ax.set_xlim(0, 8); ax.set_ylim(0, 210)
legend_outside(ax, loc="lower right", fontsize=7.5)
ax.set_title("Growth curves used to give each fish an age", fontsize=10)
fig.tight_layout(); savefig(fig, "A_F01_growth_curves_age")

# A_F02 catch-at-age by fishing season (MAIN curve, MAIN weighting)
d_ = A03[A03["weighting"] == "MAIN"].set_index("fishing_season")
fig, ax = plt.subplots(figsize=(7, 4))
bottom = np.zeros(len(d_))
for j_, lab in enumerate(AGE_LABELS):
    v = d_[f"age {lab}"].to_numpy(float)
    ax.bar(d_.index.astype(str), v, bottom=bottom, color=AGE_COL[j_ % len(AGE_COL)], edgecolor="white", lw=0.6,
           label=f"age {lab}")
    for x_, (b_, v_) in enumerate(zip(bottom, v)):
        if v_ >= 6:
            ax.text(x_, b_ + v_ / 2, f"{v_:.0f}", ha="center", va="center", fontsize=7,
                    color="white" if j_ >= 3 else "#0b0b0b")
    bottom += v
ax.set_ylabel("% of catch (catch-weighted)" if WEIGHTING_MAIN == "catch" else "% of measured fish")
ax.set_ylim(0, 100); ax.legend(frameon=False, fontsize=7, ncol=len(AGE_LABELS), loc="upper center", bbox_to_anchor=(0.5, -0.12))
ax.set_title(f"Catch-at-age by fishing season (cohort slicing, {SHORT[AGE_GROWTH_MAIN]} growth)", fontsize=10)
fig.tight_layout(); savefig(fig, "A_F02_catch_at_age_by_fishing_season")

# A_F03 modal progression within each season
if len(A09):
    ns_ = len(SEAS); ncol = min(2, ns_); nrow = int(np.ceil(ns_ / ncol))     # 2 columns: readable at page width
    fig, axes = plt.subplots(nrow, ncol, figsize=(7.2, 2.6 * nrow), sharex=True, sharey=True, squeeze=False)
    for i_, s_ in enumerate(SEAS):
        ax = axes[i_ // ncol][i_ % ncol]
        d_ = A09[A09["fishing_season"] == s_]
        for _, r_ in d_.iterrows():
            for mu_, w_ in zip(map(float, r_["mode_means_cm"].split("; ")), map(float, r_["mode_shares"].split("; "))):
                ax.scatter(r_["month_index"], mu_, s=12 + 120 * w_, color="#bfbfbf", edgecolor="none", zorder=2)
        dm_ = d_[d_["main_mode_cm"].notna()]
        ax.plot(dm_["month_index"], dm_["main_mode_cm"], "o-", color=C_BAR, ms=4, lw=1.2, zorder=3, label="main mode")
        if len(dm_):
            L0, i0 = dm_["main_mode_cm"].iloc[0], dm_["month_index"].iloc[0]
            for j_, (n_, (L_, K_, t0_)) in enumerate(GROWTH.items()):
                L0s = float(L0); tt = np.arange(i0, 10)
                Ls = L_ - (L_ - L0s) * np.exp(-K_ * (tt - i0) / 12)
                ax.plot(tt, Ls, lw=1, zorder=1, label=f"growth from first mode, {SHORT[n_]}",
                        **{k: v for k, v in styles[j_].items() if k != "lw"})
        ax.set_title(s_, fontsize=8); ax.set_xticks(range(10)); ax.set_xticklabels([MLAB[m][0] for m in MONTH_ORDER], fontsize=8)
    for j_ in range(ns_, nrow * ncol):
        axes[j_ // ncol][j_ % ncol].axis("off")
    for r in range(nrow):
        axes[r][0].set_ylabel("Mode, FL (cm)", fontsize=8)
    h_, l_ = axes[0][0].get_legend_handles_labels()
    h_.append(plt.Line2D([], [], marker="o", ls="", color="#bfbfbf", label="all modes (size = share of fish)"))
    fig.suptitle("Length modes month by month and growth predicted by each curve", fontsize=9)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    lg_ = fig.legend(handles=h_, loc="lower center", ncol=3, frameon=False, fontsize=7, bbox_to_anchor=(0.5, 0.0))
    lg_._keep_outside = True                       # under the panels: inside panel a it covered modes
    savefig(fig, "A_F03_modal_progression")

# A_F04 overall age composition by curve and weighting
d_ = A02[A02["weighting"].str.contains("MAIN") | A02["weighting"].str.startswith("unweighted")]
fig, ax = plt.subplots(figsize=(7, 3.6))
labels = [f"{SHORT[r_['growth curve']]}\n{'catch-weighted' if 'catch' in r_['weighting'] and 'MAIN' in r_['weighting'] else r_['weighting'].split(' (')[0]}"
          for _, r_ in d_.iterrows()]
bottom = np.zeros(len(d_))
for j_, lab in enumerate(AGE_LABELS):
    v = d_[f"age {lab}"].to_numpy(float)
    ax.barh(range(len(d_)), v, left=bottom, color=AGE_COL[j_ % len(AGE_COL)], edgecolor="white", lw=0.6, label=f"age {lab}")
    bottom += v
ax.set_yticks(range(len(d_))); ax.set_yticklabels(labels, fontsize=7); ax.invert_yaxis(); ax.set_xlim(0, 100)
ax.set_xlabel("% of fish"); ax.legend(frameon=False, fontsize=7, ncol=len(AGE_LABELS), loc="upper center", bbox_to_anchor=(0.5, -0.18))
ax.set_title("Age composition: growth curve and weighting", fontsize=10)
fig.tight_layout(); savefig(fig, "A_F04_age_composition_by_curve")

# ---------------------------------------------------------------- maps: age per 1° cell (catch-weighted)
MIN_FISH_CELL_AGE = 30          # fewer fish: a few large fish give spurious mean ages
layers = load_map_layers(verbose=False)
g_ = lng.dropna(subset=["lat", "lon"]).copy()
if len(g_):
    xlim, ylim = map_extent(g_["lat"], g_["lon"], layers)
    g_["clat"] = np.floor(g_["lat"]); g_["clon"] = np.floor(g_["lon"])
    w_ = g_["w_main"].to_numpy(float)
    rows = []
    for (la_, lo_), d_ in g_.groupby(["clat", "clon"]):
        wd = d_["w_main"].to_numpy(float)
        r_ = {"clat": la_, "clon": lo_, "fish_measured": len(d_)}
        for n_ in GROWTH:
            r_[f"mean_age_{SHORT[n_]}"] = wmean(d_[f"age_{SHORT[n_]}"], wd)
        r_["pct_age0_main"] = 100 * wd[np.asarray(age_class(d_[MAIN_COL]) == "0")].sum() / wd.sum()
        r_["pct_age_le1_IOTC"] = 100 * wd[(d_["age_Farley 2023 (IOTC)"] < 2).to_numpy()].sum() / wd.sum() \
            if "age_Farley 2023 (IOTC)" in d_ else np.nan
        rows.append(r_)
    AG = pd.DataFrame(rows)
    save_table(AG.round(3), "A11_age_by_1deg_cell", index=False)

    def age_map(col, title, label, fname, cmap):
        t_ = AG[AG["fish_measured"] >= MIN_FISH_CELL_AGE]
        lons = np.arange(np.floor(xlim[0]), xlim[1] + 1, 1.0); lats = np.arange(np.floor(ylim[0]), ylim[1] + 1, 1.0)
        Z = np.full((len(lats), len(lons)), np.nan)
        for _, r_ in t_.iterrows():
            i, j = int(r_["clat"] - lats[0]), int(r_["clon"] - lons[0])
            if 0 <= i < len(lats) and 0 <= j < len(lons):
                Z[i, j] = r_[col]
        fig, ax = base_map(layers, xlim, ylim, title)
        m = grid_mesh(ax, lons, lats, Z, 1.0, cmap=light_cmap(cmap) if isinstance(cmap, str) else cmap, lw=0.6)
        draw_layers(ax, layers, top=True); layer_legend(ax)
        cb = fig.colorbar(m, ax=ax, shrink=0.75); cb.set_label(label); cb.outline.set_visible(False)
        ax.set_xlim(xlim); ax.set_ylim(ylim)
        savefig(fig, fname, MAP_DIR)

    age_map(MAIN_COL.replace("age_", "mean_age_"),
            f"Mean age, 1° cells ({SHORT[AGE_GROWTH_MAIN].replace(' (', ', ').rstrip(')')} growth; ≥ {MIN_FISH_CELL_AGE} fish)",
            "Mean age (years)", "A_M01_mean_age_1deg", MAP_CMAP["age"])
    age_map("pct_age0_main", f"% age 0 in the catch, 1° cells ({SHORT[AGE_GROWTH_MAIN].replace(' (', ', ').rstrip(')')} growth; ≥ {MIN_FISH_CELL_AGE} fish)",
            "% age 0", "A_M02_pct_age0_1deg", MAP_CMAP["age"])
    # A_M03: the same map with the comparison growth (regional Oman Sea curve if the main is IOTC, and vice versa)
    OTHER_ = "Kaymaram et al. (2014), Oman Sea" if "IOTC" in AGE_GROWTH_MAIN else "Farley et al. (2023), IOTC otoliths"
    if f"mean_age_{SHORT[OTHER_]}" in AG:
        age_map(f"mean_age_{SHORT[OTHER_]}",
                f"Mean age, 1° cells ({SHORT[OTHER_].replace(' (', ', ').rstrip(')')} growth, comparison; ≥ {MIN_FISH_CELL_AGE} fish)",
                "Mean age (years)", "A_M03_mean_age_comparison_growth_1deg", MAP_CMAP["age"])
print("done: A01-A11, A_F01-A_F04, A_M01-A_M03")
