"""
lab_tools.py  —  shared helper functions for the lab scripts L01–L06
====================================================================
Reading the database, matching column names, regressions (numpy OLS,
Theil–Sen), ANCOVA, Kruskal–Wallis + Dunn, chi-square tests with effect
sizes, logistic maturity ogive, and writing Excel with openpyxl.
Uses only numpy, pandas, scipy and matplotlib (no statsmodels).
"""
import os
import re
import warnings

import numpy as np
import pandas as pd
from scipy import stats, optimize

# Same figure style as the observer scripts (fig_style.py is the same file in both folders): ggplot theme_bw look,
# short titles (also saved to Figures/_figure_titles.csv for the captions), grey panel strips, light grid.
import matplotlib
import importlib as _il, fig_style
_il.reload(fig_style)                    # always the latest fig_style.py, even if Jupyter has an older copy loaded
# FIGURE TITLES: True = short bold title inside each figure (while checking results); False = no titles inside the
# figures, as in a thesis or journal (the title goes in the caption; all titles stay in _figure_titles.csv and the
# figure index). The environment variable FIG_TITLES=0 also switches them off.
FIG_TITLES = os.environ.get("FIG_TITLES", "1") not in ("0", "false", "False", "no")
fig_style.SHOW_TITLES = FIG_TITLES
matplotlib.rcParams.update({"boxplot.boxprops.color": "#5b9bd5"})


# ---------------------------------------------------------------------------
# Files and columns
# ---------------------------------------------------------------------------
def norm(s):
    """Lower-case and drop everything except letters and digits."""
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


def match_columns(df, wanted):
    """Return {key: actual column} for each key in `wanted` found in df."""
    lookup = {norm(c): c for c in df.columns}
    found = {}
    for key, header in wanted.items():
        n = norm(header)
        if n in lookup:
            found[key] = lookup[n]
    return found


def parse_dates(s):
    """Parse a date column that may hold datetimes, text or Excel serial numbers."""
    if np.issubdtype(np.asarray(s).dtype, np.datetime64):
        return pd.to_datetime(s, errors="coerce")
    import datetime as _dt
    vals = []
    for v in s:
        if v is None or (isinstance(v, float) and np.isnan(v)) or v is pd.NaT:
            vals.append(pd.NaT)
        elif isinstance(v, (pd.Timestamp, _dt.datetime, _dt.date, np.datetime64)):
            vals.append(pd.Timestamp(v))
        elif isinstance(v, (int, float, np.integer, np.floating)):
            vals.append(pd.Timestamp("1899-12-30") + pd.Timedelta(days=float(v))
                        if 20000 < float(v) < 80000 else pd.NaT)
        else:
            t = str(v).strip()
            if not t:
                vals.append(pd.NaT)
                continue
            iso = re.match(r"^\d{4}[-/.]\d{1,2}[-/.]\d{1,2}", t) is not None
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    vals.append(pd.to_datetime(t, dayfirst=not iso, yearfirst=iso))
                except (ValueError, TypeError, OverflowError):
                    vals.append(pd.NaT)
    return pd.to_datetime(pd.Series(vals, index=s.index), errors="coerce")


def ensure_dirs(cfg):
    for d in (cfg.OUT_DIR, cfg.TAB_DIR, cfg.FIG_DIR, cfg.DATA_DIR):
        os.makedirs(d, exist_ok=True)


def load_clean(cfg):
    """Read the cleaned lab table written by L01."""
    if not os.path.exists(cfg.CLEAN_FILE):
        raise FileNotFoundError(f"{cfg.CLEAN_FILE} not found — run L01_lab_clean_qc.py first.")
    df = pd.read_csv(cfg.CLEAN_FILE)
    df["date"] = pd.to_datetime(df["date"], errors="coerce")
    return df


def save_excel(sheets, path):
    """Write {sheet name: DataFrame} to one workbook (openpyxl)."""
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        for name, d in sheets.items():
            if d is None:
                continue
            if not isinstance(d, pd.DataFrame):
                d = pd.DataFrame(d)
            d.to_excel(xw, sheet_name=str(name)[:31], index=False)
    print(f"  saved {path}")


def key_row(item, value, note=""):
    return {"Item": item, "Value": value, "Note": note}


def fmt_p(p):
    if p is None or (isinstance(p, float) and np.isnan(p)):
        return "NA"
    return "<0.001" if p < 0.001 else f"{p:.3f}"


# ---------------------------------------------------------------------------
# Regression
# ---------------------------------------------------------------------------
def ols(x, y):
    """Simple linear regression y = a + b x with SEs, 95% CIs, r²."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = len(x)
    X = np.column_stack([np.ones(n), x])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    df = n - 2
    s2 = resid @ resid / df if df > 0 else np.nan
    XtX_inv = np.linalg.inv(X.T @ X)
    cov = s2 * XtX_inv
    se = np.sqrt(np.diag(cov))
    t = stats.t.ppf(0.975, df) if df > 0 else np.nan
    ss_tot = ((y - y.mean()) ** 2).sum()
    r2 = 1 - (resid @ resid) / ss_tot if ss_tot > 0 else np.nan
    return {"a": beta[0], "b": beta[1], "se_a": se[0], "se_b": se[1],
            "a_lo": beta[0] - t * se[0], "a_hi": beta[0] + t * se[0],
            "b_lo": beta[1] - t * se[1], "b_hi": beta[1] + t * se[1],
            "r2": r2, "n": n, "df": df, "s": np.sqrt(s2), "cov": cov,
            "XtX_inv": XtX_inv, "resid": resid, "x_mean": x.mean(),
            "x_min": x.min(), "x_max": x.max()}


def ols_predict(fit, x0, level=0.95):
    """Fitted value, confidence and prediction intervals at x0."""
    x0 = np.asarray(x0, float)
    X0 = np.column_stack([np.ones(len(x0)), x0])
    yhat = X0 @ np.array([fit["a"], fit["b"]])
    h = np.einsum("ij,jk,ik->i", X0, fit["XtX_inv"], X0)
    t = stats.t.ppf(0.5 + level / 2, fit["df"])
    se_mean = fit["s"] * np.sqrt(h)
    se_pred = fit["s"] * np.sqrt(1 + h)
    return pd.DataFrame({"x": x0, "fit": yhat,
                         "ci_lo": yhat - t * se_mean, "ci_hi": yhat + t * se_mean,
                         "pi_lo": yhat - t * se_pred, "pi_hi": yhat + t * se_pred})


def studentized_resid(x, y):
    """Externally studentised residuals of y on x."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = len(x)
    fit = ols(x, y)
    X = np.column_stack([np.ones(n), x])
    h = np.einsum("ij,jk,ik->i", X, fit["XtX_inv"], X)
    e = fit["resid"]
    p = 2
    s2 = e @ e / (n - p)
    s2_i = ((n - p) * s2 - e ** 2 / (1 - h)) / (n - p - 1)
    return e / np.sqrt(s2_i * (1 - h))


def t_test_coef(est, se, df, value):
    """Two-sided t-test of coefficient = value."""
    t = (est - value) / se
    p = 2 * stats.t.sf(abs(t), df)
    return t, p


def theil_sen(x, y):
    """Theil–Sen slope with 95% CI (scipy) and Siegel-type intercept (median)."""
    res = stats.theilslopes(y, x, 0.95)
    slope, intercept, lo, hi = res[0], res[1], res[2], res[3]
    return {"b": slope, "a": intercept, "b_lo": lo, "b_hi": hi}


def lwr_fit(L, W, outlier_limit=3.0):
    """Log10–log10 length–weight relationship W = a L^b (W kg, L cm).

    Fits OLS, removes fish with |externally studentised residual| > limit,
    refits.  Returns fit dict (log scale) plus a, b on the arithmetic scale,
    the bias-corrected a (Sprugel 1983 type, for information) and the mask of kept fish.
    """
    L = np.asarray(L, float)
    W = np.asarray(W, float)
    ok = (L > 0) & (W > 0) & np.isfinite(L) & np.isfinite(W)
    x, y = np.log10(L[ok]), np.log10(W[ok])
    keep = np.ones(len(x), bool)
    if len(x) >= 5:
        sr = studentized_resid(x, y)
        keep = np.abs(sr) <= outlier_limit
    fit = ols(x[keep], y[keep])
    fit["a_arith"] = 10 ** fit["a"]
    fit["n_removed"] = int((~keep).sum())
    fit["n_used"] = int(keep.sum())
    mask = np.zeros(len(L), bool)
    idx = np.where(ok)[0]
    mask[idx[keep]] = True
    fit["mask"] = mask
    ts = theil_sen(x[keep], y[keep])
    fit["ts_b"], fit["ts_b_lo"], fit["ts_b_hi"], fit["ts_a"] = ts["b"], ts["b_lo"], ts["b_hi"], 10 ** ts["a"]
    fit["L_min"], fit["L_max"] = float(10 ** x[keep].min()), float(10 ** x[keep].max())
    t, p = t_test_coef(fit["b"], fit["se_b"], fit["df"], 3.0)
    fit["t_b3"], fit["p_b3"] = t, p
    return fit


def lwr_row(label, fit):
    """One-row summary of an lwr_fit result."""
    growth = "isometric (b = 3 not rejected)"
    if fit["p_b3"] < 0.05:
        growth = "positive allometric (b > 3)" if fit["b"] > 3 else "negative allometric (b < 3)"
    return {"Group": label, "n_used": fit["n_used"], "n_outliers_removed": fit["n_removed"],
            "L_min_cm": round(fit["L_min"], 1), "L_max_cm": round(fit["L_max"], 1),
            "a_kg": fit["a_arith"], "log10_a": fit["a"],
            "log10_a_95lo": fit["a_lo"], "log10_a_95hi": fit["a_hi"],
            "b": fit["b"], "b_SE": fit["se_b"], "b_95lo": fit["b_lo"], "b_95hi": fit["b_hi"],
            "r2": fit["r2"], "t_(b=3)": fit["t_b3"], "p_(b=3)": fit["p_b3"], "Growth type": growth,
            "TheilSen_b": fit["ts_b"], "TheilSen_b_95lo": fit["ts_b_lo"],
            "TheilSen_b_95hi": fit["ts_b_hi"], "TheilSen_a_kg": fit["ts_a"]}


def ancova(x, y, g):
    """ANCOVA of y on x by group g (all numpy).

    Step 1: homogeneity of slopes (interaction).  Step 2: common slope,
    different intercepts (adjusted means).  Returns a DataFrame of tests
    with partial eta squared.
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    g = np.asarray(g)
    levels = list(pd.unique(g))
    k = len(levels)
    n = len(y)
    if k < 2:
        return pd.DataFrame()
    D = np.column_stack([(g == lv).astype(float) for lv in levels[1:]])

    def rss(X):
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        r = y - X @ beta
        return r @ r, X.shape[1]

    one = np.ones(n)
    rss0, p0 = rss(np.column_stack([one, x]))                      # single line
    rss1, p1 = rss(np.column_stack([one, x, D]))                    # parallel lines
    rss2, p2 = rss(np.column_stack([one, x, D, D * x[:, None]]))    # separate lines
    rows = []
    df_s, df_e2 = p2 - p1, n - p2
    F_s = ((rss1 - rss2) / df_s) / (rss2 / df_e2)
    rows.append({"Test": "Slopes differ (group × log L interaction)", "F": F_s,
                 "df1": df_s, "df2": df_e2, "p": stats.f.sf(F_s, df_s, df_e2),
                 "partial_eta2": (rss1 - rss2) / (rss1 - rss2 + rss2)})
    df_i, df_e1 = p1 - p0, n - p1
    F_i = ((rss0 - rss1) / df_i) / (rss1 / df_e1)
    rows.append({"Test": "Intercepts differ, common slope (adjusted mean weight)", "F": F_i,
                 "df1": df_i, "df2": df_e1, "p": stats.f.sf(F_i, df_i, df_e1),
                 "partial_eta2": (rss0 - rss1) / (rss0 - rss1 + rss1)})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Group comparisons
# ---------------------------------------------------------------------------
def kruskal_dunn(values, groups, min_n=10):
    """Kruskal–Wallis (epsilon²) + Dunn pairwise tests with Bonferroni correction.

    Groups with fewer than min_n values are dropped.  Returns (kw_row dict, pairwise DataFrame).
    """
    d = pd.DataFrame({"v": np.asarray(values, float), "g": np.asarray(groups)}).dropna()
    cnt = d["g"].value_counts()
    keep = cnt[cnt >= min_n].index
    d = d[d["g"].isin(keep)]
    k = d["g"].nunique()
    if k < 2:
        return {"Test": "Kruskal–Wallis", "groups": k, "n": len(d), "H": np.nan, "p": np.nan,
                "epsilon2": np.nan, "note": f"fewer than 2 groups with n >= {min_n}"}, pd.DataFrame()
    samples = [grp["v"].values for _, grp in d.groupby("g", sort=False)]
    H, p = stats.kruskal(*samples)
    N = len(d)
    eps2 = H / (N - 1)
    kw = {"Test": "Kruskal–Wallis", "groups": k, "n": N, "H": H, "p": p, "epsilon2": eps2,
          "note": f"groups with n < {min_n} excluded"}
    # Dunn
    d = d.copy()
    d["r"] = stats.rankdata(d["v"])
    ties = d["v"].value_counts()
    tie_term = ((ties ** 3 - ties).sum()) / (12 * (N - 1))
    mr = d.groupby("g")["r"].mean()
    ng = d.groupby("g")["r"].size()
    names = list(mr.index)
    m = k * (k - 1) / 2
    rows = []
    for i in range(k):
        for j in range(i + 1, k):
            a, b = names[i], names[j]
            se = np.sqrt((N * (N + 1) / 12 - tie_term) * (1 / ng[a] + 1 / ng[b]))
            z = (mr[a] - mr[b]) / se
            praw = 2 * stats.norm.sf(abs(z))
            rows.append({"Group_1": a, "Group_2": b, "n_1": int(ng[a]), "n_2": int(ng[b]),
                         "z": z, "p_raw": praw, "p_Bonferroni": min(1.0, praw * m),
                         "effect_r": abs(z) / np.sqrt(N)})
    return kw, pd.DataFrame(rows)


def mann_whitney(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if len(a) < 2 or len(b) < 2:
        return {"U": np.nan, "p": np.nan, "effect_r": np.nan, "n_1": len(a), "n_2": len(b)}
    U, p = stats.mannwhitneyu(a, b, alternative="two-sided")
    n1, n2 = len(a), len(b)
    mu = n1 * n2 / 2
    sd = np.sqrt(n1 * n2 * (n1 + n2 + 1) / 12)
    z = (U - mu) / sd
    return {"U": U, "p": p, "effect_r": abs(z) / np.sqrt(n1 + n2), "n_1": n1, "n_2": n2}


def sex_ratio_test(n_f, n_m):
    """Chi-square goodness of fit against 1:1 plus exact binomial test and Cohen's w."""
    n = n_f + n_m
    if n == 0:
        return {"n_F": 0, "n_M": 0, "F:M": np.nan, "prop_F": np.nan, "chi2": np.nan,
                "p_chi2": np.nan, "p_binomial": np.nan, "cohen_w": np.nan}
    chi2, p = stats.chisquare([n_f, n_m])
    try:
        pb = stats.binomtest(int(n_f), int(n), 0.5).pvalue
    except AttributeError:
        pb = stats.binom_test(int(n_f), int(n), 0.5)
    return {"n_F": int(n_f), "n_M": int(n_m), "F:M": (n_f / n_m) if n_m else np.nan,
            "prop_F": n_f / n, "chi2": chi2, "p_chi2": p, "p_binomial": pb,
            "cohen_w": np.sqrt(chi2 / n)}


def chi2_independence(table):
    """Chi-square test of independence with Cramér's V (drops empty rows/cols)."""
    t = np.asarray(table, float)
    t = t[t.sum(1) > 0][:, t.sum(0) > 0]
    if t.shape[0] < 2 or t.shape[1] < 2:
        return {"chi2": np.nan, "df": np.nan, "p": np.nan, "cramers_V": np.nan,
                "pct_expected_lt5": np.nan}
    chi2, p, dof, exp = stats.chi2_contingency(t, correction=False)
    n = t.sum()
    v = np.sqrt(chi2 / (n * (min(t.shape) - 1)))
    return {"chi2": chi2, "df": dof, "p": p, "cramers_V": v,
            "pct_expected_lt5": 100 * (exp < 5).mean()}


def robust_z(x):
    x = np.asarray(x, float)
    med = np.nanmedian(x)
    mad = np.nanmedian(np.abs(x - med)) * 1.4826
    if not mad or np.isnan(mad):
        return np.zeros_like(x)
    return (x - med) / mad


def digit_preference(lengths):
    """Terminal-digit and half-centimetre checks for lengths (cm)."""
    L = pd.Series(lengths).dropna()
    out = []
    if len(L) == 0:
        return pd.DataFrame()
    frac = (L * 10).round().astype(int) % 10
    whole = (frac == 0).mean() * 100
    half = (frac == 5).mean() * 100
    other = 100 - whole - half
    out.append({"Check": "Values in whole cm (x.0), %", "Value": whole})
    out.append({"Check": "Values at half cm (x.5), %", "Value": half})
    out.append({"Check": "Other decimals, %", "Value": other})
    last = np.floor(L).astype(int) % 10
    obs = np.bincount(last, minlength=10)
    chi2, p = stats.chisquare(obs)
    pct05 = 100 * (obs[0] + obs[5]) / obs.sum()
    out.append({"Check": "Last whole-cm digit 0 or 5, % (expected 20)", "Value": pct05})
    out.append({"Check": "Chi-square uniform last digit (df 9)", "Value": chi2})
    out.append({"Check": "p (uniform last digit)", "Value": p})
    out.append({"Check": "n", "Value": len(L)})
    return pd.DataFrame(out)


# ---------------------------------------------------------------------------
# Maturity ogive
# ---------------------------------------------------------------------------
def logistic_l50(L, mature, n_boot=1000, seed=42):
    """Fit P(mature) = 1 / (1 + exp(-(b0 + b1 L))) by maximum likelihood.

    Returns dict with L50, L25, L75, slope and bootstrap 95% CIs.
    """
    L = np.asarray(L, float)
    y = np.asarray(mature, float)

    def nll(p, L, y):
        z = p[0] + p[1] * L
        return np.sum(np.logaddexp(0, z) - y * z)

    def fit(L, y):
        p0 = np.array([-np.median(L) * 0.1, 0.1])
        r = optimize.minimize(nll, p0, args=(L, y), method="BFGS")
        return r.x

    b0, b1 = fit(L, y)
    res = {"b0": b0, "b1": b1, "L50": -b0 / b1,
           "L25": (np.log(1 / 3) - b0) / b1, "L75": (np.log(3) - b0) / b1, "n": len(L),
           "n_mature": int(y.sum())}
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(n_boot):
        i = rng.integers(0, len(L), len(L))
        if y[i].min() == y[i].max():
            continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            c0, c1 = fit(L[i], y[i])
        if c1 > 0:
            boots.append(-c0 / c1)
    if boots:
        res["L50_95lo"], res["L50_95hi"] = np.percentile(boots, [2.5, 97.5])
        res["n_boot_ok"] = len(boots)
    return res
