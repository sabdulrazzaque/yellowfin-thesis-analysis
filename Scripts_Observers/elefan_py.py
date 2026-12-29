"""
elefan_py.py  -  ELEFAN in Python (von Bertalanffy growth from length-frequency data)

Follows the ELEFAN I procedure of Pauly & David (1981) / Pauly (1987) as implemented in
TropFishR (Mildenberger et al. 2017):
  1. restructure each monthly sample (moving average, quotients, peaks positive / troughs negative)
  2. score a growth curve by the "explained sum of peaks" (ESP) over the "available sum of peaks" (ASP):
        Rn = 10^(ESP/ASP) / 10
  3. search Linf, K, t_anchor (and C, ts for the seasonal VBGM) by differential evolution
     (a genetic-type global optimiser, the Python counterpart of ELEFAN_GA).

VBGM:      L(t) = Linf * (1 - exp(-K (t - tb)))                      tb = birth time of the cohort
Seasonal:  L(t) = Linf * (1 - exp(-K (t - tb) - S(t) + S(tb)))       S(t) = C K / (2 pi) sin(2 pi (t - ts))  (Somers 1988)
t_anchor = fraction of the year at which cohorts have length 0 (as in TropFishR).
"""
import numpy as np
import pandas as pd
from scipy.optimize import differential_evolution

PAR_NAMES = ["Linf", "K", "t_anchor", "C", "ts"]


# ---------------------------------------------------------------- data
def decimal_year(dates):
    d = pd.to_datetime(pd.Series(dates))
    start = pd.to_datetime(d.dt.year.astype(str) + "-01-01")
    days = np.where(d.dt.is_leap_year, 366.0, 365.0)
    return (d.dt.year + (d - start).dt.days / days).to_numpy()


def make_lfq(df, bin_width=5, synthetic=False, date_col="Fishing_Date", len_col="FL_cm", weight_col=None, origin=0.0):
    """Monthly length-frequency matrix (length classes x months). synthetic=True pools all years into one
    Aug-May sequence (Aug-Dec -> 2001, Jan-May -> 2002). Class limits are origin + k x bin_width (origin = 0 gives
    limits at multiples of bin_width; the thesis passes the FL of 0 cm recorded, so classes follow the recorded ones)."""
    d = df[[date_col, len_col] + ([weight_col] if weight_col else [])].dropna()
    dt = pd.to_datetime(d[date_col])
    yr = np.where(dt.dt.month >= 8, 2001, 2002) if synthetic else dt.dt.year
    per = pd.to_datetime(pd.DataFrame({"year": yr, "month": dt.dt.month, "day": 15}))
    L = d[len_col].to_numpy(float)
    lo = np.floor((L.min() - origin) / bin_width) * bin_width + origin
    edges = np.arange(lo, L.max() + bin_width, bin_width)
    if len(edges) < 2:
        edges = np.array([lo, lo + bin_width])
    dates = np.sort(per.unique())
    catch = np.zeros((len(edges) - 1, len(dates)))
    ib = np.clip(np.digitize(L, edges) - 1, 0, len(edges) - 2)
    idt = np.searchsorted(dates, per.to_numpy())
    w = d[weight_col].to_numpy(float) if weight_col else np.ones(len(L))
    np.add.at(catch, (ib, idt), w)
    return {"edges": edges, "mid": edges[:-1] + bin_width / 2, "bin": bin_width,
            "dates": pd.to_datetime(dates), "t": decimal_year(dates), "catch": catch}


# ---------------------------------------------------------------- restructuring
def restructure(catch, MA=5):
    """ELEFAN restructuring of every sample (column). Returns restructured scores (same shape)."""
    if MA % 2 == 0:
        raise ValueError("MA must be an odd number of length classes")
    nb, ns = catch.shape
    R = np.zeros((nb, ns))
    k = MA // 2
    for j in range(ns):
        F = catch[:, j].astype(float)
        if F.sum() == 0:
            continue
        ma = np.convolve(np.concatenate([np.zeros(k), F, np.zeros(k)]), np.ones(MA) / MA, mode="valid")
        q = np.where(ma > 0, F / np.where(ma > 0, ma, 1), 0.0)
        inside = ma > 0
        mq = q[inside].mean() if inside.any() else 1.0
        B = np.where(inside, q / mq - 1.0, 0.0)
        # de-emphasise isolated peaks (a single non-zero class between empty classes)
        left = np.r_[0.0, F[:-1]]; right = np.r_[F[1:], 0.0]
        iso = (F > 0) & (left == 0) & (right == 0)
        B[iso & (B > 0)] *= 0.5
        # balance: sum of negative scores = sum of positive scores
        sp, sn = B[B > 0].sum(), -B[B < 0].sum()
        if sn > 0:
            B[B < 0] *= sp / sn
        R[:, j] = B
    return R


def peak_ids(R):
    """Label each run of positive restructured scores as one peak. Returns (ids, ASP)."""
    nb, ns = R.shape
    ids = -np.ones((nb, ns), int)
    asp, nid = 0.0, 0
    for j in range(ns):
        i = 0
        while i < nb:
            if R[i, j] > 0:
                s = i
                while i < nb and R[i, j] > 0:
                    i += 1
                ids[s:i, j] = nid
                asp += R[s:i, j].max()
                nid += 1
            else:
                i += 1
    return ids, asp


# ---------------------------------------------------------------- growth curves and score
def vbgf(t, tb, Linf, K, C=0.0, ts=0.0):
    age = t - tb
    if C == 0:
        return Linf * (1 - np.exp(-K * age))
    S = lambda x: C * K / (2 * np.pi) * np.sin(2 * np.pi * (x - ts))
    return Linf * (1 - np.exp(-K * age - S(t) + S(tb)))


def cohort_lengths(t, Linf, K, t_anchor, C=0.0, ts=0.0, max_age=None):
    """Length of every annual cohort at sample times t. Returns (lengths, valid) arrays [samples x cohorts]."""
    max_age = max_age or int(min(30, np.ceil(-np.log(0.01) / max(K, 1e-3)) + 1))
    kk = np.arange(-1, max_age + 1)
    tb = np.floor(t)[:, None] - kk[None, :] + t_anchor
    age = t[:, None] - tb
    L = vbgf(t[:, None], tb, Linf, K, C, ts)
    return L, (age > 0)


class Scorer:
    def __init__(self, lfq, MA=5):
        self.lfq = lfq
        self.R = restructure(lfq["catch"], MA)
        self.ids, self.ASP = peak_ids(self.R)
        self.nb, self.ns = self.R.shape

    def rn(self, Linf, K, t_anchor, C=0.0, ts=0.0):
        if self.ASP <= 0:
            return np.nan
        L, valid = cohort_lengths(self.lfq["t"], Linf, K, t_anchor, C, ts)
        b = np.floor((L - self.lfq["edges"][0]) / self.lfq["bin"]).astype(int)
        valid &= (b >= 0) & (b < self.nb)
        keys = np.unique((np.arange(self.ns)[:, None] * self.nb + b)[valid])
        j, i = keys // self.nb, keys % self.nb
        v, pid = self.R[i, j], self.ids[i, j]
        esp = v[pid < 0].sum()                                   # troughs / empty classes crossed (penalty)
        pv, pp = v[pid >= 0], pid[pid >= 0]
        if len(pp):                                              # each peak counted once
            o = np.argsort(pp, kind="stable")
            _, start = np.unique(pp[o], return_index=True)
            esp += np.maximum.reduceat(pv[o], start).sum()
        return 10 ** (esp / self.ASP) / 10


def fit_elefan(lfq, MA=5, bounds=None, seasonal=False, fixed=None, seed=1, maxiter=100, popsize=20, scorer=None):
    """
    Fit the VBGM by ELEFAN. bounds: dict name -> (low, high). fixed: dict name -> value (e.g. {"Linf": 177}).
    Returns dict with Linf, K, t_anchor, C, ts, phi_prime, Rn.
    """
    bounds = dict(bounds or {})
    bounds.setdefault("Linf", (130, 205)); bounds.setdefault("K", (0.1, 1.5)); bounds.setdefault("t_anchor", (0, 1))
    bounds.setdefault("C", (0, 1)); bounds.setdefault("ts", (0, 1))
    fixed = dict(fixed or {})
    names = PAR_NAMES if seasonal else PAR_NAMES[:3]
    free = [n for n in names if n not in fixed]
    sc = scorer or Scorer(lfq, MA)

    def full(x):
        p = dict(fixed); p.update(dict(zip(free, x)))
        return p

    def obj(x):
        p = full(x)
        r = sc.rn(p["Linf"], p["K"], p["t_anchor"], p.get("C", 0.0), p.get("ts", 0.0))
        return 1.0 if np.isnan(r) else -r

    res = differential_evolution(obj, [bounds[n] for n in free], seed=seed, maxiter=maxiter, popsize=popsize,
                                 tol=0, atol=0, mutation=(0.5, 1.0), recombination=0.7, polish=False, init="sobol")
    p = full(res.x)
    out = {n: p.get(n, np.nan if n in ("C", "ts") else p.get(n)) for n in PAR_NAMES}
    if not seasonal:
        out["C"], out["ts"] = np.nan, np.nan
    out["phi_prime"] = np.log10(out["K"]) + 2 * np.log10(out["Linf"])
    out["Rn"] = -res.fun
    out["at_search_limit"] = any(abs(p[n] - bounds[n][0]) < 1e-3 * max(1, abs(bounds[n][1])) or
                                 abs(p[n] - bounds[n][1]) < 1e-3 * max(1, abs(bounds[n][1]))
                                 for n in free if n in ("Linf", "K"))
    return out


def _fit_job(job):
    lfq, kw = job
    return fit_elefan(lfq, **kw)


def fit_many(jobs, workers=None, label="fits"):
    """
    Run many ELEFAN fits (list of (lfq, keyword-dict)) on several processor cores at once when that is safe:
      - joblib installed (pip install joblib): used on any system, including Windows + Jupyter
      - otherwise several cores only where processes are forked (Linux); on Windows one core
    Same results as fitting one by one (each fit has its own seed). Progress and time left are printed.
    """
    import os, time, multiprocessing as mp
    t0 = time.time()
    workers = workers or max(1, (os.cpu_count() or 2) - 1)
    out = None
    if workers > 1 and len(jobs) > 4:
        try:
            from joblib import Parallel, delayed
            out = Parallel(n_jobs=workers)(delayed(_fit_job)(j) for j in jobs)
            print(f"   {len(jobs)} {label} on {workers} cores (joblib) in {time.time() - t0:.0f} s")
        except ImportError:
            if mp.get_start_method(allow_none=True) in (None, "fork") and os.name != "nt" and "fork" in mp.get_all_start_methods():
                try:
                    from concurrent.futures import ProcessPoolExecutor
                    with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context("fork")) as ex:
                        out = list(ex.map(_fit_job, jobs, chunksize=max(1, len(jobs) // (4 * workers))))
                    print(f"   {len(jobs)} {label} on {workers} cores in {time.time() - t0:.0f} s")
                except Exception as e:
                    print(f"   parallel run not possible ({type(e).__name__}); fitting on one core"); out = None
        except Exception as e:
            print(f"   parallel run not possible ({type(e).__name__}); fitting on one core"); out = None
    if out is None:
        out = []
        for i, j in enumerate(jobs):
            out.append(_fit_job(j))
            if (i + 1) % 25 == 0:
                el = time.time() - t0
                print(f"   {i + 1}/{len(jobs)} {label} ({el:.0f} s; about {el / (i + 1) * (len(jobs) - i - 1) / 60:.1f} min left)")
    return out


def k_scan(lfq, Linf, MA=5, K_grid=None, ta_grid=None):
    """Rn as a function of K for a given Linf (best t_anchor for each K): the classic ELEFAN K-scan."""
    K_grid = np.arange(0.1, 1.51, 0.01) if K_grid is None else K_grid
    ta_grid = np.arange(0, 1.0, 0.02) if ta_grid is None else ta_grid
    sc = Scorer(lfq, MA)
    best = [max(sc.rn(Linf, k, ta) for ta in ta_grid) for k in K_grid]
    return pd.DataFrame({"K": K_grid, "Rn": best})


def bootstrap_lfq(lfq, rng):
    """Resample fish within each monthly sample (multinomial), keeping sample sizes."""
    c = lfq["catch"]
    new = np.zeros_like(c)
    for j in range(c.shape[1]):
        n = int(round(c[:, j].sum()))
        if n > 0:
            new[:, j] = rng.multinomial(n, c[:, j] / c[:, j].sum())
    out = dict(lfq); out["catch"] = new
    return out


def t0_pauly(Linf, K):
    """Pauly (1979) empirical t0 (only to draw length-at-age curves)."""
    return -10 ** (-0.3922 - 0.2752 * np.log10(Linf) - 1.038 * np.log10(K))
