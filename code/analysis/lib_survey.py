#!/usr/bin/env python3
"""Survey helpers for the extension analyses (equity, PCE migration, trend).

Design-based quantities on the pooled NHANES 2011-March 2020 frame rebuilt by
25_rebuild_frame.py. Domain estimates use the full design's PSU grid with zero contributions
outside the domain, so every stratum keeps all its PSUs and the design degrees of freedom stay
honest (72 for the full frame). That is how R's survey package treats a domain of a design built
on every record, and it is slightly more conservative than the subset-based helper used for the
band-level intervals in 23/26, which reported the domain's own df.
"""

import importlib.util
import os

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.getcwd()
_spec = importlib.util.spec_from_file_location(
    "cf", os.path.join(ROOT, "code/analysis/23_counterfactual_sbp_120_130.py"))
cf = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(cf)
COEFS = cf.load_coefs()

FRAME = os.path.join(ROOT, "results/measurement/rebuilt_frame.csv.gz")
BASE_COLS = ["age", "sex", "tc", "hdl", "egfr", "bmi", "diabetes", "smoking", "bp_tx", "statin"]


def load():
    K = pd.read_csv(FRAME, low_memory=False)
    for c in ("SDMVSTRA", "SDMVPSU", "analysis_weight", "sbp", "dbp", "ascvd10", "stage2",
              "bp_tx", "statin", "insured", "INDFMPIR", "DMDEDUC2", "RIDRETH3", "age"):
        if c in K.columns:
            K[c] = pd.to_numeric(K[c], errors="coerce")
    return K


def design(K):
    return (K["SDMVSTRA"].to_numpy(float), K["SDMVPSU"].to_numpy(float),
            K["analysis_weight"].to_numpy(float))


def _psu_totals(K, U):
    """Sum a per-record quantity (vector or matrix) within PSU, over the full PSU grid."""
    h, i, _ = design(K)
    U = np.asarray(U, dtype=float)
    if U.ndim == 1:
        U = U[:, None]
    g = pd.DataFrame({"h": h, "i": i})
    g["row"] = np.arange(len(g))
    out = []
    for (hh, ii), idx in g.groupby(["h", "i"], sort=True).groups.items():
        out.append((hh, ii, U[list(idx)].sum(axis=0)))
    return out


def _var_df(K, U):
    totals = _psu_totals(K, U)
    k = np.asarray(U).shape[1] if np.asarray(U).ndim > 1 else 1
    B = np.zeros((k, k))
    df = 0
    frame = pd.DataFrame({"h": [t[0] for t in totals], "i": [t[1] for t in totals]})
    frame["idx"] = np.arange(len(totals))
    for h_, idx in frame.groupby("h").groups.items():
        idx = list(idx)
        if len(idx) < 2:
            continue
        Z = np.vstack([totals[j][2] for j in idx])
        Zc = Z - Z.mean(axis=0)
        B += len(idx) / (len(idx) - 1) * Zc.T @ Zc
        df += len(idx) - 1
    return B, df


def kg_share(K, mask, var, label=""):
    """Korn-Graubard weighted proportion of a 0/1 variable within a domain."""
    _, _, w = design(K)
    v = np.asarray(var, dtype=float)
    m = np.asarray(mask, dtype=bool) & np.isfinite(v)
    W = w[m].sum()
    N = int(m.sum())
    if N == 0:
        return dict(label=label, n=0, N=0, percent=np.nan, lower=np.nan, upper=np.nan,
                    design_df=np.nan, unreliable=True)
    p = (w[m] * v[m]).sum() / W
    u = np.where(m, w * (v - p), 0.0)
    B, df = _var_df(K, u)
    var_ = float(B[0, 0]) / W ** 2
    n = int(np.nansum(v[m]))
    boundary = n in (0, N)
    ne = N if boundary else (min(N, p * (1 - p) / var_) if var_ > 0 else float(N))
    adj = ne if boundary else ne * (stats.t.ppf(.025, N - 1) / stats.t.ppf(.025, df)) ** 2
    if n == 0:
        lo, hi = 0.0, float(stats.beta.ppf(.975, 1, N))
    elif n == N:
        lo, hi = float(stats.beta.ppf(.025, N, 1)), 1.0
    else:
        lo = float(stats.beta.ppf(.025, adj * p, adj * (1 - p) + 1))
        hi = float(stats.beta.ppf(.975, adj * p + 1, adj * (1 - p)))
    width = hi - lo
    unreliable = bool(N < 30 or ne < 30 or width >= 0.30 or (width > 0.05 and p > 0 and width / p > 1.30)
                      or boundary or df < 8)
    return dict(label=label, n=n, N=N, percent=100 * p, lower=100 * lo, upper=100 * hi,
                design_df=df, unreliable=unreliable)


def wshare(K, mask):
    """Weighted share (percent) of a mask within the frame, with the unweighted count."""
    _, _, w = design(K)
    m = np.asarray(mask, dtype=bool)
    return dict(n=int(m.sum()), percent=100 * w[m].sum() / w.sum())


def svy_logit(K, mask, y, X, names=None):
    """Weighted logistic regression with design-based (linearised) variance and a Wald test.

    Returns the coefficients, standard errors, design df and two-sided p values. Scores are
    aggregated over the full PSU grid with zeros outside the domain, as for kg_share().
    """
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    _, _, w = design(K)
    m = np.asarray(mask, dtype=bool) & np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    yy, XX, ww = y[m], X[m], w[m]
    beta = np.zeros(XX.shape[1])
    for _ in range(300):
        eta = XX @ beta
        p = 1 / (1 + np.exp(-eta))
        A = XX.T @ (XX * (ww * p * (1 - p))[:, None])
        step = np.linalg.solve(A, XX.T @ (ww * (yy - p)))
        beta = beta + step
        if np.max(np.abs(step)) < 1e-12:
            break
    p = 1 / (1 + np.exp(-(XX @ beta)))
    A = XX.T @ (XX * (ww * p * (1 - p))[:, None])
    Ainv = np.linalg.inv(A)
    U = np.zeros((len(K), XX.shape[1]))
    U[m] = XX * (ww * (yy - p))[:, None]
    B, df = _var_df(K, U)
    V = Ainv @ B @ Ainv
    se = np.sqrt(np.diag(V))
    t = beta / se
    pval = 2 * stats.t.sf(np.abs(t), df)
    k = XX.shape[1]
    names = names or [f"x{j}" for j in range(k)]
    return pd.DataFrame({"term": names, "coef": beta, "se": se, "t": t, "p": pval,
                         "design_df": df, "n": int(m.sum())})


def ascvd_at(K, sbp):
    """PREVENT-ASCVD (%) for the whole frame at a given systolic pressure; NaN where unscorable."""
    b = K[BASE_COLS].copy()
    b["sbp"] = np.asarray(sbp, dtype=float)
    b = b.rename(columns={"age": "age_years", "tc": "total_cholesterol_mg_dl",
                          "hdl": "hdl_cholesterol_mg_dl", "egfr": "egfr_ml_min_1_73m2",
                          "bmi": "bmi_kg_m2", "smoking": "current_smoking",
                          "bp_tx": "bp_treatment_reported", "statin": "statin_use"})
    b["sex"] = np.where(K["sex"].to_numpy() == 1, "Male", "Female")
    rr, ok = cf.predict(b, COEFS)
    return 100 * rr["ascvd"], ok


def kappa(a, b):
    a, b = np.asarray(a, bool), np.asarray(b, bool)
    po = float(np.mean(a == b))
    pa, pb = a.mean(), b.mean()
    pe = pa * pb + (1 - pa) * (1 - pb)
    return (po - pe) / (1 - pe) if pe < 1 else np.nan
