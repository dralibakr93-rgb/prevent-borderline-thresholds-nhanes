#!/usr/bin/env python3
"""Counterfactual systolic-BP analyses and threshold sensitivities for the PREVENT
borderline-thresholds paper.

The main pipeline is R (run_all.R). This script re-implements the same arithmetic in Python
from the analytic extract (data/analytic/primary_sample.csv) and the frozen coefficient tables
(data/reference/preventr_base_10yr_coefficients.csv), as an independent check that needs only
the extract. It first reproduces the published estimates and 95% CIs; every analysis below refuses to run unless the
reproduction checks pass.

Survey estimation mirrors code/helpers/survey_helpers.R:
  - design: strata sdmvstra, PSUs sdmvpsu nested in stratum, weight analysis_weight
  - ratio linearisation for a mean, strata with a single PSU centred at the grand PSU mean
    (survey.lonely.psu = "adjust")
  - Korn-Graubard 95% CI with the design degrees of freedom and the NCHS finite-df effective
    sample size (code/helpers/survey_helpers.R, kg()).

Usage, from the repository root:  python3 code/analysis/23_counterfactual_sbp_120_130.py
"""

import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.getcwd()
EXTRACT = os.path.join(ROOT, "data/analytic/primary_sample.csv")
COEFS = os.path.join(ROOT, "data/reference/preventr_base_10yr_coefficients.csv")
OUT = os.path.join(ROOT, "results/counterfactual")
os.makedirs(OUT, exist_ok=True)

THR = {"asc_lo": 0.03, "asc_hi": 0.05, "cvd": 0.075, "hf": 0.05}

# ---------------------------------------------------------------- PREVENT equations
# code/helpers/prevent_equations.R: terms_matrix(..., "10yr") and predict_base()
TERM_NAMES = [
    "age", "non_hdl_c", "hdl_c", "sbp_lt_110", "sbp_gte_110", "dm", "smoking",
    "bmi_lt_30", "bmi_gte_30", "egfr_lt_60", "egfr_gte_60", "bp_tx", "statin",
    "bp_tx_sbp_gte_110", "statin_non_hdl_c", "age_non_hdl_c", "age_hdl_c",
    "age_sbp_gte_110", "age_dm", "age_smoking", "age_bmi_gte_30", "age_egfr_lt_60",
    "constant",
]
COEF_ROW_ORDER = [
    "Age, per 10 years", "non-HDL-C per 1 mmol/L", "HDL-C per 0.3 mmol/L",
    "SBP <110 per 20 mmHg", "SBP \u2265110 per 20 mmHg", "Diabetes", "Current smoking",
    "BMI <30, per 5 kg/m2", "BMI 30+, per 5 kg/m2", "eGFR <60, per -15 ml",
    "eGFR 60+, per -15 ml", "Anti-hypertensive use", "Statin use",
    "Treated SBP \u2265110 mm Hg per 20 mm Hg", "Treated non-HDL-C",
    "Age per 10yr * non-HDL-C per 1 mmol/L", "Age per 10yr * HDL-C per 0.3 mmol/L",
    "Age per 10yr * SBP \u2265110 mm Hg per 20 mmHg", "Age per 10yr * diabetes",
    "Age per 10yr * current smoking", "Age per 10yr * BMI 30+ per 5 kg/m2",
    "Age per 10yr * eGFR <60, per -15 ml", "Constant",
]


def load_coefs():
    raw = pd.read_csv(COEFS)
    lab = raw.iloc[:, 0].tolist()
    if lab != COEF_ROW_ORDER:
        raise SystemExit("coefficient table row labels differ from the release; stopping")
    return {c: raw[c].to_numpy(dtype=float) for c in raw.columns[1:]}


def terms(d):
    age = d["age_years"].to_numpy(dtype=float)
    tc = d["total_cholesterol_mg_dl"].to_numpy(dtype=float)
    hdl = d["hdl_cholesterol_mg_dl"].to_numpy(dtype=float)
    sbp = d["sbp"].to_numpy(dtype=float)
    bmi = d["bmi_kg_m2"].to_numpy(dtype=float)
    egfr = d["egfr_ml_min_1_73m2"].to_numpy(dtype=float)
    a = (age - 55) / 10
    n = (tc - hdl) * 0.02586 - 3.5
    h = (hdl * 0.02586 - 1.3) / 0.3
    s1 = (np.minimum(sbp, 110) - 110) / 20
    s2 = (np.maximum(sbp, 110) - 130) / 20
    b1 = (np.minimum(bmi, 30) - 25) / 5
    b2 = (np.maximum(bmi, 30) - 30) / 5
    e1 = (np.minimum(egfr, 60) - 60) / -15
    e2 = (np.maximum(egfr, 60) - 90) / -15
    bp_tx = d["bp_treatment_reported"].to_numpy(dtype=float)
    statin = d["statin_use"].to_numpy(dtype=float)
    dm = d["diabetes"].to_numpy(dtype=float)
    smk = d["current_smoking"].to_numpy(dtype=float)
    cols = [a, n, h, s1, s2, dm, smk, b1, b2, e1, e2, bp_tx, statin,
            bp_tx * s2, statin * n, a * n, a * h, a * s2, a * dm, a * smk, a * b2, a * e1,
            np.ones_like(a)]
    return np.column_stack(cols)


def predict(d, coefs, outcomes=("total_cvd", "ascvd", "heart_failure")):
    """Places where an input is outside the accepted PREVENT range are not scored (NA)."""
    ok = (
        d[["age_years", "total_cholesterol_mg_dl", "hdl_cholesterol_mg_dl", "sbp",
           "egfr_ml_min_1_73m2", "bmi_kg_m2", "diabetes", "current_smoking",
           "bp_treatment_reported", "statin_use"]].notna().all(axis=1)
        & d["age_years"].between(30, 79)
        & d["sex"].isin(["Male", "Female"])
        & d["total_cholesterol_mg_dl"].between(130, 320)
        & d["hdl_cholesterol_mg_dl"].between(20, 100)
        & d["sbp"].between(90, 200)
        & d["egfr_ml_min_1_73m2"].between(15, 140)
        & d["bmi_kg_m2"].between(18.5, 39.9)
    ).to_numpy()
    z = terms(d)
    out = {}
    for o in outcomes:
        risk = np.full(len(d), np.nan)
        for sx in ("male", "female"):
            sel = ok & (d["sex"] == ("Male" if sx == "male" else "Female")).to_numpy()
            if sel.any():
                risk[sel] = 1.0 / (1.0 + np.exp(-(z[sel] @ coefs[f"{sx}_{o}"])))
        out[o] = risk
    return out, ok


# ---------------------------------------------------------------- survey estimation
def design_columns(d):
    return d["sdmvstra"].to_numpy(), d["sdmvpsu"].to_numpy(), d["analysis_weight"].to_numpy(dtype=float)


def svymean_ratio(z, w, strata, psu):
    """Weighted proportion of a 0/1 variable and its design-based variance (linearisation,
    PSUs nested in strata, single-PSU strata centred at the grand PSU mean)."""
    w = np.asarray(w, dtype=float)
    z = np.asarray(z, dtype=float)
    W = w.sum()
    p = (w * z).sum() / W
    infl = w * (z - p) / W
    frame = pd.DataFrame({"h": strata, "i": psu, "u": infl})
    tot = frame.groupby(["h", "i"], sort=True)["u"].sum()
    n_psu = tot.groupby(level=0).size()
    grand = tot.mean()
    var = 0.0
    for h, grp in tot.groupby(level=0):
        nh = n_psu.loc[h]
        if nh > 1:
            var += nh / (nh - 1) * float(((grp - grp.mean()) ** 2).sum())
        else:
            var += float((grp.iloc[0] - grand) ** 2)
    df = int(n_psu.sum() - len(n_psu))
    return p, var, df


def kg(z, w, strata, psu, label=""):
    """Korn-Graubard 95% CI, as code/helpers/survey_helpers.R kg()."""
    z = np.asarray(z, dtype=float)
    N = len(z)
    n = int(np.nansum(z))
    p, v, df = svymean_ratio(z, w, strata, psu)
    boundary = n in (0, N)
    if boundary:
        ne = float(N)
    else:
        ne = min(N, p * (1 - p) / v) if v > 0 else float(N)
    adj = ne if boundary else ne * (stats.t.ppf(0.025, N - 1) / stats.t.ppf(0.025, df)) ** 2
    if n == 0:
        lo, hi = 0.0, float(stats.beta.ppf(0.975, 1, N))
    elif n == N:
        lo, hi = float(stats.beta.ppf(0.025, N, 1)), 1.0
    else:
        lo = float(stats.beta.ppf(0.025, adj * p, adj * (1 - p) + 1))
        hi = float(stats.beta.ppf(0.975, adj * p + 1, adj * (1 - p)))
    return dict(label=label, N=N, n=n, percent=100 * p, lower=100 * lo, upper=100 * hi,
                variance=v, effective_n=ne, adjusted_ne=adj, design_df=df,
                abs_ci_width=hi - lo, boundary=boundary)


def wshare(mask, d):
    """Weighted share (percent) and unweighted count/total for a boolean mask."""
    w = d["analysis_weight"].to_numpy(dtype=float)
    m = np.asarray(mask, dtype=bool)
    return dict(n=int(m.sum()), N=int(len(m)), weighted_pct=100 * w[m].sum() / w.sum())


# ---------------------------------------------------------------- load and rescore
def load():
    d = pd.read_csv(EXTRACT)
    d["sbp"] = d["systolic_bp_mmhg"]
    return d


def main():
    coefs = load_coefs()
    d = load()
    log = []

    # ---- 1. equations reproduce the release's stored risks
    risks, ok = predict(d, coefs)
    checks = []
    for col, key in [("prevent_ascvd_10y_pct", "ascvd"), ("prevent_cvd_10y_pct", "total_cvd"),
                     ("prevent_hf_10y_pct", "heart_failure")]:
        diff = np.nanmax(np.abs(100 * risks[key] - d[col].to_numpy(dtype=float)))
        checks.append((col, diff))
    max_risk_diff = max(c[1] for c in checks)

    # ---- 2. the sample the release analyses
    d["any_threshold"] = (d["prevent_cvd_10y_pct"] >= 7.5) | (d["prevent_hf_10y_pct"] >= 5)
    d["stage2"] = (d["systolic_bp_mmhg"] >= 140) | (d["diastolic_bp_mmhg"] >= 90)
    d["untreated2"] = d["stage2"] & (d["bp_treatment_reported"] == 0)
    strata, psu, w = design_columns(d)

    repro = []

    def cmp(name, computed, published, tol, kind="exact"):
        repro.append(dict(item=name, computed=computed, published=published,
                          abs_diff=abs(computed - published), tol=tol, kind=kind,
                          ok=abs(computed - published) <= tol))

    cmp("n primary sample", float(len(d)), 1383.0, 0)
    cmp("weighted population, millions", d["analysis_weight"].sum() / 1e6, 13.7112457436681, 1e-9)
    r = kg(d["any_threshold"].to_numpy(float), w, strata, psu)
    cmp("either threshold %", r["percent"], 17.0253881385663, 1e-9)
    cmp("either threshold lower", r["lower"], 13.4916626086542, 1e-8)
    cmp("either threshold upper", r["upper"], 21.0499521117134, 1e-8)
    r = kg((d["prevent_cvd_10y_pct"] >= 7.5).to_numpy(float), w, strata, psu)
    cmp("CVD threshold %", r["percent"], 15.4069068811217, 1e-9)
    cmp("CVD threshold lower", r["lower"], 12.1441366867282, 1e-8)
    cmp("CVD threshold upper", r["upper"], 19.1487797477885, 1e-8)
    r = kg((d["prevent_hf_10y_pct"] >= 5).to_numpy(float), w, strata, psu)
    cmp("HF threshold %", r["percent"], 5.41295627450511, 1e-9)
    cmp("HF threshold lower", r["lower"], 3.74563012370742, 1e-8)
    cmp("HF threshold upper", r["upper"], 7.53313345668158, 1e-8)
    r = kg(d["untreated2"].to_numpy(float), w, strata, psu)
    cmp("untreated stage 2 %", r["percent"], 18.1906158743383, 1e-9)
    cmp("untreated stage 2 lower", r["lower"], 14.7983477759143, 1e-8)
    cmp("untreated stage 2 upper", r["upper"], 21.9909138865423, 1e-8)
    st2 = d[d["untreated2"]].copy()
    s_strata, s_psu, s_w = design_columns(st2)
    r = kg((~st2["any_threshold"]).to_numpy(float), s_w, s_strata, s_psu)
    cmp("stage 2 below both %", r["percent"], 92.7094924856452, 1e-9)
    # Subgroup (domain) CIs cannot be reproduced exactly from the analytic extract alone: the
    # release builds the design on all 42,995 examination records and selects the domain, so PSUs
    # with no stage-2 adult still enter the variance and the domain has 46 design df, while the
    # extract holds only PSUs with a primary-sample member. Point estimates match exactly; the
    # subgroup CI bounds here land within 0.03 percentage points of the release.
    cmp("stage 2 below both lower", r["lower"], 87.4801961426495, 0.05, "domain-ci")
    cmp("stage 2 below both upper", r["upper"], 96.2366251463902, 0.05, "domain-ci")
    r = kg((st2["systolic_bp_mmhg"] >= 140).to_numpy(float), s_w, s_strata, s_psu)
    cmp("stage 2 sbp>=140 %", r["percent"], 81.3056180995536, 1e-9)
    r = kg(((st2["systolic_bp_mmhg"] >= 160) | (st2["diastolic_bp_mmhg"] >= 100)).to_numpy(float),
           s_w, s_strata, s_psu)
    cmp("stage 2 >=160/100 %", r["percent"], 15.5177329063733, 1e-9)
    for grp, pub in [("Below both", 82.9746118614337), ("HF only", 1.61848125744458),
                     ("CVD only", 11.6124318640611), ("Both", 3.79447501706054)]:
        m = (d["threshold_group"] == grp).to_numpy()
        cmp(f"joint group {grp} %", wshare(m, d)["weighted_pct"], pub, 1e-9)
    for g, n_pub, pct_pub in [("30-49", 212, 4.16164835845305), ("50-59", 641, 9.02755121059058),
                              ("60-79", 530, 32.0724086460569)]:
        sub = d[(d["age_years"] >= int(g[:2])) & (d["age_years"] <= int(g[3:]))]
        a, b, c = design_columns(sub)
        cmp(f"either threshold {g} N", float(len(sub)), float(n_pub), 0)
        cmp(f"either threshold {g} %", kg(sub["any_threshold"].to_numpy(float), c, a, b)["percent"], pct_pub, 1e-9)

    repro = pd.DataFrame(repro)
    repro.to_csv(os.path.join(OUT, "reproduction_check_python.csv"), index=False)
    log.append(f"max |recomputed risk - stored risk| = {max_risk_diff:.3e}")
    bad = repro[~repro["ok"]]
    if bad.shape[0]:
        print(repro.to_string())
        raise SystemExit(f"REPRODUCTION FAILED on {len(bad)} item(s); see results/counterfactual/"
                         "reproduction_check_python.csv")
    log.append(f"reproduction: {len(repro)}/{len(repro)} published values matched "
               f"({int((repro['kind'] == 'exact').sum())} exact to 1e-8; "
               f"{int((repro['kind'] == 'domain-ci').sum())} subgroup CI bound within 0.05 pp, "
               "design-domain caveat explained in the script)")

    # ---- 2b. internal check of the rescoring: where a stage-2 adult's measured SBP already
    # equals the counterfactual value, the rescored risk must equal the stored risk.
    for val in (120, 130):
        same = d[d["untreated2"] & (d["systolic_bp_mmhg"] == val)].copy()
        if len(same):
            same["sbp"] = val
            rr, _ = predict(same, coefs)
            diff = np.nanmax(np.abs(100 * rr["ascvd"] - same["prevent_ascvd_10y_pct"].to_numpy(float)))
            if not diff < 1e-9:
                raise SystemExit(f"rescore check failed at SBP {val}: max diff {diff}")
            log.append(f"rescore check: {len(same)} stage-2 adult(s) with measured SBP {val} reproduce "
                       f"their stored PREVENT-ASCVD (max diff {diff:.1e})")
        else:
            log.append(f"rescore check at SBP {val}: no stage-2 adult has that measured SBP; "
                       "skipped (no stored value to compare)")

    # ---- 3. counterfactual analyses on untreated stage 2 BP
    rows = []

    def arm(label, sbp_value, mask, note="", rule="set"):
        base = d[mask].copy()
        base["sbp"] = sbp_value if rule == "set" else base["sbp"] - 10
        if (base["sbp"] < 90).any():
            raise SystemExit(f"arm {label}: {int((base['sbp'] < 90).sum())} adult(s) fall below the "
                             "accepted PREVENT systolic range (90 mmHg); stopping instead of scoring")
        rr, okk = predict(base, coefs)
        asc = 100 * rr["ascvd"]
        if np.isnan(asc).any():
            raise SystemExit(f"rescored values missing in arm {label}")
        a_strata, a_psu, a_w = design_columns(base)
        below = (asc < 3.0)
        k = kg(below.astype(float), a_w, a_strata, a_psu)
        width = (k["upper"] - k["lower"]) / 100
        flag = (k["n"] < 30 or width >= 0.30
                or (width > 0.05 and width / (k["percent"] / 100) > 1.30)
                or k["boundary"] or k["design_df"] < 8)
        rows.append(dict(arm=label, rule=rule,
                         sbp_set_to=(sbp_value if rule == "set" else np.nan), subgroup=note,
                         n=int(below.sum()), N=len(base),
                         unweighted_pct=100 * below.sum() / len(base),
                         weighted_pct=k["percent"],
                         weighted_millions=a_w.sum() * k["percent"] / 100 / 1e6,
                         ci_lower=k["lower"], ci_upper=k["upper"], unreliable=flag,
                         median_baseline_ascvd=float(np.median(base["prevent_ascvd_10y_pct"])),
                         median_counterfactual_ascvd=float(np.median(asc))))

    st2 = d[d["untreated2"]].copy()
    yng = st2["age_years"].between(30, 49)
    dias = st2["systolic_bp_mmhg"] < 140
    for val in (120, 130):
        arm(f"all stage 2, SBP {val}", val, d["untreated2"].to_numpy())
        arm(f"ages 30-49, SBP {val}", val, (d["untreated2"] & d["age_years"].between(30, 49)).to_numpy())
        arm(f"SBP<140 (diastolic-only) stage 2, SBP {val}", val,
            (d["untreated2"] & (d["systolic_bp_mmhg"] < 140)).to_numpy())
    # realistic arm: one antihypertensive's worth, systolic 10 mmHg lower for everyone, all else unchanged
    arm("all stage 2, SBP -10 mmHg", None, d["untreated2"].to_numpy(), rule="minus10")
    arm("ages 30-49, SBP -10 mmHg", None, (d["untreated2"] & d["age_years"].between(30, 49)).to_numpy(),
        rule="minus10")
    arm("SBP<140 (diastolic-only) stage 2, SBP -10 mmHg", None,
        (d["untreated2"] & (d["systolic_bp_mmhg"] < 140)).to_numpy(), rule="minus10")
    cf = pd.DataFrame(rows)

    # baseline (measured SBP) for the same groups: nobody below 3% by construction
    base_rows = []
    for name, mask in [("all stage 2", d["untreated2"]),
                       ("ages 30-49", d["untreated2"] & d["age_years"].between(30, 49)),
                       ("SBP<140 (diastolic-only) stage 2", d["untreated2"] & (d["systolic_bp_mmhg"] < 140))]:
        sub = d[mask.to_numpy()]
        a_strata, a_psu, a_w = design_columns(sub)
        k = kg((sub["prevent_ascvd_10y_pct"] < 3.0).to_numpy(float), a_w, a_strata, a_psu)
        base_rows.append(dict(group=name, n=int(k["n"]), N=int(k["N"]),
                              unweighted_pct=100 * k["n"] / k["N"], weighted_pct=k["percent"],
                              weighted_millions=a_w.sum() * k["percent"] / 100 / 1e6,
                              median_measured_sbp=float(np.median(sub["systolic_bp_mmhg"]))))
    base_tab = pd.DataFrame(base_rows)

    # ---- 4. sensitivity: BP level within the stage 2 group
    sens = []
    for name, mask in [("SBP >=140", st2["systolic_bp_mmhg"] >= 140),
                       ("SBP >=160 or DBP >=100", (st2["systolic_bp_mmhg"] >= 160) | (st2["diastolic_bp_mmhg"] >= 100)),
                       ("DBP >=90 with SBP <140", (st2["systolic_bp_mmhg"] < 140) & (st2["diastolic_bp_mmhg"] >= 90)),
                       ("SBP 140-159", st2["systolic_bp_mmhg"].between(140, 159)),
                       ("SBP >=160", st2["systolic_bp_mmhg"] >= 160)]:
        a_strata, a_psu, a_w = design_columns(st2)
        k = kg(mask.to_numpy(float), a_w, a_strata, a_psu)
        width = (k["upper"] - k["lower"]) / 100
        flag = (k["n"] < 30 or width >= 0.30
                or (width > 0.05 and width / (k["percent"] / 100) > 1.30)
                or k["boundary"] or k["design_df"] < 8)
        sens.append(dict(measure=name, n=int(k["n"]), N=int(k["N"]),
                         unweighted_pct=100 * k["n"] / k["N"], weighted_pct=k["percent"],
                         weighted_millions=a_w.sum() * k["percent"] / 100 / 1e6,
                         ci_lower=k["lower"], ci_upper=k["upper"], unreliable=flag))
    sens_tab = pd.DataFrame(sens)

    # ---- 5. the overlap figure: both PREVENT-CVD <7.5% and PREVENT-HF <5%
    ov = []
    for name, mask in [("primary sample (all 1,383)", pd.Series(True, index=d.index)),
                       ("untreated stage 2 BP", d["untreated2"]),
                       ("ages 30-49, untreated stage 2", d["untreated2"] & d["age_years"].between(30, 49))]:
        sub = d[mask.to_numpy()]
        a_strata, a_psu, a_w = design_columns(sub)
        both_below = ((sub["prevent_cvd_10y_pct"] < 7.5) & (sub["prevent_hf_10y_pct"] < 5))
        k = kg(both_below.to_numpy(float), a_w, a_strata, a_psu)
        ov.append(dict(population=name, n=int(k["n"]), N=int(k["N"]),
                       unweighted_pct=100 * k["n"] / k["N"], weighted_pct=k["percent"],
                       weighted_millions=a_w.sum() * k["percent"] / 100 / 1e6,
                       ci_lower=k["lower"], ci_upper=k["upper"]))
        # and the complement groups, for the record
    for grp in ["Below both", "HF only", "CVD only", "Both"]:
        m = (d["threshold_group"] == grp).to_numpy()
        ov.append(dict(population=f"joint group: {grp}", n=int(m.sum()), N=len(d),
                       unweighted_pct=100 * m.sum() / len(d),
                       weighted_pct=wshare(m, d)["weighted_pct"],
                       weighted_millions=d["analysis_weight"].sum() * wshare(m, d)["weighted_pct"] / 100 / 1e6,
                       ci_lower=np.nan, ci_upper=np.nan))
    ov_tab = pd.DataFrame(ov)

    # ---- 6. paired design-based differences between arms on the same 255 adults
    # The same adults are scored under two counterfactuals, so the difference is the weighted mean
    # of the person-level indicator difference; its variance comes from the same design
    # linearisation, which keeps the correlation between the two arms.
    def below3_indicator(base, rule, value=None):
        b = base.copy()
        b["sbp"] = value if rule == "set" else (b["sbp"] - 10 if rule == "minus10" else b["sbp"])
        rr, _ = predict(b, coefs)
        asc = 100 * rr["ascvd"]
        if np.isnan(asc).any():
            raise SystemExit("paired difference: a counterfactual risk is missing")
        return (asc < 3.0).astype(float)

    def paired(mask, a, b, label):
        base = d[mask].copy()
        ia = below3_indicator(base, *a)
        ib = below3_indicator(base, *b)
        delta = ia - ib
        wgt = base["analysis_weight"].to_numpy(dtype=float)
        st, ps, _ = design_columns(base)
        mean, var, df = svymean_ratio(delta, wgt, st, ps)
        se = np.sqrt(var)
        half = stats.t.ppf(0.975, df) * se
        return dict(comparison=label, subgroup="", n_adults=len(base),
                    share_a_pct=100 * float((wgt * ia).sum() / wgt.sum()),
                    share_b_pct=100 * float((wgt * ib).sum() / wgt.sum()),
                    weighted_diff_pp=100 * mean,
                    unweighted_diff_pp=100 * float(delta.mean()),
                    se_pp=100 * se, design_df=df,
                    ci_lower_pp=100 * (mean - half), ci_upper_pp=100 * (mean + half),
                    n_discordant=int((delta != 0).sum()))

    pw = []
    pw.append(paired(d["untreated2"].to_numpy(), ("set", 120), ("set", 130), "SBP 120 minus SBP 130"))
    pw.append(paired(d["untreated2"].to_numpy(), ("set", 120), ("measured", None), "SBP 120 minus measured"))
    pw.append(paired(d["untreated2"].to_numpy(), ("set", 130), ("measured", None), "SBP 130 minus measured"))
    pw.append(paired(d["untreated2"].to_numpy(), ("minus10", None), ("measured", None), "SBP -10 minus measured"))
    pw.append(paired(d["untreated2"].to_numpy(), ("set", 120), ("minus10", None), "SBP 120 minus SBP -10"))
    yng_mask = (d["untreated2"] & d["age_years"].between(30, 49)).to_numpy()
    pw.append(paired(yng_mask, ("set", 120), ("set", 130), "SBP 120 minus SBP 130"))
    pw.append(paired(yng_mask, ("set", 120), ("measured", None), "SBP 120 minus measured"))
    pw.append(paired(yng_mask, ("minus10", None), ("measured", None), "SBP -10 minus measured"))
    pw_df = pd.DataFrame(pw)
    pw_df = pw_df[["subgroup", "comparison", "n_adults", "share_a_pct", "share_b_pct",
                   "weighted_diff_pp", "unweighted_diff_pp", "se_pp", "design_df",
                   "ci_lower_pp", "ci_upper_pp", "n_discordant"]]
    pw_df.loc[0:4, "subgroup"] = "all untreated stage 2"
    pw_df.loc[5:7, "subgroup"] = "ages 30-49"

    # ---- 7. three-category reclassification: <3%, 3% to <5%, 5% or above
    def cats(asc):
        return np.where(asc < 3.0, "below 3%", np.where(asc < 5.0, "3% to <5%", "5% or above"))

    base = d[d["untreated2"]].copy()
    st, ps, wgt = design_columns(base)
    arm_cols = {
        "measured": base["prevent_ascvd_10y_pct"].to_numpy(dtype=float),
        "SBP 120": 100 * predict(base.assign(sbp=120.0), coefs)[0]["ascvd"],
        "SBP 130": 100 * predict(base.assign(sbp=130.0), coefs)[0]["ascvd"],
        "SBP -10": 100 * predict(base.assign(sbp=base["sbp"] - 10.0), coefs)[0]["ascvd"],
    }
    reclass = []
    for arm_name, asc in arm_cols.items():
        cc = cats(asc)
        for cat in ["below 3%", "3% to <5%", "5% or above"]:
            m = cc == cat
            reclass.append(dict(arm=arm_name, category=cat, n=int(m.sum()), N=len(base),
                                unweighted_pct=100 * m.sum() / len(base),
                                weighted_pct=100 * float(wgt[m].sum() / wgt.sum()),
                                weighted_millions=float(wgt[m].sum()) / 1e6))
    reclass_df = pd.DataFrame(reclass)

    # the 2x2 the reviewer's suggestion would produce: is it degenerate?
    deg = {}
    for arm_name, asc in arm_cols.items():
        m = asc < 3.0
        deg[arm_name] = dict(arm=arm_name, n_below3=int(m.sum()), n_3_or_above=int((~m).sum()),
                             weighted_pct_below3=100 * float(wgt[m].sum() / wgt.sum()),
                             weighted_pct_3_or_above=100 * float(wgt[~m].sum() / wgt.sum()))
    deg_df = pd.DataFrame(deg).T.reset_index(drop=True)

    cf.to_csv(os.path.join(OUT, "counterfactual_sbp_arms.csv"), index=False)
    pw_df.to_csv(os.path.join(OUT, "paired_differences.csv"), index=False)
    reclass_df.to_csv(os.path.join(OUT, "reclassification_three_category.csv"), index=False)
    deg_df.to_csv(os.path.join(OUT, "reclassification_two_by_two_check.csv"), index=False)
    base_tab.to_csv(os.path.join(OUT, "counterfactual_baseline.csv"), index=False)
    sens_tab.to_csv(os.path.join(OUT, "sensitivity_bp_level.csv"), index=False)
    ov_tab.to_csv(os.path.join(OUT, "threshold_overlap.csv"), index=False)

    print("\n".join(log))
    print("\n--- baseline (measured SBP) ---\n" + base_tab.to_string(index=False))
    print("\n--- counterfactual arms ---\n" + cf.to_string(index=False))
    print("\n--- BP level sensitivity ---\n" + sens_tab.to_string(index=False))
    print("\n--- threshold overlap ---\n" + ov_tab.to_string(index=False))
    print("\n--- paired differences (same adults, design-based) ---\n" + pw_df.to_string(index=False))
    print("\n--- reclassification, three categories ---\n" + reclass_df.to_string(index=False))
    print("\n--- two-by-two check ---\n" + deg_df.to_string(index=False))


if __name__ == "__main__":
    main()
