#!/usr/bin/env python3
"""Single-visit blood-pressure measurement analysis on the FULL rebuilt frame, and the statin gap.

Runs on results/measurement/rebuilt_frame.csv.gz (written by 25_rebuild_frame.py: the pooled
42,995-record NHANES 2011-March 2020 design, rebuilt from the raw .xpt files and verified against
the release's published numbers).

For each definition of blood pressure - the release's, first reading only, mean of the first two,
mean of all available - this recomputes PREVENT-ASCVD for the whole frame, so the borderline band
(3% to <5%, not using statins) can be measured in both directions: adults who leave the band and
adults who enter it. It then repeats the SBP-120 counterfactual and cross-tabulates statin and
other lipid-lowering use against the counterfactual split.

Usage, from the repository root:  python3 code/analysis/26_measurement_full_frame.py
"""

import importlib.util
import os

import numpy as np
import pandas as pd

ROOT = os.getcwd()
OUT = os.path.join(ROOT, "results/measurement")
spec = importlib.util.spec_from_file_location(
    "cf", os.path.join(ROOT, "code/analysis/23_counterfactual_sbp_120_130.py"))
cf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cf)

K = pd.read_csv(os.path.join(OUT, "rebuilt_frame.csv.gz"))
coefs = cf.load_coefs()
STRATA = K["SDMVSTRA"].to_numpy()
PSU = K["SDMVPSU"].to_numpy()
W = K["analysis_weight"].to_numpy(float)

BASE = K[["age", "sex", "tc", "hdl", "egfr", "bmi", "diabetes", "smoking", "bp_tx", "statin"]].copy()


def ascvd_for(sbp):
    """PREVENT-ASCVD (%) for the whole frame at a given systolic pressure; NaN where unscorable."""
    b = BASE.copy()
    b["sbp"] = sbp
    b = b.rename(columns={"age": "age_years", "tc": "total_cholesterol_mg_dl",
                          "hdl": "hdl_cholesterol_mg_dl", "egfr": "egfr_ml_min_1_73m2",
                          "bmi": "bmi_kg_m2", "diabetes": "diabetes", "smoking": "current_smoking",
                          "bp_tx": "bp_treatment_reported", "statin": "statin_use"})
    b["sex"] = np.where(K["sex"].to_numpy() == 1, "Male", "Female")
    rr, ok = cf.predict(b, coefs)
    return 100 * rr["ascvd"], ok


def kg_share(mask, var):
    sub = np.asarray(mask, dtype=bool)
    z = np.asarray(var, dtype=float)[sub]
    if sub.sum() == 0:
        return dict(n=0, N=0, percent=np.nan, lower=np.nan, upper=np.nan, design_df=np.nan, unreliable=True)
    k = cf.kg(z, W[sub], STRATA[sub], PSU[sub])
    width = k["upper"] - k["lower"]
    unreliable = bool(k["n"] < 30 or width >= 30 or k["boundary"] or k["design_df"] < 8
                      or (width > 5 and width / k["percent"] > 1.30))
    return dict(n=int(k["n"]), N=int(k["N"]), percent=k["percent"], lower=k["lower"],
                upper=k["upper"], design_df=k["design_df"], unreliable=unreliable)


def wsum(mask):
    m = np.asarray(mask, dtype=bool)
    return W[m].sum() / 1e6


def kappa(a, b):
    a, b = np.asarray(a, bool), np.asarray(b, bool)
    po = float(np.mean(a == b))
    pa, pb = a.mean(), b.mean()
    pe = pa * pb + (1 - pa) * (1 - pb)
    return (po - pe) / (1 - pe) if pe < 1 else np.nan


def main():
    sys_cols = [c for c in K.columns if c.startswith("sy")]
    if not sys_cols:
        raise SystemExit("the rebuilt frame does not carry the individual readings")

    def first_positive(i):
        v = K.loc[i, sys_cols].to_numpy(float)
        v = v[np.isfinite(v) & (v > 0)]
        return v[0] if v.size else np.nan

    def first_two(i):
        v = K.loc[i, sys_cols].to_numpy(float)
        v = v[np.isfinite(v) & (v > 0)]
        return v[:2].mean() if v.size else np.nan

    def all_readings(i):
        v = K.loc[i, sys_cols].to_numpy(float)
        v = v[np.isfinite(v) & (v > 0)]
        return v.mean() if v.size else np.nan

    defs = {
        "release (first usable reading omitted; all readings in 2017-March 2020)": K["sbp"].to_numpy(float),
        "first reading only": np.array([first_positive(i) for i in K.index]),
        "mean of first two readings": np.array([first_two(i) for i in K.index]),
        "mean of all available readings": np.array([all_readings(i) for i in K.index]),
    }

    release_label = list(defs)[0]
    rel_asc = 100 * K["ascvd10"].to_numpy(float)   # frame stores fractions; ascvd_for() returns percent
    rel_band = K["P2"].to_numpy(bool)
    rel_unt = K["untreated2"].to_numpy(bool)
    cf_rel, _ = ascvd_for(np.full(len(K), 120.0))

    rows, masks, bands = [], {}, {}
    for label, sbp in defs.items():
        asc, ok = ascvd_for(sbp)
        # scorable under THIS definition: cf.predict() already applies the completeness and
        # accepted-range tests to the inputs it is given, including systolic 90-200; eligibility
        # (design, age, no reported CVD, not pregnant) comes from clinical_candidate.
        scorable = ok & K["clinical_candidate"].to_numpy(bool)
        band = scorable & (asc >= 3) & (asc < 5) & (K["statin"].to_numpy() == 0)
        stage2 = (sbp >= 140) | (K["dbp"].to_numpy(float) >= 90)
        unt = stage2 & (K["bp_tx"].to_numpy() == 0)
        masks[label] = dict(band=band, unt=unt, asc=asc, scorable=scorable)
        bands[label] = band
        ent = band & ~rel_band
        exi = rel_band & ~band
        cf_asc, _ = ascvd_for(np.full(len(K), 120.0))
        k = kg_share(unt & band, (cf_asc < 3).astype(float))
        rows.append(dict(
            definition=label,
            scorable_n=int(scorable.sum()),
            band_n=int(band.sum()), band_millions=wsum(band),
            entrants_n=int(ent.sum()), entrants_millions=wsum(ent),
            entrants_newly_scorable_n=int((ent & np.isnan(rel_asc)).sum()),
            entrants_from_below3_n=int((ent & (rel_asc < 3)).sum()),
            entrants_from_above5_n=int((ent & (rel_asc >= 5)).sum()),
            entrants_millions_from_below3=wsum(ent & (rel_asc < 3)),
            entrants_millions_from_above5=wsum(ent & (rel_asc >= 5)),
            exits_n=int(exi.sum()), exits_millions=wsum(exi),
            exits_to_below3_n=int((exi & (asc < 3)).sum()),
            exits_to_above5_n=int((exi & (asc >= 5)).sum()),
            exits_to_unscorable_n=int((exi & np.isnan(asc)).sum()),
            untreated2_n=int((unt & band).sum()),
            untreated2_millions=wsum(unt & band),
            untreated2_pct_of_band=100 * W[unt & band].sum() / W[band].sum() if band.any() else np.nan,
            cf_below3_n=k["n"], cf_below3_N=k["N"], cf_below3_pct=k["percent"],
            cf_below3_lower=k["lower"], cf_below3_upper=k["upper"], design_df=k["design_df"],
            cf_below3_unreliable=k["unreliable"]))
    tab = pd.DataFrame(rows)
    tab.to_csv(os.path.join(OUT, "measurement_full_frame.csv"), index=False)
    pd.set_option("display.width", 250)
    print(tab.to_string(index=False))

    # ---------------- pairwise agreement
    labels = list(defs)
    agree = []
    for i, a in enumerate(labels):
        for b in labels[i + 1:]:
            for measure, key in [("band membership", "band"), ("untreated stage 2", "unt")]:
                xa, xb = masks[a][key], masks[b][key]
                agree.append(dict(measure=measure, a=a, b=b, both=int((xa & xb).sum()),
                                  a_only=int((xa & ~xb).sum()), b_only=int((~xa & xb).sum()),
                                  neither=int((~xa & ~xb).sum()),
                                  agreement_pct=100 * float(np.mean(xa == xb)), kappa=kappa(xa, xb)))
    ag = pd.DataFrame(agree)
    ag.to_csv(os.path.join(OUT, "measurement_agreement.csv"), index=False)
    print()
    print(ag.to_string(index=False))

    # ---------------- counterfactual split and the statin gap
    leaves = rel_unt & rel_band & (cf_rel < 3)
    stays = rel_unt & rel_band & ~(cf_rel < 3)
    print(f"\nrelease definition, inside the band: {int(rel_band.sum())} adults; untreated stage 2 "
          f"{int((rel_unt & rel_band).sum())}; would leave at SBP 120 {int(leaves.sum())}; "
          f"stay {int(stays.sum())}")

    rx_col = "rx_records" if "rx_records" in K.columns else "rx_records_x"
    p1 = K["P1"].to_numpy(bool)
    gap = []
    for gname, gmask in [("band, not using statins (P2, n=1,383)", rel_band),
                         ("band including statin users (P1)", p1)]:
        p1_unt = (gmask & (K["stage2"].to_numpy() == 1) & (K["bp_tx"].to_numpy() == 0))
        lv = p1_unt & (cf_rel < 3)
        st = p1_unt & ~(cf_rel < 3)
        for sname, smask in [("all", gmask), ("would leave the band at SBP 120", lv),
                             ("would stay in the band at SBP 120", st)]:
            for vname, var in [("statin (release definition, name or Multum class)",
                                K["statin"].to_numpy(float)),
                               ("statin by drug name only", K["statin_initial"].to_numpy(float)),
                               ("other lipid-lowering agent by name",
                                K["other_llt_by_name"].fillna(False).astype(float)),
                               ("statin status uncertain", K["statin_uncertainty"].fillna(False).astype(float))]:
                k = kg_share(smask, var)
                gap.append(dict(frame=gname, group=sname, variable=vname, n=k["n"], N=k["N"],
                                weighted_pct=k["percent"], ci_lower=k["lower"], ci_upper=k["upper"],
                                design_df=k["design_df"], unreliable=k["unreliable"]))
    gap_df = pd.DataFrame(gap)
    gap_df.to_csv(os.path.join(OUT, "statin_gap_full_frame.csv"), index=False)
    print()
    print(gap_df.to_string(index=False))

    # ---------------- other lipid-lowering agents, from the raw prescription names
    print("\nother lipid-lowering agents among the band:",
          int(K.loc[rel_band, "other_llt_by_name"].fillna(False).sum()) if "other_llt_by_name" in K else "not carried")


if __name__ == "__main__":
    main()
