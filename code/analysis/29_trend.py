#!/usr/bin/env python3
"""C. Trend across cycles, 2011-2012 to 2017-March 2020.

Weighted prevalence by cycle and a survey-weighted test for trend with cycle as an ordinal term,
for three outcomes: band membership as a share of the statin-naive scoreable population, the
BP-driven share of the band (adults who fall below 3% with systolic at 120), and untreated stage 2
within the band. Overall and by age group, with and without age in the model.

The 2017-March 2020 prepandemic cycle covers 3.2 years and carries its own weights; it is coded as
the fourth ordinal step. Design-based variance throughout, with the full PSU grid (design df 72).

Writes results/extensions/trend.csv and results/extensions/trend_tests.csv. Usage, from the
repository root:  python3 code/analysis/29_trend.py
"""

import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.getcwd(), "code/analysis"))
import lib_survey as sv  # noqa: E402

OUT = os.path.join(os.getcwd(), "results/extensions")
os.makedirs(OUT, exist_ok=True)
CYCLES = ["2011", "2013", "2015", "2017_March2020"]
AGE_GROUPS = [("30-49", 30, 49), ("50-64", 50, 64), ("65-79", 65, 79)]


def main():
    K = sv.load()
    _, _, w = sv.design(K)
    cyc_ord = K["cycle"].map({c: i for i, c in enumerate(CYCLES)}).to_numpy(float)
    # cycle midpoints in years, so the uneven spacing (the last cycle covers 3.2 years) can be
    # handled as a continuous exposure alongside the ordinal term the analysis asked for
    midpoints = {"2011": 2011.5, "2013": 2013.5, "2015": 2015.5, "2017_March2020": 2018.6}
    year_c = K["cycle"].map(midpoints).to_numpy(float) - 2014.0
    denom = K["score_ready"].to_numpy(bool) & (K["statin"].to_numpy(float) == 0)
    band = K["P2"].to_numpy(bool)
    cf120, _ = sv.ascvd_at(K, np.full(len(K), 120.0))
    bp_driven = band & (cf120 < 3)
    unt = band & (K["stage2"].to_numpy(float) == 1) & (K["bp_tx"].to_numpy(float) == 0)

    rows = []
    for label, lo, hi in [("All", 30, 79)] + AGE_GROUPS:
        age_ok = (K["age"] >= lo) & (K["age"] <= hi)
        for cyc in CYCLES:
            cm = (K["cycle"] == cyc).to_numpy() & age_ok.to_numpy()
            d = denom & cm
            b = band & cm
            k_band = sv.kg_share(K, d, band.astype(float))
            k_bp = sv.kg_share(K, b, bp_driven.astype(float))
            k_un = sv.kg_share(K, b, unt.astype(float))
            rows.append(dict(group=label, cycle=cyc, population_n=int(d.sum()),
                             population_millions=w[d].sum() / 1e6,
                             band_n=int(b.sum()), band_pct=k_band["percent"],
                             band_lo=k_band["lower"], band_hi=k_band["upper"],
                             band_millions=w[b].sum() / 1e6,
                             bp_driven_n=int((b & bp_driven).sum()),
                             bp_driven_pct=k_bp["percent"], bp_driven_lo=k_bp["lower"],
                             bp_driven_hi=k_bp["upper"], bp_driven_thin=k_bp["unreliable"],
                             untreated2_n=int((b & unt).sum()), untreated2_pct=k_un["percent"],
                             untreated2_lo=k_un["lower"], untreated2_hi=k_un["upper"],
                             untreated2_thin=k_un["unreliable"]))
    tab = pd.DataFrame(rows)
    tab.to_csv(os.path.join(OUT, "trend.csv"), index=False)

    tests = []
    for label, lo, hi in [("All", 30, 79)] + AGE_GROUPS:
        age_ok = ((K["age"] >= lo) & (K["age"] <= hi)).to_numpy()
        for outcome, dom in [("band membership, share of the statin-naive population", denom & age_ok),
                             ("BP-driven share of the band", band & age_ok),
                             ("untreated stage 2 within the band", band & age_ok)]:
            y = {"band membership, share of the statin-naive population": band,
                 "BP-driven share of the band": bp_driven,
                 "untreated stage 2 within the band": unt}[outcome].astype(float)
            X1 = np.column_stack([np.ones(len(K)), cyc_ord])
            r1 = sv.svy_logit(K, dom, y, X1, ["intercept", "cycle"])
            age_c = (K["age"].to_numpy(float) - 55) / 10
            X2 = np.column_stack([np.ones(len(K)), cyc_ord, age_c])
            r2 = sv.svy_logit(K, dom, y, X2, ["intercept", "cycle", "age_per_10y"])
            X3 = np.column_stack([np.ones(len(K)), year_c])
            r3 = sv.svy_logit(K, dom, y, X3, ["intercept", "year"])
            X4 = np.column_stack([np.ones(len(K)), year_c, age_c])
            r4 = sv.svy_logit(K, dom, y, X4, ["intercept", "year", "age_per_10y"])
            tests.append(dict(group=label, outcome=outcome, n_domain=int(dom.sum()),
                              or_per_cycle=np.exp(r1.coef[1]), p_trend=r1.p[1],
                              design_df=int(r1.design_df.iloc[0]),
                              or_per_cycle_age_adjusted=np.exp(r2.coef[1]),
                              p_trend_age_adjusted=r2.p[1],
                              or_age_per_10y=np.exp(r2.coef[2]), p_age=r2.p[2],
                              or_per_year=np.exp(r3.coef[1]), p_per_year=r3.p[1],
                              or_per_year_age_adjusted=np.exp(r4.coef[1]),
                              p_per_year_age_adjusted=r4.p[1]))
    tt = pd.DataFrame(tests)
    tt.to_csv(os.path.join(OUT, "trend_tests.csv"), index=False)

    pd.set_option("display.width", 250)
    print(f"statin-naive scoreable population: {int(denom.sum())} records, "
          f"{w[denom].sum() / 1e6:.1f}M weighted; band {int(band.sum())}")
    print()
    print(tab.round(2).to_string(index=False))
    print()
    print(tt.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
