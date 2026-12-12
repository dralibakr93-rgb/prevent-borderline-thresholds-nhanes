#!/usr/bin/env python3
"""A. Who bears the BP-driven band placement.

Stratifies the borderline band (PREVENT-ASCVD 3% to <5%, not using statins, n=1,383) by race and
ethnicity (RIDRETH3), family income to poverty ratio, education and health insurance, and reports
for each group: the share of that group's band members who fall below 3% once systolic pressure is
120 ("BP-driven"), the share who are untreated stage 2, and the counterfactual share below 3% among
the untreated stage 2. Age-standardised versions use direct standardisation to the band's own
weighted age distribution (30-49, 50-64, 65-79).

Writes results/extensions/equity_band.csv. Usage, from the repository root:
  python3 code/analysis/27_equity.py
"""

import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.getcwd(), "code/analysis"))
import lib_survey as sv  # noqa: E402

OUT = os.path.join(os.getcwd(), "results/extensions")
os.makedirs(OUT, exist_ok=True)
AGE_BANDS = [("30-49", 30, 49), ("50-64", 50, 64), ("65-79", 65, 79)]


def main():
    K = sv.load()
    band = K["P2"].to_numpy(bool)
    cf120, _ = sv.ascvd_at(K, np.full(len(K), 120.0))
    bp_driven = band & (cf120 < 3)
    unt = band & (K["stage2"].to_numpy(float) == 1) & (K["bp_tx"].to_numpy(float) == 0)
    _, _, w = sv.design(K)

    race = K["RIDRETH3"].map({1: "Mexican American", 2: "Other Hispanic", 3: "Non-Hispanic White",
                              4: "Non-Hispanic Black", 6: "Non-Hispanic Asian",
                              7: "Other or multiracial"}).fillna("Missing")
    pir = pd.cut(K["INDFMPIR"], [-np.inf, 1.3, 3.5, np.inf], right=False,
                 labels=["Below 1.3", "1.3 to <3.5", "3.5 or higher"]).astype(object).fillna("Missing")
    educ = K["DMDEDUC2"].map({1: "Less than high school", 2: "Less than high school",
                              3: "High school or GED", 4: "Some college",
                              5: "College graduate"}).fillna("Missing")
    ins = K["insured"].map({1.0: "Insured", 0.0: "Uninsured"}).fillna("Missing")

    age_group = pd.Series("other", index=K.index)
    for name, lo, hi in AGE_BANDS:
        age_group[(K["age"] >= lo) & (K["age"] <= hi)] = name
    band_age_share = {name: w[band & (age_group == name).to_numpy()].sum() / w[band].sum()
                      for name, _, _ in AGE_BANDS}

    rows = []
    for dim, series in [("Race and ethnicity", race), ("Family income to poverty ratio", pir),
                        ("Education", educ), ("Health insurance", ins)]:
        for g in sorted(series.unique()):
            gm = (series == g).to_numpy()
            dom = band & gm
            n_band = int(dom.sum())
            if n_band == 0:
                continue
            bp = sv.kg_share(K, dom, bp_driven.astype(float))
            un = sv.kg_share(K, dom, unt.astype(float))
            cf = sv.kg_share(K, unt & gm, bp_driven.astype(float))
            col = 100 * w[bp_driven & gm].sum() / w[bp_driven].sum() if w[bp_driven].sum() > 0 else np.nan

            # direct age standardisation to the band's own age distribution
            std_bp, std_un, cells_ok = 0.0, 0.0, True
            for name, _, _ in AGE_BANDS:
                am = (age_group == name).to_numpy()
                d = dom & am
                if d.sum() == 0:
                    cells_ok = False
                    break
                std_bp += band_age_share[name] * w[bp_driven & d].sum() / w[d].sum()
                std_un += band_age_share[name] * w[unt & d].sum() / w[d].sum()
            rows.append(dict(
                dimension=dim, group=g, n_band=n_band,
                band_composition_pct=100 * w[dom].sum() / w[band].sum(),
                bp_driven_n=bp["n"], bp_driven_pct=bp["percent"], bp_driven_lo=bp["lower"],
                bp_driven_hi=bp["upper"], bp_driven_df=bp["design_df"],
                bp_driven_thin=bp["unreliable"],
                bp_driven_column_pct=col,
                untreated2_n=un["n"], untreated2_pct=un["percent"], untreated2_lo=un["lower"],
                untreated2_hi=un["upper"], untreated2_thin=un["unreliable"],
                cf_among_untreated2_n=cf["n"], cf_among_untreated2_N=cf["N"],
                cf_among_untreated2_pct=cf["percent"], cf_lo=cf["lower"], cf_hi=cf["upper"],
                cf_thin=cf["unreliable"],
                age_std_bp_driven_pct=100 * std_bp if cells_ok else np.nan,
                age_std_untreated2_pct=100 * std_un if cells_ok else np.nan,
                age_std_cells_complete=cells_ok))
    tab = pd.DataFrame(rows)
    tab.to_csv(os.path.join(OUT, "equity_band.csv"), index=False)

    pd.set_option("display.width", 250)
    print(f"band n={int(band.sum())}, BP-driven n={int(bp_driven.sum())}, "
          f"untreated stage 2 n={int(unt.sum())}, design df={sv.kg_share(K, band, bp_driven.astype(float))['design_df']}")
    print(f"band age distribution used for standardisation: "
          f"{ {k: round(100*v,1) for k, v in band_age_share.items()} }")
    print()
    print(tab[["dimension", "group", "n_band", "band_composition_pct", "bp_driven_n",
               "bp_driven_pct", "bp_driven_lo", "bp_driven_hi", "bp_driven_column_pct",
               "untreated2_n", "untreated2_pct", "cf_among_untreated2_n",
               "cf_among_untreated2_pct", "cf_lo", "cf_hi",
               "age_std_bp_driven_pct", "age_std_untreated2_pct"]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
