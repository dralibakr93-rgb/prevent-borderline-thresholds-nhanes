#!/usr/bin/env python3
"""B. Migration between the 2013 ACC/AHA pooled cohort equations and PREVENT.

Computes 10-year hard-ASCVD risk with the pooled cohort equations (Goff et al., Circulation 2014,
Appendix 7 Table A) on the rebuilt frame, restricted to ages 40-79 as the equation requires, and
compares statin-consideration zones and the paper's 3% to <5% band against PREVENT-ASCVD.

Race: the African American equation where RIDRETH3 is non-Hispanic Black, the white equation
otherwise. There is no Asian-specific pooled cohort equation, so non-Hispanic Asian participants
are scored with the white equation; the guideline itself recommends that. The coefficients are
checked against the four worked examples printed in the guideline's Table A before anything is
reported.

Writes results/extensions/pce_migration.csv. Usage, from the repository root:
  python3 code/analysis/28_pce_migration.py
"""

import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.getcwd(), "code/analysis"))
import lib_survey as sv  # noqa: E402

OUT = os.path.join(os.getcwd(), "results/extensions")
os.makedirs(OUT, exist_ok=True)

# Goff DC Jr et al., 2013 ACC/AHA guideline, Appendix 7 Table A.
# order: ln_age, ln_age2, ln_tc, ln_age_ln_tc, ln_hdl, ln_age_ln_hdl,
#        ln_sbp_treated, ln_age_ln_sbp_treated, ln_sbp_untreated, ln_age_ln_sbp_untreated,
#        smoker, ln_age_smoker, diabetes, mean, s10
PCE = {
    ("white", "female"): dict(c=[-29.799, 4.884, 13.540, -3.114, -13.578, 3.149, 2.019, 0.0,
                                 1.957, 0.0, 7.574, -1.665, 0.661], mean=-29.18, s10=0.9665),
    ("aa", "female"): dict(c=[17.114, 0.0, 0.940, 0.0, -18.920, 4.475, 29.291, -6.432,
                              27.820, -6.087, 0.691, 0.0, 0.874], mean=86.61, s10=0.9533),
    ("white", "male"): dict(c=[12.344, 0.0, 11.853, -2.664, -7.990, 1.769, 1.797, 0.0,
                               1.764, 0.0, 7.837, -1.795, 0.658], mean=61.18, s10=0.9144),
    ("aa", "male"): dict(c=[2.469, 0.0, 0.302, 0.0, -0.307, 0.0, 1.916, 0.0,
                            1.809, 0.0, 0.549, 0.0, 0.645], mean=19.54, s10=0.8954),
}


def pce_risk(age, tc, hdl, sbp, treated, smoker, diabetes, race, sex):
    la, ltc, lhdl, lsbp = np.log(age), np.log(tc), np.log(hdl), np.log(sbp)
    out = np.full(len(np.asarray(age, float)), np.nan)
    for (r, s), p in PCE.items():
        sel = (np.asarray(race) == r) & (np.asarray(sex) == s)
        if not sel.any():
            continue
        c = p["c"]
        tr = np.asarray(treated, float) == 1
        z = (c[0] * la + c[1] * la ** 2 + c[2] * ltc + c[3] * la * ltc + c[4] * lhdl +
             c[5] * la * lhdl + c[11] * la * np.asarray(smoker, float) +
             c[12] * np.asarray(diabetes, float))
        z = z + np.where(tr, c[6] * lsbp + c[7] * la * lsbp, c[8] * lsbp + c[9] * la * lsbp)
        z = z + c[10] * np.asarray(smoker, float)
        risk = 1 - p["s10"] ** np.exp(z - p["mean"])
        out = np.where(sel, 100 * risk, out)
    return out


def check_examples():
    """The guideline's own worked example: 55 y, TC 213, HDL 50, untreated SBP 120, nonsmoker."""
    got = {}
    for race, sex, expect in [("white", "female", 2.1), ("aa", "female", 3.0),
                              ("white", "male", 5.3), ("aa", "male", 6.1)]:
        r = pce_risk([55.0], [213.0], [50.0], [120.0], [0], [0], [0], [race], [sex])[0]
        got[f"{race} {sex}"] = (round(float(r), 1), expect)
    # the guideline prints its coefficient x value column rounded, which moves the worked
    # examples by up to 0.1 percentage point; allow that and no more.
    bad = {k: v for k, v in got.items() if abs(v[0] - v[1]) > 0.15}
    if bad:
        raise SystemExit(f"pooled cohort equation check failed against the guideline: {bad}")
    return got


def main():
    print("guideline worked examples (computed, printed):", check_examples())
    K = sv.load()
    _, _, w = sv.design(K)

    elig = (K["score_ready"].to_numpy(bool) & (K["age"] >= 40) & (K["age"] <= 79)
            & (K["statin"].to_numpy(float) == 0))
    race = np.where(K["RIDRETH3"].to_numpy(float) == 4, "aa", "white")
    sex = np.where(K["sex"].to_numpy(float) == 1, "male", "female")
    pce = pce_risk(K["age"], K["tc"], K["hdl"], K["sbp"], K["bp_tx"], K["smoking"],
                   K["diabetes"], race, sex)
    prevent = 100 * K["ascvd10"].to_numpy(float)
    cf120, _ = sv.ascvd_at(K, np.full(len(K), 120.0))
    prevent120 = cf120
    pop = elig & np.isfinite(pce) & np.isfinite(prevent)
    print(f"population: {int(pop.sum())} adults 40-79, statin-naive, scoreable by both equations "
          f"({w[pop].sum() / 1e6:.1f}M weighted); Asian participants scored with the white "
          f"equation: {int((pop & (K['RIDRETH3'].to_numpy(float) == 6)).sum())}")

    rows = []

    def zone_row(label, thr, a, b, bpdriven_var):
        za, zb = pop & (a >= thr), pop & (b >= thr)
        movers_in, movers_out = zb & ~za, za & ~zb
        both = int((za & zb).sum())
        rows.append(dict(analysis=label, threshold=thr,
                         zone_a_n=int(za.sum()), zone_a_millions=w[za].sum() / 1e6,
                         zone_b_n=int(zb.sum()), zone_b_millions=w[zb].sum() / 1e6,
                         movers_in_n=int(movers_in.sum()), movers_in_millions=w[movers_in].sum() / 1e6,
                         movers_out_n=int(movers_out.sum()), movers_out_millions=w[movers_out].sum() / 1e6,
                         both_n=both,
                         agreement_pct=100 * float(np.mean(za[pop] == zb[pop])),
                         kappa=sv.kappa(za[pop], zb[pop]),
                         movers_out_sbp_ge140_n=int((movers_out & (K["sbp"].to_numpy(float) >= 140)).sum()),
                         movers_out_untreated2_n=int((movers_out & (K["stage2"].to_numpy(float) == 1)
                                                      & (K["bp_tx"].to_numpy(float) == 0)).sum()),
                         movers_out_median_a=float(np.median(a[movers_out])) if movers_out.any() else np.nan,
                         movers_out_median_b=float(np.median(b[movers_out])) if movers_out.any() else np.nan,
                         bp_driven_among_movers_in_n=int((movers_in & bpdriven_var).sum()),
                         bp_driven_among_movers_out_n=int((movers_out & bpdriven_var).sum()),
                         movers_in_total_n=int(movers_in.sum())))

    # primary: the statin-consideration zone at 7.5%, the 2013 ACC/AHA threshold, applied to both
    bpdriven75 = pop & (prevent120 < 7.5)
    zone_row("statin-consideration zone (>=7.5%)", 7.5, pce, prevent, bpdriven75)
    # secondary: the paper's own band, 3% to <5%, under each equation
    band_pce = pop & (pce >= 3) & (pce < 5)
    band_prev = pop & (prevent >= 3) & (prevent < 5)
    bpdriven3 = pop & (prevent120 < 3)
    rows.append(dict(analysis="paper band (3% to <5%)", threshold=np.nan,
                     zone_a_n=int(band_pce.sum()), zone_a_millions=w[band_pce].sum() / 1e6,
                     zone_b_n=int(band_prev.sum()), zone_b_millions=w[band_prev].sum() / 1e6,
                     movers_in_n=int((band_prev & ~band_pce).sum()),
                     movers_in_millions=w[band_prev & ~band_pce].sum() / 1e6,
                     movers_out_n=int((band_pce & ~band_prev).sum()),
                     movers_out_millions=w[band_pce & ~band_prev].sum() / 1e6,
                     both_n=int((band_pce & band_prev).sum()),
                     agreement_pct=100 * float(np.mean(band_pce[pop] == band_prev[pop])),
                     kappa=sv.kappa(band_pce[pop], band_prev[pop]),
                     bp_driven_among_movers_in_n=int((band_prev & ~band_pce & bpdriven3).sum()),
                     bp_driven_among_movers_out_n=int((band_pce & ~band_prev & bpdriven3).sum()),
                     movers_in_total_n=int((band_prev & ~band_pce).sum())))

    tab = pd.DataFrame(rows)
    tab["a_equation"] = "pooled cohort equations"
    tab["b_equation"] = "PREVENT-ASCVD"
    tab.to_csv(os.path.join(OUT, "pce_migration.csv"), index=False)

    pd.set_option("display.width", 250)
    print()
    print(tab.to_string(index=False))
    print()
    print(f"risk distribution in the population (weighted): PCE median "
          f"{np.median(pce[pop]):.1f}%, PREVENT median {np.median(prevent[pop]):.1f}%; "
          f"PCE >=7.5%: {100 * w[pop & (pce >= 7.5)].sum() / w[pop].sum():.1f}%, "
          f"PREVENT >=7.5%: {100 * w[pop & (prevent >= 7.5)].sum() / w[pop].sum():.1f}%")
    print(f"adults with LDL >=190 mg/dL in the population: "
          f"{int((pop & (K['ldl'] >= 190)).sum())}")


if __name__ == "__main__":
    main()
