#!/usr/bin/env python3
"""Rebuild the release's analytic frame from the raw NHANES SAS transport files, in Python, and
check it against the release's published numbers before anything else is computed.

This mirrors, line by line, the release's own derivation:
  code/02_read_nhanes.R      which files are read
  code/03_derive_nhanes.R    inputs, eligibility, weights, medication classes, PREVENT risks
  code/03_derive_samples.R   the pooled design and the primary-sample domain
  code/helpers/nhanes_inputs.R, prevent_equations.R

Everything is read from data/raw/nhanes (the 57 files listed in
data/reference/raw_file_inventory.csv, checksums verified). No value is taken from the release's
own derived or analytic files; the analytic extract is used only as a comparison target.

Writes results/measurement/rebuilt_frame.csv.gz (the pooled frame with PREVENT risks under the
release's blood-pressure definition) and results/measurement/reproduction_check.csv.

Usage, from the repository root:  python3 code/analysis/25_rebuild_frame.py
"""

import importlib.util
import os
import re

import numpy as np
import pandas as pd

ROOT = os.getcwd()
RAW = os.path.join(ROOT, "data/raw/nhanes")
OUT = os.path.join(ROOT, "results/measurement")
os.makedirs(OUT, exist_ok=True)

spec = importlib.util.spec_from_file_location(
    "cf", os.path.join(ROOT, "code/analysis/23_counterfactual_sbp_120_130.py"))
cf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cf)

CYCLES = [
    dict(cycle="2011", year=2011, suffix="_G", special=False),
    dict(cycle="2013", year=2013, suffix="_H", special=False),
    dict(cycle="2015", year=2015, suffix="_I", special=False),
    dict(cycle="2017_March2020", year=2017, suffix="", special=True),
]
CORE = ["DEMO", "BMX", "BPX", "BPQ", "SMQ", "DIQ", "MCQ", "RXQ_RX", "HIQ"]
LABS = ["TCHOL", "HDL", "BIOPRO", "ALB_CR", "GHB", "TRIGLY"]

WANT = re.compile(r"^(SEQN|BMXBMI|BPXSY[1-4]|BPXDI[1-4]|BPXOSY[1-3]|BPXODI[1-3]|BPQ020|BPQ040A|"
                  r"BPQ050A|SMQ020|SMQ040|DIQ010|MCQ160[B-F]|LBXTC|LBDHDD|LBXSCR|URXUMA|URXUCR|"
                  r"LBXGH|LBDLDL|LBXTR|WTSAF2YR|WTSAFPRP|HIQ011)$")

STATINS = ["ATORVASTATIN", "FLUVASTATIN", "LOVASTATIN", "PITAVASTATIN", "PRAVASTATIN",
           "ROSUVASTATIN", "SIMVASTATIN", "CERIVASTATIN"]
STATIN_PAT = "|".join(STATINS)
OTHER_LLT = ["EZETIMIBE", "FENOFIBRATE", "GEMFIBROZIL", "CHOLESTYRAMINE", "COLESEVELAM",
             "COLESTIPOL", "EVOLOCUMAB", "ALIROCUMAB", "NIACIN", "ICOSAPENT", "INCLISIRAN",
             "BEMPEDOIC"]
OTHER_LLT_PAT = "|".join(OTHER_LLT)
UNRESOLVED = re.compile(r"^(?:55555|77777|99999)$|UNKNOWN|UNSPECIFIED|UNIDENTIFIED")

PREVENT_INPUTS = ["age", "sex", "tc", "hdl", "sbp", "egfr", "bmi", "diabetes", "smoking",
                  "bp_tx", "statin"]


# ------------------------------------------------------------------ raw reading
def read_component(stem):
    path = os.path.join(RAW, stem + ".xpt")
    if not os.path.exists(path):
        raise SystemExit(f"missing raw file {path}")
    d = pd.read_sas(path, format="xport")
    # pandas returns SAS missing numerics in XPORT files as ~5.4e-79 rather than NaN; R reads NA.
    for c in d.columns:
        if d[c].dtype.kind == "f":
            v = d[c].to_numpy().copy()
            v[np.abs(v) < 1e-70] = np.nan
            d[c] = v
    return d


def getv(d, name):
    """Value of a variable, or NA when the cycle does not release it."""
    if name in d.columns:
        return pd.to_numeric(d[name], errors="coerce").to_numpy(dtype=float)
    return np.full(len(d), np.nan)


def bpmean(x, omit=True, diastolic=False):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x) & (x >= 0)]
    if x.size == 0:
        return np.nan
    if diastolic and np.all(x == 0):
        return 0.0
    x = x[x > 0]
    if x.size == 0:
        return np.nan
    if omit and x.size > 1:
        x = x[1:]
    return float(x.mean())


def egfr_ckd_epi(scr, age, sex):
    k = np.where(sex == 2, .7, .9)
    a = np.where(sex == 2, -.241, -.302)
    return 142 * np.minimum(scr / k, 1) ** a * np.maximum(scr / k, 1) ** (-1.2) * .9938 ** age * \
        np.where(sex == 2, 1.012, 1)


def decode(s):
    return s.astype(str).str.replace(r"^b'|'$", "", regex=True).str.upper().str.strip()


# ------------------------------------------------------------------ medications
def drug_dictionary():
    """Multum therapeutic classes: statin 173, antihypertensives 42-49/55/56/342/482, diabetes 99."""
    d = read_component("RXQ_DRUG")
    catcols = [c for c in d.columns if re.fullmatch(r"RXD[DI]CI[1-6][ABC]", c)]
    hit = lambda code: (d[catcols] == code).any(axis=1).to_numpy()
    d["statin_class"] = hit(173)
    d["bp_class"] = np.column_stack([hit(c) for c in (42, 43, 44, 47, 48, 49, 55, 56, 342, 482)]).any(axis=1) | \
        decode(d["RXDDRUG"]).str.contains("HYDRALAZINE|MINOXIDIL$", regex=True).to_numpy()
    d["diabetes_class"] = hit(99)
    d["RXDDRGID"] = decode(d["RXDDRGID"])
    return d[["RXDDRGID", "statin_class", "bp_class", "diabetes_class"]].drop_duplicates("RXDDRGID")


def rx_records(stem, dictionary):
    z = read_component(stem)
    use = pd.to_numeric(z["RXDUSE" if "RXDUSE" in z.columns else "RXD030"], errors="coerce").to_numpy(float)
    drug = decode(z["RXDDRUG" if "RXDDRUG" in z.columns else "RXD240B"])
    namehit = drug.str.contains(STATIN_PAT, regex=True).to_numpy()
    unknown = (drug.eq("") | drug.eq("NAN") | drug.str.contains(UNRESOLVED, regex=True)).to_numpy()
    j = pd.Series(decode(z["RXDDRGID"])).map(
        dictionary.set_index("RXDDRGID")["statin_class"]).to_numpy()
    jbp = pd.Series(decode(z["RXDDRGID"])).map(
        dictionary.set_index("RXDDRGID")["bp_class"]).to_numpy()
    jdm = pd.Series(decode(z["RXDDRGID"])).map(
        dictionary.set_index("RXDDRGID")["diabetes_class"]).to_numpy()
    return pd.DataFrame({"SEQN": z["SEQN"].astype(int), "use": use, "unknown": unknown,
                         "hit": namehit | (j == True),                       # noqa: E712
                         "bp": jbp == True, "dm": jdm == True,               # noqa: E712
                         "other_llt": drug.str.contains(OTHER_LLT_PAT, regex=True).to_numpy()})


def medication_status(rr):
    """Per participant: the initial (name-based) statin flag of collapse_rx(), and the reconciled
    flags of medication_status() that the release actually uses."""
    def one(g):
        use = g.use.to_numpy(float)
        use_known = ~np.isnan(use)
        all2 = bool(np.all((use == 2) & use_known))
        all1 = bool(np.all((use == 1) & use_known))
        any_unknown = bool(np.any(g.unknown.to_numpy()))
        hit = bool(np.any(g.hit.to_numpy()))
        # collapse_rx(): name-only statin flag
        statin_init = 1.0 if hit else (0.0 if (all2 or (all1 and not any_unknown)) else np.nan)
        return pd.Series(dict(rx_records=len(g), statin_init=statin_init,
                              statin_recon=1.0 if hit else (0.0 if (all2 or (all1 and not any_unknown)) else np.nan),
                              statin_uncertainty=bool(np.any(g.unknown.to_numpy() & (use == 1))) and not hit,
                              bp_rx=1.0 if g.bp.any() else (0.0 if (all2 or (all1 and not any_unknown)) else np.nan),
                              diabetes_rx=1.0 if g.dm.any() else (0.0 if (all2 or (all1 and not any_unknown)) else np.nan),
                              other_llt_by_name=bool(g.other_llt.any())))
    return rr.groupby("SEQN").apply(one, include_groups=False).reset_index()


def collapse_rx_nameonly(rr):
    """collapse_rx() in nhanes_inputs.R: statin from drug names only, joined before scoring."""
    def one(g):
        use = g.use.to_numpy(float)
        use_known = ~np.isnan(use)
        all2 = bool(np.all((use == 2) & use_known))
        all1 = bool(np.all((use == 1) & use_known))
        any_unknown = bool(np.any(g.unknown.to_numpy()))
        hit = bool(np.any(g.hit.to_numpy()))
        return pd.Series(dict(rx_records=len(g),
                              statin=1.0 if hit else (0.0 if (all2 or (all1 and not any_unknown)) else np.nan)))
    return rr.groupby("SEQN").apply(one, include_groups=False).reset_index()


# ------------------------------------------------------------------ one cycle
def build_cycle(cycle, year, suffix, special, dictionary, coefs):
    stems = ([("P_" + s.replace("BPX", "BPXO")) for s in CORE + LABS] if special
             else [s + suffix for s in CORE + LABS])
    dat = {s: read_component(s) for s in stems}
    demo_stem = "P_DEMO" if special else "DEMO" + suffix
    demo = dat[demo_stem]
    keep = [c for c in ["SEQN", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "RIDRETH3", "DMDEDUC2",
                        "INDFMPIR", "RIDEXPRG", "RIDSTATR", "SDMVSTRA", "SDMVPSU", "WTMEC2YR",
                        "WTMECPRP"] if c in demo.columns]
    d = demo[keep].copy()
    d["SEQN"] = d["SEQN"].astype(int)
    if d.SEQN.duplicated().any():
        raise SystemExit(f"{cycle}: duplicate SEQN in the demographic file")

    for s in stems:
        if s == demo_stem or "RXQ_RX" in s:
            continue
        z = dat[s]
        if z.SEQN.duplicated().any():
            raise SystemExit(f"{cycle}: {s} has duplicate SEQN")
        cols = [c for c in z.columns if WANT.match(c)]
        if not cols:
            continue
        clash = set(cols) & set(d.columns) - {"SEQN"}
        if clash:
            raise SystemExit(f"{cycle}: {s} repeats columns {clash}")
        d = d.merge(z[cols], on="SEQN", how="left")

    # ---- prescription files
    rx_stem = "P_RXQ_RX" if special else "RXQ_RX" + suffix
    rr = rx_records(rx_stem, dictionary)
    d = d.merge(collapse_rx_nameonly(rr), on="SEQN", how="left")
    d = d.merge(medication_status(rr), on="SEQN", how="left")

    # ---- PREVENT inputs (code/03_derive_nhanes.R)
    d["cycle"] = cycle
    d["year"] = year
    d["special"] = special
    d["age"] = getv(d, "RIDAGEYR")
    d["sex"] = getv(d, "RIAGENDR")
    d["bmi"] = getv(d, "BMXBMI")
    d["tc"] = getv(d, "LBXTC")
    d["hdl"] = getv(d, "LBDHDD")

    sys_cols = ["BPXOSY1", "BPXOSY2", "BPXOSY3"] if special else ["BPXSY1", "BPXSY2", "BPXSY3", "BPXSY4"]
    dia_cols = ["BPXODI1", "BPXODI2", "BPXODI3"] if special else ["BPXDI1", "BPXDI2", "BPXDI3", "BPXDI4"]
    S = np.column_stack([getv(d, c) for c in sys_cols])
    D = np.column_stack([getv(d, c) for c in dia_cols])
    omit = not special
    d["sbp_all"] = [bpmean(S[i], omit=False) for i in range(len(d))]
    d["sbp_omit"] = [bpmean(S[i], omit=True) for i in range(len(d))]
    d["dbp_all"] = [bpmean(D[i], omit=False, diastolic=True) for i in range(len(d))]
    d["dbp_omit"] = [bpmean(D[i], omit=True, diastolic=True) for i in range(len(d))]
    d["sbp"] = d["sbp_all"] if special else d["sbp_omit"]
    d["dbp"] = d["dbp_all"] if special else d["dbp_omit"]
    d["n_readings"] = (S > 0).sum(axis=1)
    for j in range(4):
        d[f"sy{j+1}"] = S[:, j] if j < S.shape[1] else np.nan
        d[f"di{j+1}"] = D[:, j] if j < D.shape[1] else np.nan
    d["bp_method"] = "oscillometric_all_valid" if special else "auscultatory_first_usable_omitted"

    scr = getv(d, "LBXSCR")
    d["scr"] = scr
    d["egfr"] = egfr_ckd_epi(scr, d["age"].to_numpy(float), d["sex"].to_numpy(float))
    d["uacr"] = 100 * getv(d, "URXUMA") / getv(d, "URXUCR")
    d["hba1c"] = getv(d, "LBXGH")
    d["ldl"] = getv(d, "LBDLDL")
    d["tg"] = getv(d, "LBXTR")

    di = getv(d, "DIQ010")
    d["diabetes"] = np.where(di == 1, 1.0, np.where(np.isin(di, (2, 3)), 0.0, np.nan))
    s1, s2 = getv(d, "SMQ020"), getv(d, "SMQ040")
    d["smoking"] = np.where((s1 == 1) & np.isin(s2, (1, 2)), 1.0,
                            np.where((s1 == 2) | ((s1 == 1) & (s2 == 3)), 0.0, np.nan))
    b1, b2, b3 = getv(d, "BPQ020"), getv(d, "BPQ040A"), getv(d, "BPQ050A")
    d["bp_tx"] = np.where(b3 == 1, 1.0,
                          np.where(b3 == 2, 0.0,
                                   np.where(np.isnan(b3) & ((b1 == 2) | ((b1 == 1) & (b2 == 2))), 0.0, np.nan)))
    d["told_high_bp"] = np.where(b1 == 1, 1.0, np.where(b1 == 2, 0.0, np.nan))

    cv = np.column_stack([getv(d, f"MCQ160{c}") for c in "BCDEF"])
    d["cvd_positive"] = (cv == 1).sum(axis=1) > 0
    d["cvd_negative"] = (cv == 2).sum(axis=1) == 5

    hq = getv(d, "HIQ011")
    d["insured"] = np.where(hq == 1, 1.0, np.where(hq == 2, 0.0, np.nan))
    pg = getv(d, "RIDEXPRG")
    d["pregnant_known"] = pg == 1
    d["weight_native"] = getv(d, "WTMECPRP") if special else getv(d, "WTMEC2YR")
    d["fast_weight_native"] = getv(d, "WTSAFPRP") if special else getv(d, "WTSAF2YR")
    d["valid_design"] = (np.isfinite(d["weight_native"]) & (d["weight_native"] > 0)
                         & np.isfinite(getv(d, "SDMVSTRA")) & np.isfinite(getv(d, "SDMVPSU")))
    d["age_eligible"] = (d["age"] >= 30) & (d["age"] <= 79)
    d["clinical_candidate"] = (d["valid_design"] & d["age_eligible"] & d["cvd_negative"]
                               & ~d["pregnant_known"])
    d["statin"] = d["statin"]                     # name-based flag, as collapse_rx() gives it
    d = score_frame(d, coefs)

    # ---- reconcile the statin flag with the Multum class and rescore (code/03_derive_nhanes.R)
    d["statin_initial"] = d["statin"]
    d["statin"] = d["statin_recon"]
    d["bp_rx"] = d["bp_rx"]
    d["diabetes_rx"] = d["diabetes_rx"]
    d = score_frame(d, coefs, rescore=True)
    print(f"{cycle}: {len(d)} rows; {int(d.score_ready.sum())} with complete, in-range inputs")
    return d


def score_frame(d, coefs, rescore=False):
    if rescore:
        d["egfr"] = egfr_ckd_epi(d["scr"].to_numpy(float), d["age"].to_numpy(float), d["sex"].to_numpy(float))
    d["complete_inputs"] = d[PREVENT_INPUTS].notna().all(axis=1)
    d["in_input_range"] = (d["tc"].between(130, 320) & d["hdl"].between(20, 100)
                           & d["sbp"].between(90, 200) & d["egfr"].between(15, 140)
                           & d["bmi"].between(18.5, 39.9))
    d["score_ready"] = d["clinical_candidate"] & d["complete_inputs"] & d["in_input_range"]
    base = pd.DataFrame({
        "age_years": d["age"], "sex": np.where(d["sex"] == 1, "Male", "Female"),
        "total_cholesterol_mg_dl": d["tc"], "hdl_cholesterol_mg_dl": d["hdl"], "sbp": d["sbp"],
        "egfr_ml_min_1_73m2": d["egfr"], "bmi_kg_m2": d["bmi"], "diabetes": d["diabetes"],
        "current_smoking": d["smoking"], "bp_treatment_reported": d["bp_tx"],
        "statin_use": d["statin"],
    })
    rr, ok = cf.predict(base, coefs)
    for k, col in [("total_cvd", "total_cvd10"), ("ascvd", "ascvd10"), ("heart_failure", "heart_failure10")]:
        d[col] = np.where(d["score_ready"], rr[k], np.nan)
    return d


# ------------------------------------------------------------------ the pooled design
def pooled_frame(dictionary, coefs):
    frames = [build_cycle(**c, dictionary=dictionary, coefs=coefs) for c in CYCLES]
    a = pd.concat([f[~f.special] for f in frames], ignore_index=True)
    b = pd.concat([f[f.special] for f in frames], ignore_index=True)
    a["analysis_weight"] = a["WTMEC2YR"] * 2 / 9.2
    b["analysis_weight"] = b["WTMECPRP"] * 3.2 / 9.2
    if len(set(a.SEQN) & set(b.SEQN)):
        raise SystemExit("SEQN overlap between the 2011-2016 cycles and the prepandemic file")
    if len(set(a.SDMVSTRA.dropna()) & set(b.SDMVSTRA.dropna())):
        raise SystemExit("strata overlap between the 2011-2016 cycles and the prepandemic file")
    K = pd.concat([a, b], ignore_index=True)
    K = K[np.isfinite(K["analysis_weight"]) & (K["analysis_weight"] > 0)].copy()
    K["fast_weight"] = np.where(K["special"], K["fast_weight_native"] * 3.2 / 9.2,
                                K["fast_weight_native"] * 2 / 9.2)
    K["borderline"] = K["score_ready"].fillna(False) & (K["ascvd10"] >= .03) & (K["ascvd10"] < .05)
    K["P1"] = K["borderline"]
    K["P2"] = K["borderline"] & (K["statin"] == 0)
    K["stage2"] = ((K["sbp"] >= 140) | (K["dbp"] >= 90)).astype(float)
    K["untreated2"] = ((K["stage2"] == 1) & (K["bp_tx"] == 0)).astype(float)
    K["cvd_thr"] = (K["total_cvd10"] >= .075).astype(float)
    K["hf_thr"] = (K["heart_failure10"] >= .05).astype(float)
    K["any_threshold"] = ((K["cvd_thr"] == 1) | (K["hf_thr"] == 1)).astype(float)
    return K


def design_df(K):
    g = K.dropna(subset=["SDMVSTRA", "SDMVPSU"]).groupby("SDMVSTRA")["SDMVPSU"].nunique()
    return int((g - 1).sum()), int(g.sum()), int(len(g))


def main():
    dictionary = drug_dictionary()
    coefs = cf.load_coefs()
    K = pooled_frame(dictionary, coefs)
    df, npsu, nstr = design_df(K)
    D = K[K.P2]
    w = K["analysis_weight"].to_numpy(float)
    wd = D["analysis_weight"].to_numpy(float)
    unt = D[D.untreated2 == 1]
    rows = [
        ("records in the pooled design", len(K), 42995),
        ("design degrees of freedom", df, 72),
        ("primary sample n (P2)", len(D), 1383),
        ("borderline, all (P1)", int(K.P1.sum()), np.nan),
        ("weighted population, millions", wd.sum() / 1e6, 13.7112),
        ("untreated stage 2 n", len(unt), 255),
        ("untreated stage 2, weighted %", 100 * unt["analysis_weight"].sum() / wd.sum(), 18.19),
        ("untreated stage 2 below both thresholds, weighted %",
         100 * unt.loc[unt.any_threshold == 0, "analysis_weight"].sum() / unt["analysis_weight"].sum(), 92.71),
        ("any threshold, weighted % (P2)", 100 * D["any_threshold"].mul(D["analysis_weight"]).sum() / wd.sum(), 17.0),
    ]
    chk = pd.DataFrame(rows, columns=["item", "rebuild", "release"])
    chk["abs_diff"] = (chk.rebuild - chk.release).abs()
    chk.to_csv(os.path.join(OUT, "reproduction_check.csv"), index=False)
    print()
    print(chk.to_string(index=False))
    print(f"\nstrata {nstr}, PSUs {npsu}")

    # compare the rebuilt frame's own inputs against the release's analytic extract
    ex = pd.read_csv(os.path.join(ROOT, "data/analytic/primary_sample.csv"))
    key = ["seqn", "release"]
    ex = ex.rename(columns={"seqn": "SEQN"})
    ex["cycle"] = ex["release"].replace({"2011-2012": "2011", "2013-2014": "2013",
                                        "2015-2016": "2015", "2017-March 2020": "2017_March2020"})
    j = ex.merge(D[["SEQN", "cycle", "sbp", "dbp", "ascvd10", "age", "tc", "hdl", "egfr", "bmi",
                    "diabetes", "smoking", "bp_tx", "statin", "uacr", "hba1c"]],
                 on=["SEQN", "cycle"], how="outer", indicator=True)
    print("\nextract vs rebuild merge:", j._merge.value_counts().to_dict())
    both = j[j._merge == "both"]
    for a, b in [("systolic_bp_mmhg", "sbp"), ("diastolic_bp_mmhg", "dbp"),
                 ("prevent_ascvd_10y_pct", "ascvd10"), ("age_years", "age"),
                 ("total_cholesterol_mg_dl", "tc"), ("hdl_cholesterol_mg_dl", "hdl"),
                 ("egfr_ml_min_1_73m2", "egfr"), ("bmi_kg_m2", "bmi")]:
        if a in both.columns:
            diff = (both[a] - (100 * both[b] if b == "ascvd10" else both[b])).abs()
            print(f"  max |{a} - rebuild| = {np.nanmax(diff):.3e}")
    for a, b in [("diabetes", "diabetes"), ("current_smoking", "smoking"),
                 ("bp_treatment_reported", "bp_tx"), ("statin_use", "statin")]:
        if a in both.columns:
            n = int((both[a].fillna(-9).astype(float) != both[b].fillna(-9).astype(float)).sum())
            print(f"  {a}: {n} disagreements")

    K.to_csv(os.path.join(OUT, "rebuilt_frame.csv.gz"), index=False, compression="gzip")
    print("\nwrote", os.path.join(OUT, "rebuilt_frame.csv.gz"))


if __name__ == "__main__":
    main()
