# Why US adults are at borderline PREVENT-ASCVD risk (NHANES)

Analysis code for the paper "Why US Adults Are at Borderline PREVENT-ASCVD Risk: Age, Untreated Blood
Pressure, and the PREVENT Thresholds".

Paper: *(citation and DOI to be added on acceptance)*

The study describes US adults aged 30-79 years with borderline 10-year PREVENT-ASCVD risk (3% to <5%), no
reported cardiovascular disease and no statin use, examined in NHANES 2011-March 2020 (n=1,383; 13.7 million
weighted adults). It asks why adults are in this band and what this means for their measured blood
pressure: how often untreated BP in the stage 2 range sits below the PREVENT-CVD (>=7.5%) and PREVENT-HF
(>=5%) thresholds, which inputs place adults in the band, how a systolic BP of 120 mmHg would change their
estimate, how hypertension is detected, treated and controlled across age groups, and whether 30-year
risk keeps the statin question open for adults aged 30-59 years.

`run_all.R` produces the tables and figures of the main pipeline from the raw public files, and the
analytic extract of the 1,383 adults with its data dictionary. `run_extensions.sh` then runs the analyses
added in revision (see "Analyses added in revision").

## Data sources

All sources are public and are used unmodified: the NHANES 2011-2012, 2013-2014 and 2015-2016 cycles and the
2017-March 2020 prepandemic public-use files (demographics, examination, questionnaire, laboratory and
prescription medication files) and the prescription drug dictionary, https://wwwn.cdc.gov/nchs/nhanes/.

`data/reference/raw_file_inventory.csv` lists the 71 raw `.xpt` files with source URL, size, SHA-256 and
MD5. `code/01_download_nhanes.R` downloads any file missing from `data/raw/nhanes/` and checks every file
against its MD5 checksum. In the submission package the 71 raw files are included, unmodified, in
`data/raw/nhanes/`; they are not tracked in Git.

## Analytic extract

`data/analytic/primary_sample.csv` holds the 1,383 adults of the primary sample with the survey design
variables (pseudo-strata, pseudo-PSUs, released and pooled weights), the PREVENT inputs, the other measured
risk factors, awareness of high BP (`told_high_bp`, from BPQ020), the three PREVENT risks and the derived
threshold, BP and next-step variables.
`data/dictionary/primary_sample_dictionary.csv` gives, for each column, its label, units or coding, and the
source NHANES files and variables. The scripts build the survey design on all 42,995 examination records of
2011-March 2020 and select the primary sample as a domain (`data/analytic/primary_2011_2020.rds`, written by
`run_all.R`). A design built on the extract alone (strata `sdmvstra`, PSUs `sdmvpsu`, weight
`analysis_weight`, nested PSUs, 72 design degrees of freedom) reproduced the printed estimates and 95% CIs of
the CVD threshold, the HF threshold, either threshold, at least one next step and untreated stage 2 BP.

## PREVENT equations

- Base 10-year and 30-year equations and the UACR-enhanced 10-year equations use the coefficient tables of
  the preventr R package, version 0.12.0 (`base_10yr`, `base_30yr` and `uacr_10yr`), stored as
  `data/reference/preventr_*_coefficients.csv`. `code/helpers/export_preventr_coefficients.R` (not run by
  `run_all.R`) installs preventr 0.12.0 from the CRAN archive into a temporary library and confirms that
  the stored files are identical.
- `data/reference/prevent_check_profiles.csv` holds predicted risks for 12 fixed profiles (base 10-year,
  base 30-year and UACR-enhanced 10-year equations; all outcomes) computed with the arithmetic of the AHA
  PREVENT online calculator (web application version 1.28.2). `code/03_derive_nhanes.R` and
  `code/99_verify_outputs.R` stop if the equations here differ from these risks (maximum difference in the
  last run, 6.7e-16).
- Inputs outside the accepted PREVENT ranges (total cholesterol 130-320 mg/dL, HDL cholesterol 20-100 mg/dL,
  systolic BP 90-200 mmHg, eGFR 15-140 mL/min/1.73 m2, BMI 18.5-39.9 kg/m2) are not scored.
- eGFR uses the race-free CKD-EPI 2021 creatinine equation with serum creatinine as released. The
  2017-March 2020 file is rescored with creatinine bridged to the earlier analyzer (NCHS backward Deming
  equation, 1.051 x Cobas - 0.06945) as a sensitivity analysis (scenario s08, Supplementary Figure S3).

## Requirements

R 4.6.0 under a UTF-8 locale. `environment/r_packages.csv` lists the packages the retained scripts load,
with versions: survey 4.5, dplyr 1.2.1, haven 2.5.5, mice 3.19.0, ggplot2 4.0.3, patchwork 1.3.2,
ragg 1.5.2, svglite 2.2.2, rsvg 2.7.0 and qpdf 1.4.1 (qpdf writes the figure PDFs without producer or
creation-date properties). survival 3.8-6 and Matrix 1.7-5 are attached only because survey depends on
them; no retained script calls them. quantreg is no longer used. The full session record of the last run
is in `environment/sessionInfo.txt`. `code/00_setup.R` stops with a list of any missing packages. Figures
use the Arial font.

A complete run of `run_all.R` from the raw files to the verification step took 16 minutes on an 8-core laptop, of
which 15 minutes were the 20 imputations of `19_missing_input_imputation.R`. That script saves its
completed imputations in `data/derived/`; later runs reuse them (and `21_sensitivity_summary.R` reads
them), and a complete run from the raw files then took 1.4 minutes.

## Layout

```
run_all.R                      runs the whole pipeline in order
code/00_setup.R                packages, relative paths, thresholds, survey design, shared helpers
code/01_download_nhanes.R      downloads missing raw files from CDC and checks them
code/02_read_nhanes.R          reads the raw files into data/derived/nhanes_raw.rds
code/03_derive_nhanes.R        PREVENT inputs, eligibility, weights, medications, risks
code/03_derive_samples.R       primary frame with the primary sample as a domain (data/analytic/*.rds)
code/04_export_primary_sample.R  analytic extract and data dictionary
code/analysis/                 one analysis per script (10-22), each writing results/tables/*.csv
code/figures/                  one script per figure, writing results/figures/*.png|tiff|pdf
code/helpers/                  PREVENT equations, NHANES inputs, survey estimation, imputation, figure style
code/99_verify_outputs.R       recomputes 23 headline values and checks them against the paper
data/reference/                coefficients, check profiles, raw-file inventory, headline values
data/raw/                      raw NHANES files (included in the submission package; not in Git)
data/analytic/                 primary_sample.csv (in Git); *.rds frames written by the pipeline (not in Git)
data/dictionary/               primary_sample_dictionary.csv
data/derived/                  intermediate files written by the pipeline (not in Git)
results/tables/                result CSVs
results/figures/               figures (PNG and TIFF at 600 dpi with LZW compression; PDF)
results/verification/          headline_check.csv and reproduction_check.csv
run_extensions.sh              runs the analyses added in revision, after run_all.R
code/analysis/23-29_*.py       measurement, systolic BP 120/130 recalculations, equity, pooled cohort equations, trend
code/extensions/40-43_*.R      30-year risk, hypertension care and access, inputs at reference, age equivalent
results/counterfactual/        systolic BP recalculations and threshold sensitivities
results/measurement/           BP measurement analyses on the full 42,995-record design
results/extensions/            equity, pooled cohort equations and trend
results/thirty_year_care/      30-year risk, hypertension care and access, age equivalent, reproduction checks
environment/                   sessionInfo.txt, r_packages.csv and requirements-python.txt
```

## Analyses added in revision

These analyses answer the revised question of the paper. Run them from the repository root after
`run_all.R`, with `sh run_extensions.sh`, or one by one in this order:

1. `python3 code/analysis/25_rebuild_frame.py` rebuilds the pooled 42,995-record frame from the raw files
   and checks it against the analytic extract (`results/measurement/reproduction_check.csv`).
2. `python3 code/analysis/26_measurement_full_frame.py`: repeated readings and BP measurement
   (Supplementary Table S4).
3. `python3 code/analysis/23_counterfactual_sbp_120_130.py`: PREVENT-ASCVD recalculated with systolic BP
   at 120 and 130 mmHg and the threshold sensitivities (Results; Supplementary Table S5). It first
   reproduces the published estimates and stops if they differ.
4. `python3 code/analysis/27_equity.py`: untreated stage 2 BP by race and ethnicity, family income and
   education, crude and age standardized (Supplementary Table S7).
5. `python3 code/analysis/28_pce_migration.py`: the PREVENT band and the pooled cohort equations
   (Supplementary Table S6).
6. `python3 code/analysis/29_trend.py`: estimates by survey period.
7. `Rscript code/extensions/40_checks_and_frame.R`: reproduction checks and the extended frame with
   health insurance, usual source of care, fasting glucose and hsCRP (writes `data/derived/`).
8. `Rscript code/extensions/41_new_analyses.R`: 30-year PREVENT-ASCVD, awareness, treatment and control
   of hypertension with access to care, and the risk-enhancer comparison (Supplementary Tables S4 and S5).
9. `Rscript code/extensions/42_leavers_30yr.R`: 30-year risk among adults aged 30-59 years moved below 3%
   by a systolic BP of 120 mmHg.
10. `Rscript code/extensions/43_age_equivalent.R`: the age-equivalent difference for untreated stage 2 BP.

The Python scripts need Python 3.13 with the packages in `environment/requirements-python.txt` (pandas
3.0.5, NumPy 2.5.3, SciPy 1.18.1). They implement the same survey estimation as
`code/helpers/survey_helpers.R` (nested PSUs within strata, lonely PSUs adjusted, Korn-Graubard 95% CIs
with design degrees of freedom). The R scripts 40-43 were last run with R 4.3.3 and survey 4.2.1; they use
the frozen coefficient tables in `data/reference/`. Steps 1 and 7 need the 71 raw files.

## Survey design and models

All estimates use the NHANES strata, primary sampling units and examination weights: 2011-2016 two-year
weights x 2/9.2 and 2017-March 2020 prepandemic weights x 3.2/9.2. The survey design is built on every
record with a positive weight before the primary sample is selected as a domain. Proportions have
Korn-Graubard 95% CIs and are flagged when they do not meet the NCHS data presentation standards. The
fasting LDL-C analyses use the fasting subsample weights, pooled the same way. Age- and sex-standardized
prevalences use survey-weighted logistic predictive margins with 140-replicate jackknife CIs. Missing PREVENT
inputs are imputed by chained equations with predictive mean matching and primary sampling units as fixed
effects (`code/helpers/imputation.R`; 20 imputations, 20 iterations, seed 20261017), pooled with Rubin's
rules on the logit scale. Means are survey-weighted; the mean systolic and diastolic BP of adults with
untreated stage 2 BP have t intervals on the design degrees of freedom.

## Sensitivity analyses (Supplementary Figure S3)

`code/analysis/21_sensitivity_summary.R` re-estimates the three study measures (either threshold; untreated
stage 2 BP; share of untreated stage 2 BP below both thresholds) in 12 scenarios. Untreated stage 2 BP is no
reported BP treatment and measured BP >=140/90 mmHg; thresholds are PREVENT-CVD >=7.5% or PREVENT-HF >=5%.

| ID | Scenario | Definition as coded |
|---|---|---|
| s01 | Primary analysis | Primary sample (n=1,383) |
| s02 | Multiple imputation of missing inputs | The 20 completed datasets of `19_missing_input_imputation.R`; eGFR, the three risks, borderline and no-statin status, BP category and thresholds recomputed in each; Rubin's rules on the logit scale |
| s03 | Excluding reported diabetes at ages 40-75 years | Primary sample without reported diabetes at ages 40-75 |
| s04 | Diabetes defined by report or HbA1c >=6.5% | Diabetes input broadened and the three risks recalculated; adults without reported diabetes need a measured HbA1c |
| s05 | Fasting LDL-C 70-189 mg/dL | Primary sample with LDL-C 70 to <190 mg/dL; design on the fasting subsample with fasting weights pooled like the examination weights |
| s06 | Statin users included | All borderline adults, statin users included |
| s07 | UACR-enhanced equations | Primary sample with UACR 0.1-25,000 mg/g; thresholds from the UACR-enhanced PREVENT-CVD and PREVENT-HF; borderline status from the base equation |
| s08 | Bridged creatinine in the 2017-March 2020 file | Creatinine of that file converted to the earlier analyzer; eGFR, the three base risks, borderline status and thresholds re-derived; adults not using statins |
| s09 | Untreated status confirmed by the medication inventory | Untreated requires no reported BP treatment and no BP drug in the 30-day prescription inventory; thresholds unchanged |
| s10 | 2011-2016 cycles (auscultatory BP) | Primary sample, 2011-2016 |
| s11 | 2017-March 2020 (oscillometric BP) | Primary sample, 2017-March 2020 |
| s12 | BMI >=40 kg/m2 included | Adds candidates excluded only because BMI was above 39.9 kg/m2; PREVENT-ASCVD and PREVENT-CVD as usual (BMI is not an input), PREVENT-HF with BMI capped at 39.9; same borderline, no-statin selection |

## Where each result comes from

Scripts are in `code/analysis/` and `code/figures/`; outputs are in `results/tables/` and `results/figures/`.

| Paper item | Script | Output |
|---|---|---|
| Results, study population | `10_sample_flow.R`, `11_table1_two_groups.R`, `22_missing_inputs.R` | `sample_flow.csv`, `exclusions.csv`, `population_totals.csv`, `threshold_state_shares.csv`, `missing_inputs_by_variable.csv` |
| Table 1, characteristics: all adults, below both thresholds, met either threshold | `11_table1_two_groups.R` | `table1_two_groups.csv` |
| Table 2, measured risk factors | `13_measured_risk_factors.R` | `table2_bp_review_categories.csv` (with weighted counts in millions), `table2_risk_factors.csv` |
| Figure 1, thresholds and next steps in care | `12_thresholds_next_steps.R`, `18_clinical_definition_sensitivity.R`, `fig1_thresholds_next_steps.R` | `thresholds_next_steps.csv`, `clinical_definition_sensitivity.csv`, `Figure_1` |
| Figure 2, joint distribution of PREVENT-CVD and PREVENT-HF risk | `15_joint_risk_distribution.R`, `fig2_joint_risk_distribution.R` | `joint_risk_cells.csv`, `joint_risk_groups.csv`, `Figure_2` |
| Figure 3, thresholds and untreated stage 2 BP by age group | `16_age_groups_thresholds_bp.R`, `fig3_age_groups.R` | `age_groups_thresholds_bp.csv`, `Figure_3` |
| Figure 4, BP categories by PREVENT-CVD threshold | `13_measured_risk_factors.R`, `fig4_bp_categories.R` | `bp_categories_by_cvd_threshold.csv`, `Figure_4` |
| Results, untreated stage 2 BP: awareness and BP level | `17_untreated_stage2_profile.R` | `untreated_stage2_profile.csv` |
| Results, untreated stage 1 BP and the CVD threshold; statin users | `12_thresholds_next_steps.R` | `stage1_cvd_threshold.csv`, `statin_user_sensitivity.csv` |
| Results, age- and sex-standardized BP prevalence | `14_standardized_bp.R` | `standardized_bp_prevalence.csv` |
| Results, UACR-enhanced equations | `20_uacr_enhanced_equations.R` | `uacr_reclassification.csv`, `uacr_availability.csv` |
| Supplementary Table S1, definitions (no estimates) | definitions as coded in `03_derive_nhanes.R`, `helpers/primary_sample.R` and `21_sensitivity_summary.R` | none |
| Supplementary Figure S1, selection of the primary sample | `10_sample_flow.R`, `figS1_primary_sample_flow.R` | `sample_flow.csv`, `exclusions.csv`, `population_totals.csv`, `Figure_S1` |
| Supplementary Figure S2, missing and out-of-range PREVENT inputs | `22_missing_inputs.R`, `figS2_missing_inputs.R` | `missing_inputs_by_variable.csv`, `missing_inputs_patterns.csv`, `Figure_S2` |
| Supplementary Figure S3, sensitivity analyses | `21_sensitivity_summary.R` (uses the imputations of `19_missing_input_imputation.R`), `figS3_sensitivity_analyses.R` | `sensitivity_summary.csv`, `Figure_S3` |
| Supplementary Table S2, imputation model | `19_missing_input_imputation.R`, `22_missing_inputs.R` | `imputation_model.csv`, `missing_input_imputation_diagnostics.csv`, `missing_input_complete_case_vs_imputation.csv` |
| Supplementary Table S3, clinical candidates by input status | `22_missing_inputs.R` | `candidates_by_input_status.csv` |
| Methods, survey design, fasting subsample and imputation | `10_sample_flow.R`, `18_clinical_definition_sensitivity.R`, `19_missing_input_imputation.R` | `survey_designs.csv`, `fasting_subsample.csv`, `missing_input_*.csv` |
| Supplementary Data, analytic extract | `04_export_primary_sample.R` | `data/analytic/primary_sample.csv`, `data/dictionary/primary_sample_dictionary.csv` |

Each figure script also writes `results/figures/Figure_*_values.csv` with the plotted values.

## Verification

`code/99_verify_outputs.R` recomputes 23 headline values from `results/tables/`, rounds them to the reported
precision and compares them with `data/reference/headline_values.csv` (values reported in the paper). It
also checks the PREVENT equations against the fixed profiles, that every figure exists and that the
primary-analysis rows of `sensitivity_summary.csv` equal the primary estimates, and stops on any difference.
`results/verification/reproduction_check.csv` records a fuller comparison made for this release:

- A. Every retained result table and figure-value file against the previous run of this repository
  (maximum absolute difference 0, text identical); Figures 2 and S1 byte-identical.
- B. Checks of the previous release whose source files are retained unchanged (manuscript text of
  19 November 2026, Tables 1 and 2, supplementary cells, figure values, earlier verified tables), carried
  with their result. In that release a supplementary cell matched when all its printed numbers occurred,
  in the printed order, in one row of a candidate regenerated table; this confirms that the numbers were
  regenerated together but does not map each cell to a named row and column.
- C. Checks of the previous release whose source file was replaced, re-evaluated against the new file
  (Table 1 columns for all adults and adults below both thresholds; the text values for adults who met
  either threshold; the medication-inventory share).
- D. The new result files against values already reported and against the retained tables (for example,
  scenario s01 equals the primary estimates at full precision).
- E. Plotted values of Figure 3 and of the sensitivity figure (Supplementary Figure S3) against their tables; TIFF resolution,
  compression and width; PDF properties.
- F. The headline values of `code/99_verify_outputs.R`.
- G. The missing-input outputs of `22_missing_inputs.R` against `exclusions.csv`, `sample_flow.csv` and the
  imputation diagnostics.
- R. Checks of the previous release whose output is no longer produced, listed with the reason and no
  match value.

## License

MIT; see `LICENSE`. NHANES data are public-use data from the National Center for Health Statistics.
