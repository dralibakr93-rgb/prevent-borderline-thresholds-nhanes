# What places US adults at borderline PREVENT-ASCVD risk (NHANES)

Analysis code for the paper "What Places US Adults at Borderline PREVENT-ASCVD Risk? Age, Untreated Blood Pressure
and the PREVENT Thresholds".

Paper: *(citation and DOI to be added on acceptance)*

The study describes US adults aged 30 to 79 years with a 10-year PREVENT-ASCVD estimate of 3% to <5%, no reported
cardiovascular disease and no statin use, examined in NHANES 2011 to March 2020 (n=1,383; 13.7 million weighted
adults). It estimates how many of them have untreated blood pressure (BP) in the stage 2 range, which equation
inputs place adults in the band, how hypertension is detected, treated and controlled by age, and whether the
PREVENT-CVD (7.5%) and PREVENT-HF (5%) thresholds identify the same adults. The main estimates are repeated in NHANES
August 2021 to August 2023 (n=364).

## How to run

From the repository root, in a UTF-8 locale:

```
Rscript run_all.R
```

This downloads the raw files, builds the analytic sample, runs every analysis, draws every figure and checks the
headline values against the paper. A full run takes about 20 minutes, of which about 15 are the multiple
imputations; `19_missing_input_imputation.R` keeps its imputations in `data/derived/`, and later runs take about
3 minutes.

Requirements: R 4.6.2 with survey 4.5, mice 3.20.0, dplyr 1.2.1, haven 2.6.1, ggplot2 4.0.5, patchwork 1.3.2,
ragg 1.6.0, svglite 2.3.0, rsvg 2.7.0 and qpdf 1.4.1 (`environment/r_packages.csv`; session record in
`environment/sessionInfo.txt`). `code/00_setup.R` stops with a list of any missing package. Figures use the Arial font.
All estimates except the imputation are deterministic. The imputation uses a fixed seed, but its random draws can
differ slightly between platforms and mice versions.

## Data

All sources are public and used unmodified: the NHANES 2011-2012, 2013-2014 and 2015-2016 cycles and the
2017-March 2020 prepandemic files, and the August 2021-August 2023 release, https://wwwn.cdc.gov/nchs/nhanes/.
`data/reference/raw_file_inventory.csv` lists the 81 raw files with URL, size, SHA-256 and MD5;
`code/01_download_nhanes.R` downloads missing files and checks each one.

`data/analytic/primary_sample.csv` holds the 1,383 adults of the primary sample with design variables, PREVENT inputs,
risks and derived variables; `data/dictionary/primary_sample_dictionary.csv` describes each column. The scripts build
the survey design on all 42,995 examination records and select the primary sample as a domain.
`data/analytic/confirmation_sample_2021_2023.csv` holds the 364 adults of the repeat analysis. The 2021-2023 release has no
drug names, so adults reporting prescribed medicine to lower cholesterol (BPQ101D) take the place of statin users, and the
phlebotomy weight (WTPH2YR) replaces the examination weight.

## PREVENT equations

Base 10-year and 30-year equations and the UACR-enhanced 10-year equations use the coefficients of the preventr
package, version 0.12.0 (`data/reference/preventr_*_coefficients.csv`). `code/99_verify_outputs.R` checks the equations
against 12 fixed profiles from the American Heart Association online calculator
(`data/reference/prevent_check_profiles.csv`). Inputs outside the accepted ranges are not scored.

## Where each result comes from

The scripts write tables to `results/tables/` and figures to `results/figures/` (PNG and TIFF at 600 dpi, and PDF). These
folders are created by the run and are not stored in the repository.

| Paper item | Script in `code/analysis/` or `code/figures/` |
|---|---|
| Study population; Supplementary Figure S1 | `10_sample_flow.R`, `figS1_primary_sample_flow.R` |
| Table 1 | `29_table1.R` |
| Untreated stage 2 BP, awareness and stricter definitions; Supplementary Table S4 A to C | `17_untreated_stage2_profile.R`, `23_untreated_bp_checks.R` |
| Figure 1 | `16_age_groups_thresholds_bp.R`, `23_untreated_bp_checks.R`, `fig1_age_groups.R` |
| What places adults in the band; Figure 2; Supplementary Table S5 A to D | `24_what_places_adults.R`, `fig2_what_places_adults.R` |
| Awareness, treatment, control and access; Figure 3; Supplementary Table S4 D to F | `25_awareness_treatment_care.R`, `fig3_hypertension_care.R` |
| PREVENT thresholds; Figure 4; Supplementary Table S3 | `11_table1_two_groups.R`, `12_thresholds_next_steps.R`, `13_measured_risk_factors.R`, `15_joint_risk_distribution.R`, `fig4_joint_risk.R` |
| Standardized prevalence of untreated stage 2 BP | `14_standardized_bp.R` |
| 30-year risk; Supplementary Table S5 E | `26_thirty_year_risk.R` |
| Missing inputs; Supplementary Figure S2 and Table S2 | `22_missing_inputs.R`, `figS2_missing_inputs.R` |
| Sensitivity analyses; Supplementary Figure S3 | `18_clinical_definition_sensitivity.R` to `21_sensitivity_summary.R`, `figS3_sensitivity_analyses.R` |
| Men and women told of high BP but untreated; Supplementary Table S4 G; 1.51 million adults | `31_told_but_untreated.R` |
| Untreated stage 2 BP by risk category, care gaps, access differences, raised cholesterol; Supplementary Tables S4 H and S5 D | `32_risk_categories_and_gaps.R` |
| Repeat analysis in 2021 to 2023; Supplementary Table S8 | `code/05_derive_2021_2023.R`, `30_confirmation_2021_2023.R` |
| Supplementary Table S6 | `28_pooled_cohort_equations.R` |
| Supplementary Table S7 | `27_race_income_education.R` |
| Graphical abstract | `graphical_abstract.R` |
| Check of the headline values | `code/99_verify_outputs.R` (`results/verification/headline_check.csv`) |

## Survey methods

Weights are the two-year examination weights of 2011-2016 multiplied by 2/9.2 and the 2017-March 2020 weights multiplied
by 3.2/9.2. Proportions have Korn-Graubard 95% confidence intervals and are flagged when they do not meet the NCHS
presentation standards. Missing PREVENT inputs are imputed by chained equations (20 imputations, 20 iterations) and
pooled with Rubin's rules on the logit scale.

## License

MIT; see `LICENSE`. NHANES data are public-use data from the National Center for Health Statistics.
