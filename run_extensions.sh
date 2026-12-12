#!/bin/sh
# Analyses added after the main pipeline: blood-pressure measurement, systolic BP 120 and 130 mmHg
# recalculations, equity, pooled cohort equations, 30-year risk, hypertension care and the
# age-equivalent analysis. Run from the repository root after run_all.R.
set -e
python3 code/analysis/25_rebuild_frame.py
python3 code/analysis/26_measurement_full_frame.py
python3 code/analysis/23_counterfactual_sbp_120_130.py
python3 code/analysis/27_equity.py
python3 code/analysis/28_pce_migration.py
python3 code/analysis/29_trend.py
for f in code/extensions/4*.R; do Rscript "$f"; done
