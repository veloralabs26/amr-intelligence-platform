#!/usr/bin/env bash
# Full reproducible pipeline: data -> coverage tables -> model -> app
set -e
echo "[1/5] generating calibrated synthetic cohort"
Rscript generate_cohort.R "${1:-6000}" data | tail -22
echo; echo "[2/5] antibiogram + WISCA coverage tables"
Rscript wisca_tables.R > /dev/null 2>&1 && echo "  ok"
echo "[3/5] training model (facility-level holdout)"
python3 build_model.py | tail -12
echo; echo "[4/5] assembling payloads"
python3 make_payloads.py
echo "[5/5] building single-file app"
python3 bundle_app.py
