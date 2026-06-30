#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

RV8_NSTEPS="${RV8_NSTEPS:-100}" \
RV8_THREADS="${RV8_THREADS:-1}" \
RV8_OUT="${RV8_OUT:-ptemcee_rv8_output_short_test}" \
  .venv/bin/python run_ptemcee_rv8.py

echo
echo "Short test output directory: ${RV8_OUT:-ptemcee_rv8_output_short_test}"
