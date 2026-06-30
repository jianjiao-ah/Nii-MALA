#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

RV8_THREADS="${RV8_THREADS:-8}" \
RV8_OUT="${RV8_OUT:-ptemcee_rv8_output}" \
  .venv/bin/python run_ptemcee_rv8.py

echo
echo "Full run output directory: ${RV8_OUT:-ptemcee_rv8_output}"
