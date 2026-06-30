#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

VENV_DIR="${VENV_DIR:-.venv}"
CMATCH_NSWEEPS="${CMATCH_NSWEEPS:-4}" \
  "$VENV_DIR/bin/python" rv/run_51peg_cmatch_8x50.py
