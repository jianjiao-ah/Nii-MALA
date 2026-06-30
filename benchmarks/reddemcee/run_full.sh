#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

VENV_DIR="${VENV_DIR:-.venv}"
"$VENV_DIR/bin/python" rv/run_51peg_cmatch_8x50.py
