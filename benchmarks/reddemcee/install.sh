#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

PYTHON_BIN="${PYTHON_BIN:-python3}"
VENV_DIR="${VENV_DIR:-.venv}"
REQ="${REQ:-requirements_linux.txt}"

if ! command -v "$PYTHON_BIN" >/dev/null 2>&1; then
  echo "Cannot find $PYTHON_BIN. Install Python 3 first, or set PYTHON_BIN=/path/to/python3."
  exit 1
fi

"$PYTHON_BIN" - <<'PY'
import sys
if sys.version_info < (3, 10):
    raise SystemExit("Python >= 3.10 is required. Current: " + sys.version.split()[0])
print("Using Python", sys.version.split()[0])
PY

"$PYTHON_BIN" -m venv "$VENV_DIR"

if [ -d wheels ] && ls wheels/*.whl >/dev/null 2>&1; then
  echo "Trying offline install from wheels/ ..."
  if "$VENV_DIR/bin/python" -m pip install --no-index --find-links wheels -r "$REQ"; then
    echo
    echo "Offline dependency install from wheels/ succeeded."
  else
    echo
    echo "Offline dependency install failed, falling back to online pip install ..."
    "$VENV_DIR/bin/python" -m pip install --upgrade pip setuptools wheel
    "$VENV_DIR/bin/python" -m pip install -r "$REQ"
  fi
else
  "$VENV_DIR/bin/python" -m pip install --upgrade pip setuptools wheel
  "$VENV_DIR/bin/python" -m pip install -r "$REQ"
fi

"$VENV_DIR/bin/python" -m pip install --no-deps --no-build-isolation vendor/fast_kepler-0.5.1
"$VENV_DIR/bin/python" -m pip install --no-deps --no-build-isolation vendor/reddemcee-main

echo
echo "Install finished."
echo "Run a quick test with: ./run_short_test.sh"
echo "Run the full job with:  ./run_full.sh"
