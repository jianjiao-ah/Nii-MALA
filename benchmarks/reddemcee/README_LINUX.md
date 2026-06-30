# 51 Peg AstroEmperor/reddemcee Linux package

This package is prepared for running `rv/run_51peg_cmatch_8x50.py` on a Linux machine.

## Contents

- `rv/run_51peg_cmatch_8x50.py`: main 51 Peg reddemcee run script
- `rv/51peg_lick.vels`: input RV data
- `src/astroemperor/`: local AstroEmperor source used by the run script
- `vendor/reddemcee-main/`: local reddemcee source
- `vendor/fast_kepler-0.5.1/`: local fast_kepler source/extension
- `requirements_linux.txt`: Linux runtime dependencies; excludes unavailable legacy `kepler-py`
- `install.sh`: creates `.venv`, installs dependencies, then installs local vendor packages
- `run_short_test.sh`: quick runtime test with `CMATCH_NSWEEPS=4`
- `run_full.sh`: full run using the script default `CMATCH_NSWEEPS=40000`

## Install on Linux

```bash
cd benchmarks/reddemcee
./install.sh
```

Requirements:

- Python 3.10 or newer with `pip`.
- Python itself should be installed according to the official Python documentation or the documentation for your Linux distribution.
- A C/C++ build toolchain and Python development headers may be required because `fast_kepler` is a compiled extension.
- The helper installer uses `venv` to create a local `.venv`. A virtual environment is recommended for reproducibility, but it is not required if you use an existing Python environment and install the dependencies manually.

Reference environment: Linux x86_64 with Python 3.12.

On Ubuntu/Debian, the following packages provide `venv` and the build tools commonly needed for compiled Python extensions:

```bash
sudo apt update
sudo apt install python3-venv build-essential python3-dev
./install.sh
```

`install.sh` uses normal online `pip install` by default. If you create a local `wheels/` folder for offline use, the script will try it first and then fall back to online installation.

### Using helper scripts

```bash
cd benchmarks/reddemcee
./install.sh
./run_short_test.sh
./run_full.sh
```

### Without helper scripts

A virtual environment is recommended for dependency isolation, but it is not required. If you are using an existing Python environment, use `python3` instead of `.venv/bin/python` in the commands below.

With a local virtual environment:

```bash
cd benchmarks/reddemcee
python3 -m venv .venv
.venv/bin/python -m pip install --upgrade pip setuptools wheel
.venv/bin/python -m pip install -r requirements_linux.txt
.venv/bin/python -m pip install --no-deps --no-build-isolation vendor/fast_kepler-0.5.1
.venv/bin/python -m pip install --no-deps --no-build-isolation vendor/reddemcee-main
```

With an existing Python environment:

```bash
cd benchmarks/reddemcee
python3 -m pip install --upgrade pip setuptools wheel
python3 -m pip install -r requirements_linux.txt
python3 -m pip install --no-deps --no-build-isolation vendor/fast_kepler-0.5.1
python3 -m pip install --no-deps --no-build-isolation vendor/reddemcee-main
```

Short smoke run without `run_short_test.sh`:

```bash
CMATCH_NSWEEPS=4 python3 rv/run_51peg_cmatch_8x50.py

# If using .venv:
CMATCH_NSWEEPS=4 .venv/bin/python rv/run_51peg_cmatch_8x50.py
```

Full run without `run_full.sh`:

```bash
CMATCH_NSWEEPS=40000 python3 rv/run_51peg_cmatch_8x50.py

# If using .venv:
CMATCH_NSWEEPS=40000 .venv/bin/python rv/run_51peg_cmatch_8x50.py
```

## Test

```bash
./run_short_test.sh
```

This runs only 4 sweeps by default. You can override it:

```bash
CMATCH_NSWEEPS=10 ./run_short_test.sh
```

## Full run

```bash
./run_full.sh
```

The full run uses the default inside `rv/run_51peg_cmatch_8x50.py`:

```text
NTEMPS=8
NWALKERS=50
CMATCH_NSWEEPS=40000
NSTEPS=1
```

You can override sweeps at runtime:

```bash
CMATCH_NSWEEPS=1000 ./run_full.sh
```
