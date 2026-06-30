# 51 Peg RV8 ptemcee Linux package

This package contains the files needed to run `run_ptemcee_rv8.py` on a new Linux machine.

## Contents

- `run_ptemcee_rv8.py`: main sampler script
- `rv8_model.py`: custom 8-parameter RV likelihood and prior
- `51peg_lick.vels`: input RV data
- `requirements.txt`: Python dependencies
- `install.sh`: creates `.venv` and installs dependencies
- `run_short_test.sh`: quick dependency/runtime test
- `run_full.sh`: full run using the script defaults
- `export_c_like_chains.py`: optional HDF5-to-chain export
- `check_rv8_model.py`, `audit_rv8_setup.py`: optional checks

## Install on Linux

```bash
cd benchmarks/ptemcee
./install.sh
```

Requirements:

- Python 3.10 or newer with `pip`.
- Python itself should be installed according to the official Python documentation or the documentation for your Linux distribution.
- The helper installer uses `venv` to create a local `.venv`. A virtual environment is recommended for reproducibility, but it is not required if you use an existing Python environment and install the dependencies manually.

Reference environment: Linux x86_64 with Python 3.12.

`install.sh` uses normal online `pip install` by default. If you create a local `wheelhouse/` for offline use, the script will try it first and then fall back to online installation.

### Using helper scripts

```bash
cd benchmarks/ptemcee
./install.sh
./run_short_test.sh
./run_full.sh
```

### Without helper scripts

A virtual environment is recommended for dependency isolation, but it is not required. If you are using an existing Python environment, use `python3` instead of `.venv/bin/python` in the commands below.

With a local virtual environment:

```bash
cd benchmarks/ptemcee
python3 -m venv .venv
.venv/bin/python -m pip install --upgrade pip wheel setuptools
.venv/bin/python -m pip install -r requirements.txt
```

With an existing Python environment:

```bash
cd benchmarks/ptemcee
python3 -m pip install --upgrade pip wheel setuptools
python3 -m pip install -r requirements.txt
```

Short smoke run without `run_short_test.sh`:

```bash
RV8_NSTEPS=100 RV8_THREADS=1 RV8_OUT=ptemcee_rv8_output_short_test \
  python3 run_ptemcee_rv8.py

# If using .venv:
RV8_NSTEPS=100 RV8_THREADS=1 RV8_OUT=ptemcee_rv8_output_short_test \
  .venv/bin/python run_ptemcee_rv8.py
```

Full run without `run_full.sh`:

```bash
RV8_NTEMPS=8 RV8_NWALKERS=50 RV8_NSTEPS=40000 RV8_THREADS=8 \
  RV8_SEED=20 RV8_SAVE_STRIDE=5 RV8_OUT=ptemcee_rv8_output \
  python3 run_ptemcee_rv8.py

# If using .venv:
RV8_NTEMPS=8 RV8_NWALKERS=50 RV8_NSTEPS=40000 RV8_THREADS=8 \
  RV8_SEED=20 RV8_SAVE_STRIDE=5 RV8_OUT=ptemcee_rv8_output \
  .venv/bin/python run_ptemcee_rv8.py
```

If `python3-venv` is missing on Ubuntu/Debian, install it with the system package manager:

```bash
sudo apt update
sudo apt install python3-venv
./install.sh
```

## Test

```bash
./run_short_test.sh
```

By default this runs 100 steps, 1 thread, and writes to `ptemcee_rv8_output_short_test/`.

## Full run

```bash
./run_full.sh
```

The full run uses the defaults in `run_ptemcee_rv8.py`:

```text
RV8_NTEMPS=8
RV8_NWALKERS=50
RV8_NSTEPS=40000
RV8_THREADS=8
RV8_SEED=20
RV8_SAVE_STRIDE=5
```

You can override them at runtime, for example:

```bash
RV8_NSTEPS=1000 RV8_THREADS=4 ./run_full.sh
```

The main HDF5 output is:

```text
ptemcee_rv8_output/ptemcee_rv8_chain.h5
```

Optional C-like chain export:

```bash
python3 export_c_like_chains.py

# If using .venv:
.venv/bin/python export_c_like_chains.py
```

