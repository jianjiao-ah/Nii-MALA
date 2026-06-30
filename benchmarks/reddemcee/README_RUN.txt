51Peg reddemcee complete package

Run command from this folder:

    python3 rv/run_51peg_cmatch_8x50.py

Files included:

- rv/run_51peg_cmatch_8x50.py    plotting disabled in this copy
- rv/51peg_lick.vels              input RV data, same folder as script
- src/astroemperor/                 local AstroEmperor source and support files
- requirements.txt                  original Python dependency pins
- requirements_linux.txt            Linux dependency pins
- pyproject.toml and LICENSE         package metadata

Python itself should be installed according to the official Python documentation or the documentation for your Linux distribution. Reference environment: Linux x86_64 with Python 3.12. The commands below install only the project dependencies.

Recommended local offline install:

1. On a computer with internet, same OS and same Python version:

    python3 prepare_wheels.py --only-binary

   If this fails because a package has no binary wheel, use:

    python3 prepare_wheels.py

2. Copy this folder to the new computer. Include `wheels/` only if you intentionally prepared an offline wheel bundle.

3. On the new computer, install locally without internet.
   reddemcee and fast_kepler install from local vendor sources after the Python dependencies:

    python3 install.py --offline

Online install is still possible with:

    python3 install.py

Using helper scripts:

    ./install.sh
    ./run_short_test.sh
    ./run_full.sh

Without helper scripts, using a local virtual environment:

    python3 -m venv .venv
    .venv/bin/python -m pip install --upgrade pip setuptools wheel
    .venv/bin/python -m pip install -r requirements_linux.txt
    .venv/bin/python -m pip install --no-deps --no-build-isolation vendor/fast_kepler-0.5.1
    .venv/bin/python -m pip install --no-deps --no-build-isolation vendor/reddemcee-main

Without helper scripts, using an existing Python environment:

    python3 -m pip install --upgrade pip setuptools wheel
    python3 -m pip install -r requirements_linux.txt
    python3 -m pip install --no-deps --no-build-isolation vendor/fast_kepler-0.5.1
    python3 -m pip install --no-deps --no-build-isolation vendor/reddemcee-main

Short smoke run without run_short_test.sh:

    CMATCH_NSWEEPS=4 python3 rv/run_51peg_cmatch_8x50.py

    # If using .venv:
    CMATCH_NSWEEPS=4 .venv/bin/python rv/run_51peg_cmatch_8x50.py

Full run without run_full.sh:

    CMATCH_NSWEEPS=40000 python3 rv/run_51peg_cmatch_8x50.py

    # If using .venv:
    CMATCH_NSWEEPS=40000 .venv/bin/python rv/run_51peg_cmatch_8x50.py

This clean package intentionally excludes datalogs, HDF5 outputs, PNG figures, temp scripts, notebooks, and __pycache__.

Note: fast-kepler is a compiled extension. If installation fails on a fresh Linux machine, install Python build tools first, for example: sudo apt install build-essential python3-dev.
