# Nii-MALA

Nii-MALA is an MPI-based implementation of the Metropolis-adjusted Langevin algorithm (MALA) for parallel numerical sampling. The core implementation is kept in `src/`; the accompanying test cases and benchmark samplers are included only to support verification, reproduction, and comparison.

- `src/`: original Nii-MALA implementation using ADOL-C automatic differentiation.
- `test/mala-Enzyme/`: current test cases using Enzyme-generated gradients instead of manually written derivatives.
- `test/mala-adolc/`: matching ADOL-C baselines for comparison.
- `benchmarks/`: external or reference comparison programs used for benchmark runs.

The repository provides Enzyme and ADOL-C implementations for representative sampling problems, together with comparison programs and lightweight analysis scripts.

## Directory Layout

```text
.
├── src/
├── test/
│   ├── mala-Enzyme/
│   │   ├── bimodal_targets_2d/
│   │   ├── gaussian_15d/
│   │   ├── gaussian_30_d/
│   │   └── rv_8d/
│   └── mala-adolc/
│       ├── bimodal_targets_2d/
│       ├── gaussian_15d/
│       ├── gaussian_30d/
│       └── rv_8d/
├── benchmarks/
│   ├── Nii-C/
│   ├── ptemcee/
│   └── reddemcee/
├── LICENSE
└── README.md
```

The benchmark directories are provided for comparison with other samplers and are not required to build or run the core Nii-MALA code. Local auxiliary material such as `others/` is ignored by git and should only be uploaded separately if needed. Large benchmark dependencies and generated outputs are also ignored.

## Model Directory Contents

Each model directory is self-contained and usually includes:

- `main.c`: program entry point.
- `mpi_init.c`, `mpi_batch.c`, `mpi_stack.c`, `mpi_flow.c`: MPI sampling workflow.
- `user_logll_grad.c` or `user_logll_grad.cpp`: target log-likelihood and gradient code.
- `user_prior.c`: prior ranges and prior evaluation.
- `input.ini`: runtime configuration.
- `Makefile`: local build file.
- `mjob.sh`: example MPI run script.
- `corner_plt.py`: post-processing and plotting script.
- Model data files such as `xy.dat` or `51peg_lick.vels` when required.

## Included Examples

The test suite includes Enzyme and ADOL-C versions of:

- `bimodal_targets_2d`: two-dimensional bimodal target distribution.
- `gaussian_15d`: 15-dimensional Gaussian target distribution.
- `gaussian_30_d` / `gaussian_30d`: 30-dimensional Gaussian target distribution.
- `rv_8d`: 8-parameter radial-velocity model using `51peg_lick.vels`.

The benchmark folders include scripts for chain conversion, ESS reporting, and corner plots.

## Dependencies

All implementations require:

- an MPI C compiler such as `mpicc`;
- an MPI C++ compiler such as `mpic++`;
- OpenMPI or another compatible MPI implementation;
- a C/C++ build toolchain and GNU Make;
- the standard C math library.

The ADOL-C baseline additionally requires:

- ADOL-C development headers and libraries;

The Enzyme implementation additionally requires mutually compatible LLVM, Clang, `opt`, and Enzyme LLVM pass-plugin builds. This repository is configured and tested with LLVM 19 and Enzyme v0.0.289. See [ENZYME.md](ENZYME.md) for installation, verification, and project-specific usage.

On Ubuntu or Debian systems, the packages required for the ADOL-C examples can usually be installed with the following commands. For other systems, use the equivalent packages from the system package manager or vendor documentation:

```bash
sudo apt update
sudo apt install -y build-essential make openmpi-bin libopenmpi-dev \
    libadolc-dev
```

After these dependencies have been installed, enter `src/` or one of the test model directories and compile the program with the provided `Makefile`:

```bash
make
```

If compilation completes successfully, the executable `a.out` is generated in the current directory.

The plotting scripts require Python 3 and common scientific Python packages such as NumPy and Matplotlib. Some plotting workflows may also use `corner`.

## Build And Run

Build and run each program from its own directory. The supplied `mjob.sh` reads `N_beta` from `input.ini` and launches the matching number of MPI processes.

Enzyme MALA:

```bash
cd test/mala-Enzyme/gaussian_30_d
make
bash mjob.sh
```

If Enzyme or LLVM is installed elsewhere, override the paths without editing the Makefile:

```bash
make ENZYME_CLANG=/path/to/clang++ ENZYME_OPT=/path/to/opt \
     ENZYME_PLUGIN=/path/to/LLVMEnzyme-19.so
```

ADOL-C MALA:

```bash
cd test/mala-adolc/gaussian_30d
make
bash mjob.sh
```

Nii-C:

```bash
cd benchmarks/Nii-C
make
bash mjob.sh
```

Sampling outputs are written to the directory configured by `results_dir` in `input.ini`. After a run finishes, generate a corner plot with:

```bash
python3 corner_plt.py
```

## Adapting A New Model

To adapt the framework to a new target distribution, start from the closest existing model directory and modify:

- `user_logll_grad.cpp` for the target log-likelihood and Enzyme autodiff entry point.
- `user_prior.c` for prior ranges and prior values.
- `input.ini` for dimensionality, chain length, temperature settings, proposal step sizes, output directory, and saving behavior.
- model data files and `data_loader.c` if the model depends on external data.

## Generated Files

Generated binaries, object files, runtime outputs, Python virtual environments, wheel caches, HDF5 files, Python caches, editor swap files, and local auxiliary folders are intentionally excluded from version control.

Large comparison archives and offline dependency bundles such as wheel directories should be distributed through GitHub Releases or managed with Git LFS rather than committed directly to the repository.

## License

The Nii-MALA source code is distributed under the GNU General Public License v3.0. See `LICENSE` for the full license text. Third-party or reference benchmark components under `benchmarks/` retain their own license notices where provided.
