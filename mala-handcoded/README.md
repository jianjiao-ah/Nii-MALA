# Nii-MALA

Nii-MALA is an MPI-based implementation of the Metropolis-adjusted Langevin algorithm (MALA) for parallel numerical sampling. This repository keeps the two core implementations at the top level:

- `mala-adolc/`: MALA implementation using ADOL-C automatic differentiation.
- `mala-handcoded/`: MALA implementation using manually coded derivatives.

The two directories contain matching example models so the automatic-differentiation and hand-coded-gradient versions can be compared directly.

## Directory Layout

```text
.
├── mala-adolc/
│   ├── bimodal_targets_2d/
│   ├── gaussian_15d/
│   └── rv_8d/
├── mala-handcoded/
│   ├── bimodal_targets_2d/
│   ├── gaussian_15d/
│   └── rv_8d/
├── LICENSE
└── README.md
```

Auxiliary comparison files are kept outside the main tracked source tree. Local folders such as `others/` are ignored by git and should only be uploaded separately if needed.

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

The repository includes paired ADOL-C and hand-coded versions of:

- `bimodal_targets_2d`: two-dimensional bimodal target distribution.
- `gaussian_15d`: 15-dimensional Gaussian target distribution.
- `rv_8d`: 8-parameter radial-velocity model using `51peg_lick.vels`.

## Dependencies

The hand-coded implementation requires:

- an MPI C compiler such as `mpicc`;
- OpenMPI or another compatible MPI implementation;
- the standard C math library.

The ADOL-C implementation additionally requires:

- ADOL-C development headers and libraries;
- an MPI C++ compiler such as `mpic++`.

On Ubuntu or Debian systems, the packages required for the ADOL-C examples can usually be installed with:

```bash
sudo apt update
sudo apt install -y build-essential make openmpi-bin libopenmpi-dev \
    libadolc-dev
```

After these dependencies have been installed, enter a benchmark or application directory and compile the program with the provided `Makefile`:

```bash
make
```

If compilation completes successfully, the executable `a.out` is generated in the current directory.

The plotting scripts require Python 3 and common scientific Python packages such as NumPy and Matplotlib. Some plotting workflows may also use `corner`.

## Build And Run

Build and run one model from inside its own directory.

Hand-coded derivative version:

```bash
cd mala-handcoded/bimodal_targets_2d
make
mpirun -np 4 ./a.out
```

ADOL-C version:

```bash
cd mala-adolc/bimodal_targets_2d
make
mpirun -np 4 ./a.out
```

The sample run scripts can also be used after checking the MPI process count and local environment:

```bash
bash mjob.sh
```

Sampling outputs are written to the directory configured by `results_dir` in `input.ini`. After a run finishes, generate a corner plot with:

```bash
python3 corner_plt.py
```

## Adapting A New Model

To adapt the framework to a new target distribution, start from the closest existing model directory and modify:

- `user_logll_grad.c` or `user_logll_grad.cpp` for the target likelihood and gradient.
- `user_prior.c` for prior ranges and prior values.
- `input.ini` for dimensionality, chain length, temperature settings, proposal step sizes, output directory, and saving behavior.
- model data files and `data_loader.c` if the model depends on external data.

## Notes For GitHub Upload

The repository is organized so that `git add .` tracks the two main program directories, `README.md`, and `LICENSE`. Generated binaries, object files, runtime outputs, Python caches, editor swap files, and local auxiliary comparison folders are ignored by `.gitignore`.

Large comparison archives such as `ptemcee.tar.gz` or `reddemcee.tar.gz` should not be committed directly. If they need to be shared publicly, put them in GitHub Releases or manage them with Git LFS.

## License

This project is distributed under the GNU General Public License v3.0. See `LICENSE` for the full license text.
