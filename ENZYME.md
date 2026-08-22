# Enzyme Installation and Usage

The Enzyme examples in this repository use Enzyme's LLVM pass plugin to generate gradients from the target log-likelihood code. The tested configuration is:

- LLVM and Clang 19
- Enzyme v0.0.289
- OpenMPI with `mpicc` and `mpic++`

Enzyme must be built against the same LLVM major version used by `clang++` and `opt`. Mixing LLVM versions can cause plugin-loading errors or crashes.

## Official References

- [Enzyme installation guide](https://enzyme.mit.edu/Installation/)
- [Using Enzyme with C/C++ and LLVM IR](https://enzyme.mit.edu/getting_started/UsingEnzyme/)
- [Official Enzyme source repository](https://github.com/EnzymeAD/Enzyme)

The commands below apply the official source-build workflow to the LLVM 19 configuration used by Nii-MALA.

## 1. Install System Dependencies

On Ubuntu or Debian with LLVM 19 packages available:

```bash
sudo apt update
sudo apt install -y build-essential cmake ninja-build git \
    clang-19 llvm-19 llvm-19-dev \
    openmpi-bin libopenmpi-dev
```

Confirm that Clang and `opt` use the same LLVM version:

```bash
/usr/bin/clang++-19 --version
/usr/bin/opt-19 --version
```

## 2. Build Enzyme from the Official Source

The default Nii-MALA Makefiles expect Enzyme below `$HOME/software`:

```bash
mkdir -p "$HOME/software"
cd "$HOME/software"
git clone https://github.com/EnzymeAD/Enzyme.git
cd Enzyme
git checkout v0.0.289

cmake -S enzyme -B build-llvm19 -G Ninja \
    -DLLVM_DIR=/usr/lib/llvm-19/lib/cmake/llvm \
    -DCMAKE_BUILD_TYPE=Release
cmake --build build-llvm19 --target LLVMEnzyme -j "$(nproc)"
```

The expected plugin is:

```text
$HOME/software/Enzyme/build-llvm19/Enzyme/LLVMEnzyme-19.so
```

If the LLVM CMake package is installed elsewhere, obtain its location with:

```bash
/usr/bin/llvm-config-19 --cmakedir
```

Then pass the returned directory as `LLVM_DIR`.

## 3. Verify the Installation

Check that the plugin exists and that Enzyme accepts it:

```bash
test -f "$HOME/software/Enzyme/build-llvm19/Enzyme/LLVMEnzyme-19.so"
/usr/bin/opt-19 \
    -load-pass-plugin="$HOME/software/Enzyme/build-llvm19/Enzyme/LLVMEnzyme-19.so" \
    -passes=enzyme -disable-output </dev/null
```

The second command should finish without a plugin-loading error. The official Enzyme test suite can also be run from the source tree:

```bash
cmake --build "$HOME/software/Enzyme/build-llvm19" \
    --target check-enzyme
```

## 4. Build and Run Nii-MALA

Choose one Enzyme example:

```bash
cd test/mala-Enzyme/gaussian_30_d
make
bash mjob.sh
```

The same process applies to:

```text
test/mala-Enzyme/bimodal_targets_2d
test/mala-Enzyme/gaussian_15d
test/mala-Enzyme/gaussian_30_d
test/mala-Enzyme/rv_8d
```

Each Makefile performs three steps for `user_logll_grad.cpp`:

1. Clang emits LLVM IR.
2. `opt` loads `LLVMEnzyme-19.so` and runs the Enzyme differentiation pass.
3. Clang compiles the transformed IR and `mpic++` links the final executable.

No Enzyme runtime library is required after the transformed object file has been generated.

## Custom Installation Paths

All Enzyme tool paths are Make variables. Override them when Enzyme or LLVM is installed elsewhere:

```bash
make \
    ENZYME_CLANG=/path/to/clang++ \
    ENZYME_OPT=/path/to/opt \
    ENZYME_PLUGIN=/path/to/LLVMEnzyme-19.so
```

Keep the Clang, `opt`, and plugin LLVM major versions identical. Run `make clean` before rebuilding after changing any of these paths.
