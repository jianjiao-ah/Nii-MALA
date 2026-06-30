#!/usr/bin/env python3
"""Export ptemcee HDF5 chain to C-like chain0.dat ... chain3.dat format.

Output order follows C: hot -> cold, so chain3.dat is beta=1 cold chain.
Columns: walker_id theta[0:8] logpost iter accept_placeholder
"""
from __future__ import annotations
from pathlib import Path
import os
import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
H5 = HERE / "ptemcee_rv8_output" / "ptemcee_rv8_chain.h5"
OUT = HERE / "ptemcee_rv8_output" / "c_like_chains"
SAVE_STRIDE = int(os.environ.get("RV8_SAVE_STRIDE", "1"))


def main():
    OUT.mkdir(exist_ok=True)
    with h5py.File(H5, "r") as h5:
        chain = h5["chain_cold_to_hot"][:]      # (ntemps, nwalkers, nsteps, ndim)
        logp = h5["logprob_cold_to_hot"][:]    # (ntemps, nwalkers, nsteps)
        betas_c2h = h5.attrs["betas_cold_to_hot"][:]
        ntemps, nwalkers, nsteps, ndim = chain.shape
        for c_rank in range(ntemps):
            # C output is hot -> cold; ptemcee is cold -> hot.
            src_t = ntemps - 1 - c_rank
            path = OUT / f"chain{c_rank}.dat"
            with path.open("w") as f:
                for step in range(0, nsteps, SAVE_STRIDE):
                    iter_number = step + 1
                    for w in range(nwalkers):
                        vals = chain[src_t, w, step]
                        f.write(f"{w:d}  ")
                        for x in vals:
                            f.write(f"{x:.12e}  ")
                        f.write(f"{logp[src_t, w, step]:.12f}  {iter_number:d}  0\n")
        with (OUT / "metadata.txt").open("w") as f:
            f.write("C-like chain order: chain0 hot -> chain3 cold\n")
            f.write(f"betas_cold_to_hot={betas_c2h.tolist()}\n")
            f.write(f"save_stride={SAVE_STRIDE}\n")
    print(f"Wrote {OUT}")

if __name__ == "__main__":
    main()
