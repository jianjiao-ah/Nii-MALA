#!/usr/bin/env python3
"""Export AstroEmperor/reddemcee backends to C/MALA-like chain text files.

AstroEmperor/reddemcee stores temperature backends in cold -> hot order for the
custom beta ladder used by run_51peg_cmatch_4x16.py:
    backend _0 beta=1.0, ..., backend _7 beta=0.005.

C/MALA convention is hot -> cold:
    chain0 hot smallest beta, ..., chain7 cold beta=1.0.

Therefore, for the current 8-temperature run, exported chain7.dat is the cold
chain and corresponds to backend 51Peg_run_N_0.h5.

C-like row format:
    walker_id  P  K  lambda  h  k  gamma_dot  gamma  jitter  logpost  iter  accept
"""

from pathlib import Path
import os
import re

import h5py
import numpy as np


BASE = Path(__file__).resolve().parent / "datalogs" / "51Peg"
RUN_NUMBER = os.environ.get("CMATCH_RUN")
SAVE_STRIDE = int(os.environ.get("CMATCH_SAVE_STRIDE", "1"))
CHUNK_STEPS = int(os.environ.get("CMATCH_EXPORT_CHUNK", "10000"))


def run_dir():
    if RUN_NUMBER is not None:
        p = BASE / f"run_{int(RUN_NUMBER)}" / "k1"
        if not p.exists():
            raise FileNotFoundError(p)
        return p

    runs = []
    for p in BASE.glob("run_*/k1"):
        m = re.search(r"run_(\d+)$", p.parent.name)
        if m:
            runs.append((int(m.group(1)), p))
    if not runs:
        raise RuntimeError(f"No run_*/k1 directories under {BASE}")
    return sorted(runs)[-1][1]


def backend_entries(base):
    run_name = base.parent.name
    backend_dir = base / "restore" / "backends"
    entries = []
    pat = re.compile(rf"51Peg_{run_name}_(\d+)\.h5$")
    for path in backend_dir.glob(f"51Peg_{run_name}_*.h5"):
        m = pat.search(path.name)
        if not m:
            continue
        temp_index = int(m.group(1))
        with h5py.File(path, "r") as f:
            beta = float(np.median(f["mcmc/beta_history"][::max(1, len(f["mcmc/beta_history"]) // 1000)]))
            shape = f["mcmc/chain"].shape
        entries.append({"path": path, "temp_index": temp_index, "beta": beta, "shape": shape})
    if not entries:
        raise FileNotFoundError(f"No temperature backends found under {backend_dir}")
    return entries


def export_one(entry, out, save_stride, chunk_steps):
    with h5py.File(entry["path"], "r") as f, out.open("w") as fh:
        chain = f["mcmc/chain"]
        log_prob = f["mcmc/log_prob"]
        accepted = f["mcmc/accepted"][:]
        niter, nwalkers, ndim = chain.shape
        for start in range(save_stride - 1, niter, chunk_steps):
            stop = min(niter, start + chunk_steps)
            idx = np.arange(start, stop, save_stride, dtype=int)
            if idx.size == 0:
                continue
            chain_block = chain[idx, :, :]
            logp_block = log_prob[idx, :]
            for local_i, it in enumerate(idx):
                iter_number = int(it) + 1
                for w in range(nwalkers):
                    vals = "  ".join(f"{x:.12e}" for x in chain_block[local_i, w])
                    fh.write(
                        f"{w}  {vals}  {logp_block[local_i, w]:.6f}  "
                        f"{iter_number}  {int(accepted[w])}\n"
                    )


def main():
    base = run_dir()
    out_dir = base / "rv_chains"
    out_dir.mkdir(exist_ok=True)

    entries = backend_entries(base)
    # C/MALA convention: chain0 is hottest/smallest beta; final chain is beta=1 cold.
    entries_for_c = sorted(entries, key=lambda e: e["beta"])

    print(f"run_dir={base}")
    print("C-like export order hot -> cold:")
    for c_rank, entry in enumerate(entries_for_c):
        print(
            f"  chain{c_rank}.dat <- backend temp {entry['temp_index']} "
            f"beta={entry['beta']:.12g} shape={entry['shape']}"
        )

    for c_rank, entry in enumerate(entries_for_c):
        out = out_dir / f"chain{c_rank}.dat"
        export_one(entry, out, SAVE_STRIDE, CHUNK_STEPS)
        print(f"wrote {out}")

    cold = entries_for_c[-1]
    print(
        f"cold chain is chain{len(entries_for_c)-1}.dat "
        f"from backend temp {cold['temp_index']} beta={cold['beta']:.12g}"
    )


if __name__ == "__main__":
    main()
