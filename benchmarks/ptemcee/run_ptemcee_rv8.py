#!/usr/bin/env python3
"""Strict 8D ptemcee run using the same RV model and priors as the comparison run.

This uses ptemcee only as a sampler. The likelihood/prior are implemented in
rv8_model.py and numerically checked against the C likelihood.
"""
from __future__ import annotations

import os
from pathlib import Path
import time
import numpy as np
if not hasattr(np, "float"):
    np.float = float
import h5py
import ptemcee

from rv8_model import (
    PARAM_NAMES,
    BETAS_COLD_TO_HOT,
    BETAS_HOT_TO_COLD,
    load_51peg,
    log_likelihood,
    log_prior,
    sample_prior,
)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = HERE / "51peg_lick.vels"
OUT = Path(os.environ.get("RV8_OUT", str(HERE / "ptemcee_rv8_output")))
OUT.mkdir(exist_ok=True)

NTEMPS = int(os.environ.get("RV8_NTEMPS", "8"))
NWALKERS = int(os.environ.get("RV8_NWALKERS", "50"))
NSTEPS = int(os.environ.get("RV8_NSTEPS", "40000"))
THREADS = int(os.environ.get("RV8_THREADS", "8"))
SEED = int(os.environ.get("RV8_SEED", "20"))
SAVE_STRIDE = int(os.environ.get("RV8_SAVE_STRIDE", "5"))

if NTEMPS != len(BETAS_COLD_TO_HOT):
    raise ValueError("This matched setup expects exactly 8 temperatures.")


def logl(theta, data):
    return log_likelihood(theta, data)


def logp(theta):
    return log_prior(theta)


def main():
    data = load_51peg(DATA)
    rng = np.random.default_rng(SEED)
    p0_hot_to_cold = sample_prior(rng, (NTEMPS, NWALKERS))
    # ptemcee order is the supplied betas order; use cold -> hot.
    p0 = p0_hot_to_cold[::-1].copy()

    sampler = ptemcee.Sampler(
        nwalkers=NWALKERS,
        dim=8,
        logl=logl,
        logp=logp,
        ntemps=NTEMPS,
        betas=BETAS_COLD_TO_HOT,
        threads=THREADS,
        loglargs=[data],
    )

    t0 = time.perf_counter()
    print(f"Running ptemcee RV8: ntemps={NTEMPS} nwalkers={NWALKERS} nsteps={NSTEPS} threads={THREADS}")
    print(f"betas cold->hot={BETAS_COLD_TO_HOT.tolist()}")
    sampler.run_mcmc(p0, NSTEPS)
    elapsed = time.perf_counter() - t0

    h5_path = OUT / "ptemcee_rv8_chain.h5"
    with h5py.File(h5_path, "w") as h5:
        h5.attrs["param_names"] = np.array(PARAM_NAMES, dtype="S")
        h5.attrs["betas_cold_to_hot"] = BETAS_COLD_TO_HOT
        h5.attrs["betas_hot_to_cold"] = BETAS_HOT_TO_COLD
        h5.attrs["nsteps"] = NSTEPS
        h5.attrs["nwalkers"] = NWALKERS
        h5.attrs["ntemps"] = NTEMPS
        h5.attrs["seed"] = SEED
        h5.attrs["elapsed_seconds"] = elapsed
        h5.create_dataset("chain_cold_to_hot", data=sampler.chain)
        h5.create_dataset("logprob_cold_to_hot", data=sampler.logprobability)
        h5.create_dataset("loglikelihood_cold_to_hot", data=sampler.loglikelihood)
        h5.create_dataset("acceptance_fraction", data=sampler.acceptance_fraction)
        h5.create_dataset("tswap_acceptance_fraction", data=sampler.tswap_acceptance_fraction)

    print(f"elapsed_seconds={elapsed:.6f}")
    print("acceptance_fraction", sampler.acceptance_fraction)
    print("tswap_acceptance_fraction", sampler.tswap_acceptance_fraction)
    print(f"Wrote {h5_path}")


if __name__ == "__main__":
    main()
