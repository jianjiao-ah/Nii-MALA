#!/usr/bin/env python3
"""Calculate P/K/e autocorrelation-time ESS for a scalar cold MCMC chain.

The ESS definition matches the dependency-aware mean ESS used for the scalar
Nii-C/Nii-MALA cold chains: ESS = N / tau, with a Sokal automatic window.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np


DEFAULT_CHAIN = Path(__file__).resolve().parent / "rv_chains" / "chain7.dat"


def autocorrelation_time(values: np.ndarray, window_scale: float = 5.0) -> float:
    values = np.asarray(values, dtype=np.float64)
    if values.ndim != 1 or len(values) < 20:
        raise ValueError("At least 20 one-dimensional samples are required.")

    centered = values - np.mean(values)
    if not np.any(centered):
        raise ValueError("The chain is constant; ESS is undefined.")

    fft_length = 1 << (len(values) - 1).bit_length()
    transformed = np.fft.fft(centered, n=2 * fft_length)
    acf = np.fft.ifft(
        transformed * np.conjugate(transformed)
    )[: len(values)].real
    if acf[0] <= 0 or not np.isfinite(acf[0]):
        raise ValueError("Invalid lag-zero autocorrelation.")

    acf /= acf[0]
    cumulative_tau = 2.0 * np.cumsum(acf) - 1.0
    valid_window = np.arange(len(cumulative_tau)) < window_scale * cumulative_tau
    window = (
        int(np.argmin(valid_window))
        if np.any(~valid_window)
        else len(values) - 1
    )
    tau = float(cumulative_tau[window])
    if tau <= 0 or not np.isfinite(tau):
        raise ValueError("Estimated autocorrelation time is invalid.")
    return tau


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Report P/K/e ESS and median ESS from a scalar chain7.dat"
    )
    parser.add_argument(
        "chain",
        type=Path,
        nargs="?",
        default=DEFAULT_CHAIN,
        help=f"Path to cold-chain chain7.dat (default: {DEFAULT_CHAIN})",
    )
    parser.add_argument(
        "--burn-fraction",
        type=float,
        default=0.25,
        help="Fraction discarded from the beginning (default: 0.25)",
    )
    parser.add_argument(
        "--runtime",
        type=float,
        default=None,
        help="Sampling wall time in seconds; overrides automatic timestamp estimate",
    )
    parser.add_argument(
        "--init-file",
        type=Path,
        default=None,
        help="init.parm used for automatic runtime estimate (default: beside chain)",
    )
    parser.add_argument(
        "--csv",
        type=Path,
        default=None,
        help="Optional CSV output path",
    )
    args = parser.parse_args()
    if not 0.0 <= args.burn_fraction < 1.0:
        parser.error("--burn-fraction must satisfy 0 <= value < 1")
    if args.runtime is not None and args.runtime <= 0:
        parser.error("--runtime must be positive")
    return args


def main() -> None:
    args = parse_args()
    chain_path = args.chain.resolve()
    if not chain_path.is_file():
        raise FileNotFoundError(chain_path)

    # Columns: P, K, lambda, h, k, gamma_dot, gamma, jitter,
    # log posterior, iteration, cumulative accepted proposals.
    raw = np.loadtxt(
        chain_path,
        usecols=(0, 1, 3, 4, 9, 10),
        dtype=np.float64,
        ndmin=2,
    )
    finite = np.all(np.isfinite(raw), axis=1)
    if not np.all(finite):
        raw = raw[finite]

    total_rows = len(raw)
    burn_rows = int(total_rows * args.burn_fraction)
    kept = raw[burn_rows:]
    if len(kept) < 20:
        raise ValueError("Too few post-burn samples.")

    p = kept[:, 0]
    k_amplitude = kept[:, 1]
    h = kept[:, 2]
    k_eccentricity = kept[:, 3]
    eccentricity = h * h + k_eccentricity * k_eccentricity
    samples = {"P": p, "K": k_amplitude, "e": eccentricity}

    iterations = kept[:, 4]
    accepted = kept[:, 5]
    iteration_delta = iterations[-1] - iterations[0]
    acceptance = (
        float((accepted[-1] - accepted[0]) / iteration_delta)
        if iteration_delta > 0
        else float("nan")
    )

    runtime = args.runtime
    runtime_source = "manual --runtime"
    if runtime is None:
        init_path = (
            args.init_file.resolve()
            if args.init_file is not None
            else chain_path.with_name("init.parm")
        )
        if init_path.is_file():
            runtime = chain_path.stat().st_mtime - init_path.stat().st_mtime
            runtime_source = f"timestamp estimate from {init_path.name} to {chain_path.name}"
            if runtime <= 0:
                runtime = None

    rows: list[dict[str, float | str]] = []
    for name, values in samples.items():
        tau = autocorrelation_time(values)
        ess = len(values) / tau
        row: dict[str, float | str] = {
            "parameter": name,
            "samples": float(len(values)),
            "tau": tau,
            "ess": ess,
        }
        if runtime is not None:
            row["ess_per_second"] = ess / runtime
        rows.append(row)

    ess_values = np.array([float(row["ess"]) for row in rows])
    median_ess = float(np.median(ess_values))
    minimum_ess = float(np.min(ess_values))

    print(f"Chain: {chain_path}")
    print(f"Rows: {total_rows}; burn: {burn_rows}; retained: {len(kept)}")
    print(f"Post-burn acceptance: {acceptance * 100:.6f}%")
    if runtime is not None:
        print(f"Runtime: {runtime:.6f} s ({runtime_source})")
    else:
        print("Runtime: unavailable; ESS/s not reported")
    print()
    if runtime is None:
        print(f"{'parameter':<10}{'tau':>15}{'ESS':>15}")
    else:
        print(f"{'parameter':<10}{'tau':>15}{'ESS':>15}{'ESS/s':>15}")
    for row in rows:
        line = f"{row['parameter']:<10}{float(row['tau']):>15.3f}{float(row['ess']):>15.3f}"
        if runtime is not None:
            line += f"{float(row['ess_per_second']):>15.3f}"
        print(line)

    print()
    print(f"Minimum ESS: {minimum_ess:.3f}")
    print(f"Median ESS: {median_ess:.3f}")
    if runtime is not None:
        rates = np.array([float(row["ess_per_second"]) for row in rows])
        print(f"Minimum ESS/s: {np.min(rates):.3f}")
        print(f"Median ESS/s: {np.median(rates):.3f}")

    if args.csv is not None:
        fields = ["parameter", "samples", "tau", "ess"]
        if runtime is not None:
            fields.append("ess_per_second")
        with args.csv.open("w", encoding="utf-8-sig", newline="") as output:
            writer = csv.DictWriter(output, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
        print(f"CSV: {args.csv.resolve()}")


if __name__ == "__main__":
    main()
