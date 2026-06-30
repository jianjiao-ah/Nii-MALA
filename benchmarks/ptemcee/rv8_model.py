"""Strict 8D 51 Peg RV model for ptemcee comparison runs.

This module intentionally does not use orbitize/orvara native orbit models.
It implements the same likelihood and priors as the C code:
P, K, lambda, h=sqrt(e)sin(omega), k=sqrt(e)cos(omega),
gamma_dot, gamma, jitter.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import math
import numpy as np

TWO_PI = 2.0 * math.pi
PI = math.pi

PARAM_NAMES = ["P", "K", "lambda", "h", "k", "gamma_dot", "gamma", "jitter"]
PRIOR_MIN = np.array([3.0, 45.0, 0.0, -1.0, -1.0, -0.013689253935660506, -10.0, 1.0e-5], dtype=float)
PRIOR_MAX = np.array([5.0, 60.0, TWO_PI, 1.0, 1.0, 0.0027378507871321013, 10.0, 20.0], dtype=float)
BETAS_HOT_TO_COLD = np.array([0.005, 0.0107, 0.0227, 0.0484, 0.103, 0.220, 0.469, 1.0], dtype=float)
BETAS_COLD_TO_HOT = BETAS_HOT_TO_COLD[::-1].copy()
JITTER_MU = 5.0
JITTER_SD = 5.0


@dataclass(frozen=True)
class RVData:
    jd: np.ndarray
    rv: np.ndarray
    err: np.ndarray
    t: np.ndarray
    rv_centered: np.ndarray


def load_51peg(path: str | Path) -> RVData:
    arr = np.loadtxt(path, dtype=float)
    if arr.ndim != 2 or arr.shape[1] < 3:
        raise ValueError(f"Expected at least 3 columns JD,RV,RV_err in {path}")
    jd = arr[:, 0].astype(float)
    rv = arr[:, 1].astype(float)
    err = arr[:, 2].astype(float)
    return RVData(
        jd=jd,
        rv=rv,
        err=err,
        t=jd - jd[0],
        rv_centered=rv - float(np.mean(rv)),
    )


def normal_cdf(x: float, mu: float, sd: float) -> float:
    return 0.5 * (1.0 + math.erf((x - mu) / (sd * math.sqrt(2.0))))


_JITTER_Z = normal_cdf(PRIOR_MAX[7], JITTER_MU, JITTER_SD) - normal_cdf(PRIOR_MIN[7], JITTER_MU, JITTER_SD)
_LOG_UNIFORM_CONST = -np.log(PRIOR_MAX - PRIOR_MIN)


def newton_solver(M: np.ndarray | float, ecc: float) -> np.ndarray:
    E = np.array(M, dtype=float, copy=True)
    for _ in range(64):
        step = (E - ecc * np.sin(E) - M) / (1.0 - ecc * np.cos(E))
        E = E - step
        if np.max(np.abs(step)) < 1.0e-12:
            break
    return E


def log_prior(theta: np.ndarray) -> float:
    theta = np.asarray(theta, dtype=float)
    if theta.shape[-1] != 8:
        return -math.inf
    if np.any(theta < PRIOR_MIN) or np.any(theta > PRIOR_MAX):
        return -math.inf
    ecc = theta[3] * theta[3] + theta[4] * theta[4]
    if not (0.0 <= ecc <= 1.0):
        return -math.inf
    jitter = theta[7]
    z = (jitter - JITTER_MU) / JITTER_SD
    lp = float(np.sum(_LOG_UNIFORM_CONST[:7]))
    lp += -0.5 * z * z - math.log(JITTER_SD * math.sqrt(2.0 * PI)) - math.log(_JITTER_Z)
    return lp


def log_likelihood(theta: np.ndarray, data: RVData) -> float:
    P, K, lam, h, k, gamma_dot, gamma, jitter = np.asarray(theta, dtype=float)
    ecc = h * h + k * k
    if P <= 0.0 or K <= 0.0 or ecc >= 1.0 or jitter <= 0.0:
        return -math.inf
    omega = 0.0
    if ecc >= 1.0e-6:
        omega = math.atan2(h, k)
        if omega < 0.0:
            omega += TWO_PI
    err2 = data.err * data.err + jitter * jitter
    if np.any(err2 <= 0.0) or np.any(~np.isfinite(err2)):
        return -math.inf
    M = np.fmod(TWO_PI * data.t / P + lam - omega, TWO_PI)
    M = np.where(M < 0.0, M + TWO_PI, M)
    E = newton_solver(M, ecc)
    nu = 2.0 * np.arctan2(np.sqrt(1.0 + ecc) * np.sin(E / 2.0),
                          np.sqrt(1.0 - ecc) * np.cos(E / 2.0))
    model = K * (np.cos(nu + omega) + ecc * math.cos(omega)) + gamma_dot * data.t + gamma
    residual = data.rv_centered - model
    return float(-0.5 * math.log(TWO_PI) * len(data.t) - 0.5 * np.sum(residual * residual / err2 + np.log(err2)))


def log_probability(theta: np.ndarray, data: RVData) -> float:
    lp = log_prior(theta)
    if not math.isfinite(lp):
        return -math.inf
    ll = log_likelihood(theta, data)
    if not math.isfinite(ll):
        return -math.inf
    return ll + lp


def sample_prior(rng: np.random.Generator, size: tuple[int, ...] = ()) -> np.ndarray:
    """Draw directly from the configured prior support."""
    out = rng.uniform(PRIOR_MIN, PRIOR_MAX, size=size + (8,))
    flat = out.reshape((-1, 8))
    bad = flat[:, 3] * flat[:, 3] + flat[:, 4] * flat[:, 4] > 1.0
    while np.any(bad):
        nbad = int(np.sum(bad))
        flat[bad, 3] = rng.uniform(PRIOR_MIN[3], PRIOR_MAX[3], nbad)
        flat[bad, 4] = rng.uniform(PRIOR_MIN[4], PRIOR_MAX[4], nbad)
        bad = flat[:, 3] * flat[:, 3] + flat[:, 4] * flat[:, 4] > 1.0
    return out


def summarize(theta: np.ndarray, data: RVData) -> dict[str, float]:
    theta = np.asarray(theta, dtype=float)
    ll = log_likelihood(theta, data)
    lp = log_prior(theta)
    return {"logL": ll, "logprior": lp, "logpost": ll + lp}
