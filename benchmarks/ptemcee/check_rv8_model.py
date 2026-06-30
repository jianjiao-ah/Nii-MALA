#!/usr/bin/env python3
from pathlib import Path
import numpy as np
from rv8_model import PRIOR_MIN, load_51peg, log_probability, sample_prior

HERE = Path(__file__).resolve().parent
DATA = HERE / "51peg_lick.vels"


def main():
    data = load_51peg(DATA)
    rng = np.random.default_rng(12345)
    probes = sample_prior(rng, (32,))
    logposts = np.array([log_probability(theta, data) for theta in probes])
    if not np.all(np.isfinite(logposts)):
        raise RuntimeError("A valid prior sample produced a non-finite log posterior.")

    outside = PRIOR_MIN.copy()
    outside[0] = PRIOR_MIN[0] - 1.0
    if not np.isneginf(log_probability(outside, data)):
        raise RuntimeError("An out-of-support point was not rejected.")

    print(f"data_rows={len(data.jd)}")
    print(f"random_prior_probes={len(probes)}")
    print("model_checks=passed")


if __name__ == "__main__":
    main()
