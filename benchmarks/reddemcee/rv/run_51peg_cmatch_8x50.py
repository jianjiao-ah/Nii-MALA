#!/usr/bin/env python3
"""AstroEmperor/reddemcee run using the same 8D RV model and priors as the C/MALA comparison run.

Matched settings (sampler remains reddemcee PT-MCMC):
- 8 temperatures/chains x 16 walkers
- Keplerian slot order: P,K,lambda,h,k, with AstroEmperor parameterisation 1
- The generated AstroEmperor model is patched so phase is interpreted as
  lambda = phase + omega, i.e. M = 2*pi*t/P + lambda - omega
- Acceleration in m/s/day
- Same narrow prior limits as the comparison input.ini
- Jitter prior Normal(5, 5), truncated by its limits
- Local 51peg_lick.vels is copied to datafiles/51Peg/RV/51peg.vels before loading
"""

import os
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPO_ROOT = ROOT.parent
sys.path.insert(0, str(REPO_ROOT / "src"))

import numpy as np
import astroemperor as emp


NTEMPS = 8
NWALKERS = 50
NSWEEPS = int(os.environ.get("CMATCH_NSWEEPS", "40000"))
NSTEPS = 1

# AstroEmperor/reddemcee order is cold -> hot.  This is the reverse of the
# C/MALA Beta_Values line, which is hot -> cold and ends at beta=1.
BETAS = [1.0, 0.469, 0.220, 0.103, 0.0484, 0.0227, 0.0107, 0.005]


LOCAL_DATA = ROOT / "51peg_lick.vels"
AE_DATA = ROOT / "datafiles" / "51Peg" / "RV" / "51peg.vels"


def prepare_local_data():
    """Use the local official Lick RV file with AstroEmperor's expected path."""
    if not LOCAL_DATA.exists():
        raise FileNotFoundError(f"Missing local data file: {LOCAL_DATA}")
    AE_DATA.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(LOCAL_DATA, AE_DATA)


def patch_generated_lambda_model(temp_script):
    """Patch AstroEmperor parameterisation 1 so its phase slot is comparison lambda.

    AstroEmperor writes M = freq * X_ + phase for parameterisation 1.
    The comparison RV model uses lambda = phase + omega, hence
    M = freq * X_ + lambda - omega.  We keep the generated parameter name
    'phase' but interpret it as lambda.
    """
    script_path = Path(temp_script)
    text = script_path.read_text(encoding="utf-8")
    python_old = "M = freq * X_ + phase"
    python_new = "M = freq * X_ + phase - w  # patched: phase slot is comparison lambda"
    clib_old = "calc_rv0(X_, per, A, phase, ecc, w)"
    clib_new = "calc_rv0(X_, per, A, phase - w, ecc, w)  # patched: phase slot is comparison lambda"
    if python_old in text:
        text = text.replace(python_old, python_new, 1)
    elif clib_old in text:
        text = text.replace(clib_old, clib_new, 1)
    else:
        raise RuntimeError(f"Could not find AstroEmperor mean-anomaly or calc_rv0 line in {script_path}")
    script_path.write_text(text, encoding="utf-8")


def patch_astroemperor_temp_runner():
    """Run AstroEmperor temp_script with this Python and patch lambda model."""
    import astroemperor.emp as emp_module

    def _run_engine_reddemcee_python(self):
        ntemps, nwalkers, nsweeps, nsteps = self.engine_config["setup"]
        assert self.nins__ == len(self.instrument_names_RV), (
            f"instrument_names should have {self.nins__} items"
        )
        if self.engine_config["betas"] is not None:
            assert len(self.engine_config["betas"]) == ntemps, (
                f"betas should have {ntemps} items"
            )
        self.write_script()
        patch_generated_lambda_model(self.temp_script)
        self.logger("Generating Samples", center=True, save=False,
                    c="green", attrs=["reverse"])
        self.logger.line()
        rc = os.system(f'"{sys.executable}" "{self.temp_script}"')
        if rc != 0:
            raise RuntimeError(f"temp_script failed with exit status {rc}")

    emp_module.Simulation._run_engine_reddemcee = _run_engine_reddemcee_python


def main():
    os.chdir(ROOT)
    prepare_local_data()
    patch_astroemperor_temp_runner()
    np.random.seed(314)

    sim = emp.Simulation()
    sim.load_data("51Peg")

    sim.set_engine("reddemcee")
    sim.engine_config["setup"] = [NTEMPS, NWALKERS, NSWEEPS, NSTEPS]
    sim.engine_config["betas"] = BETAS
    sim.engine_config["progress"] = True
    sim.engine_config["adapt_mode"] = "NONE"

    # Use one worker per temperature level for this matched 8-chain run.
    sim.cores__ = 8
    sim.run_config["logger_level"] = "CRITICAL"

    sim.instrument_names_RV = ["LICK"]
    sim.starmass = 1.12
    sim.keplerian_parameterisation = 1  # slots become P,K,lambda,h,k after patch
    sim.use_c = True                       # use installed fast_kepler instead of unavailable kepler-py
    sim.acceleration = 1                # m/s/day in generated model

    # Same prior limits as the comparison input.ini.
    sim.add_condition(["Period 1", "limits", [3.0, 5.0]])
    sim.add_condition(["Amplitude 1", "limits", [45.0, 60.0]])
    sim.add_condition(["Phase 1", "limits", [0.0, 2.0 * np.pi]])  # lambda slot
    sim.add_condition(["Ecc_sin 1", "limits", [-1.0, 1.0]])       # h slot
    sim.add_condition(["Ecc_cos 1", "limits", [-1.0, 1.0]])       # k slot
    sim.add_condition(["Acceleration", "limits", [-0.013689253935660506, 0.0027378507871321013]])
    sim.add_condition(["Offset 1", "limits", [-10.0, 10.0]])
    sim.add_condition(["Jitter 1", "limits", [1.0e-5, 20.0]])

    # Same jitter prior family as the comparison run: Normal(5, 5), truncated by limits above.
    sim.jitter_prargs = [5, 5]
    sim.add_condition(["Jitter 1", "prior", "Normal"])
    sim.add_condition(["Jitter 1", "prargs", [5, 5]])

    sim.plot_posteriors["temps"] = [0]
    sim.plot_trace["plot"] = False
    sim.plot_histograms["plot"] = False
    for plot_cfg in sim.plot_all_list:
        plot_cfg["plot"] = False

    # autorun arguments are Keplerian-count bounds, not run numbers.
    sim.autorun(1, 1)


if __name__ == "__main__":
    main()
