"""Problem 03: dose proportionality under saturable elimination.

STATEMENT
---------
Replace the linear elimination in models/berberine_2cmt.ant with Michaelis-Menten
elimination from the central compartment:

    rate (mg/h) = Vmax * C / (Km + C),   Vmax = 1.5 mg/h,  Km = 0.05 mg/L

Keep every other parameter at its default. Compare a single 1000 mg oral dose with a
single 500 mg oral dose.

By what factor does AUC(0-inf) of the central concentration increase when the dose is doubled?

Report one number (the ratio AUC_1000 / AUC_500).

WHAT IT TESTS
-------------
- Recognising that superposition and dose proportionality fail for nonlinear models
- Running the simulation long enough for both doses to be fully eliminated
- Not answering 2.0 by reflex
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import pk_model as pk  # noqa: E402

TOLERANCE = 0.01  # 1 % relative


def _auc_inf(dose):
    res = pk.simulate(doses=((0, dose),), t_end=600, points=60001, elimination="saturable")
    # sanity check: everything absorbed has been eliminated, so the AUC is complete
    assert abs(res["[A_elim]"][-1] - 0.05 * dose) < 1e-3
    return pk.auc(res)


def oracle():
    return _auc_inf(1000) / _auc_inf(500)


def validate(answer, tol=TOLERANCE):
    correct = oracle()
    return abs(float(answer) - correct) / correct <= tol


WRONG_ANSWERS = {
    "assumed dose proportionality (or used linear CL = Vmax/Km)": 2.0,
}


def truncated_ratio(t_end=24):
    """A tempting mistake: comparing AUCs over a window that is too short."""
    a = pk.auc(pk.simulate(doses=((0, 1000),), t_end=t_end, points=2401, elimination="saturable"))
    b = pk.auc(pk.simulate(doses=((0, 500),), t_end=t_end, points=2401, elimination="saturable"))
    return a / b

if __name__ == "__main__":
    print(f"Answer: {oracle():.3f}")
    print(f"  rejects 2.0 (dose proportional): {not validate(2.0)}")
