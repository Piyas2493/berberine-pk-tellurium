"""Problem 02: total exposure (AUC from zero to infinity) after one oral dose.

STATEMENT
---------
A single 500 mg oral dose of berberine is given. Use the two-compartment model in
models/berberine_2cmt.ant with its default parameters.

What is the area under the central concentration curve from time zero to infinity,
AUC(0-inf), in mg*h/L?

Report one number in mg*h/L.

WHAT IT TESTS
-------------
- Knowing that AUC(0-inf) is not AUC(0-24): a 24 h simulation misses about 12 % of exposure
- Using bioavailability: AUC(0-inf) = F * Dose / CL for a linear model, not Dose / CL
- Agreement between an analytical result and a long numerical simulation
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import pk_model as pk  # noqa: E402

TOLERANCE = 0.02  # 2 % relative


def oracle_analytical(F=0.05, dose=500.0, CL=30.0):
    return F * dose / CL


def oracle_numerical():
    res = pk.simulate(doses=((0, 500),), t_end=400, points=40001)
    return pk.auc(res)


def oracle():
    a, b = oracle_analytical(), oracle_numerical()
    assert abs(a - b) / a < 1e-3, "analytical and numerical AUC disagree"
    return a


def validate(answer, tol=TOLERANCE):
    correct = oracle()
    return abs(float(answer) - correct) / correct <= tol


WRONG_ANSWERS = {
    "stopped at 24 h (AUC 0-24)": 0.730,
    "ignored bioavailability (Dose / CL)": 16.67,
}

if __name__ == "__main__":
    print(f"Answer: {oracle():.4f} mg*h/L")
    for label, value in WRONG_ANSWERS.items():
        print(f"  rejects {value} ({label}): {not validate(value)}")
