"""Problem 01: trough concentration under repeated oral dosing.

STATEMENT
---------
A patient takes 500 mg of berberine orally at 0, 8 and 16 hours. Use the two-compartment
model in models/berberine_2cmt.ant with its default parameters (F = 0.05, ka = 1.0 /h,
CL = 30 L/h, Q = 20 L/h, Vc = 60 L, Vp = 200 L).

What is the central concentration C immediately before the third dose, in micrograms per litre?

Report one number in ug/L.

WHAT IT TESTS
-------------
- Building a dosing regimen with events
- Keeping a two-compartment structure (a one-compartment shortcut gives the wrong value)
- Counting every earlier dose (dose 1 still contributes at 16 h)
- Unit conversion from mg/L to ug/L
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import pk_model as pk  # noqa: E402

TOLERANCE = 0.01  # 1 % relative


def oracle_events():
    """Direct simulation of the full regimen with dosing events."""
    res = pk.simulate(doses=((0, 500), (8, 500), (16, 500)), t_end=16, points=16001)
    return float(res["[C]"][-1]) * 1000.0


def oracle_superposition():
    """Independent check: the model is linear, so single-dose curves add up."""
    res = pk.simulate(doses=((0, 500),), t_end=16, points=16001)
    c = res["[C]"]
    c_at = lambda t: float(c[int(round(t * 1000))])
    return (c_at(16) + c_at(8)) * 1000.0


def oracle():
    a, b = oracle_events(), oracle_superposition()
    assert abs(a - b) / a < 1e-4, "the two oracle methods disagree"
    return a


def validate(answer, tol=TOLERANCE):
    correct = oracle()
    return abs(float(answer) - correct) / correct <= tol


# Tempting wrong answers that the validator must reject
WRONG_ANSWERS = {
    "forgot dose 1 (only dose 2 counted)": 16.48,
    "one-compartment shortcut with V = Vc": 15.26,
    "answered in mg/L instead of ug/L": 0.0258,
}

if __name__ == "__main__":
    print(f"Answer: {oracle():.3f} ug/L")
    for label, value in WRONG_ANSWERS.items():
        print(f"  rejects {value} ({label}): {not validate(value)}")
