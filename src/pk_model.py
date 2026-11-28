"""Helpers for loading, dosing and analysing the berberine two-compartment PK model."""

from pathlib import Path

import numpy as np
import tellurium as te

ROOT = Path(__file__).resolve().parents[1]
MODEL_FILE = ROOT / "models" / "berberine_2cmt.ant"


def base_antimony():
    """Return the base model as Antimony text."""
    return MODEL_FILE.read_text()


def build_antimony(doses=((0.0, 500.0),), elimination="linear", **params):
    """Build Antimony text for a dosing regimen.

    doses       : list of (time_h, amount_mg). Doses at time 0 go into the initial depot,
                  later doses are added with events.
    elimination : "linear" (CL*C) or "saturable" (Vmax*C/(Km + C)).
    params      : parameter overrides, for example ka=1.5 or CL=25.
    """
    text = base_antimony()

    initial = sum(a for t, a in doses if t == 0)
    text = text.replace("A_gut  = F*dose", f"A_gut  = F*{initial}")

    if elimination == "saturable":
        text = text.replace("J_elim: C -> A_elim;     CL*C",
                            "J_elim: C -> A_elim;     Vmax*C/(Km + C)")
        params.setdefault("Vmax", 1.5)   # mg/h
        params.setdefault("Km", 0.05)    # mg/L
    elif elimination != "linear":
        raise ValueError("elimination must be 'linear' or 'saturable'")

    lines = [text]
    for name, value in params.items():
        lines.append(f"{name} = {value}")
    for i, (t, amount) in enumerate(doses):
        if t > 0:
            lines.append(f"D{i}: at (time >= {t}): A_gut = A_gut + F*{amount}")
    return "\n".join(lines)


def load(doses=((0.0, 500.0),), elimination="linear", **params):
    """Return a RoadRunner model for the given regimen."""
    return te.loada(build_antimony(doses, elimination, **params))


def simulate(doses=((0.0, 500.0),), t_end=24.0, points=2401, elimination="linear", **params):
    """Simulate a regimen and return the RoadRunner result table."""
    r = load(doses, elimination, **params)
    return r.simulate(0, t_end, points)


def cmax_tmax(res):
    """Peak central concentration (mg/L) and the time it happens (h)."""
    i = int(np.argmax(res["[C]"]))
    return float(res["[C]"][i]), float(res["time"][i])


def auc(res, column="[C]"):
    """Area under the curve by the trapezoidal rule (mg*h/L)."""
    return float(np.trapezoid(res[column], res["time"]))


def total_mass(res, Vc=60.0, Vp=200.0):
    """Amount of drug in every box at every time point (mg). Should stay constant."""
    return res["[A_gut]"] + res["[C]"] * Vc + res["[Cp]"] * Vp + res["[A_elim]"]


def export_sbml(path=ROOT / "models" / "berberine_2cmt.xml"):
    """Write the base model as SBML and return the path."""
    r = te.loada(base_antimony())
    Path(path).write_text(r.getSBML())
    return path
