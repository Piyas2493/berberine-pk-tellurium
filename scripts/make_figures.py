"""Regenerate every figure in figures/ and the SBML export. Run from the repo root:

    python scripts/make_figures.py
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import pk_model as pk  # noqa: E402

FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)


def style(ax, title, ylabel):
    ax.set_title(title)
    ax.set_xlabel("Time (h)")
    ax.set_ylabel(ylabel)
    ax.spines[["top", "right"]].set_visible(False)


# 1. single dose
res = pk.simulate(t_end=24, points=2401)
fig, ax = plt.subplots(figsize=(7, 3.8))
ax.plot(res["time"], res["[C]"] * 1000, label="Central (C)")
ax.plot(res["time"], res["[Cp]"] * 1000, label="Peripheral (Cp)")
style(ax, "Single 500 mg oral dose", "Concentration (ug/L)")
ax.legend(frameon=False)
fig.tight_layout(); fig.savefig(FIG / "single_dose.png", dpi=150); plt.close(fig)

# 2. repeated dosing
res = pk.simulate(doses=((0, 500), (8, 500), (16, 500)), t_end=24, points=2401)
fig, ax = plt.subplots(figsize=(7, 3.8))
ax.plot(res["time"], res["[C]"] * 1000)
for t in (8, 16):
    ax.axvline(t, ls=":", color="grey", lw=0.8)
style(ax, "500 mg every 8 h (problem 01)", "Central concentration (ug/L)")
fig.tight_layout(); fig.savefig(FIG / "repeated_dosing.png", dpi=150); plt.close(fig)

# 3. linear vs saturable elimination
fig, ax = plt.subplots(figsize=(7, 3.8))
for dose in (500, 1000):
    lin = pk.simulate(doses=((0, dose),), t_end=48, points=4801)
    sat = pk.simulate(doses=((0, dose),), t_end=48, points=4801, elimination="saturable")
    ax.plot(lin["time"], lin["[C]"] * 1000, ls="--", label=f"{dose} mg, linear")
    ax.plot(sat["time"], sat["[C]"] * 1000, label=f"{dose} mg, saturable")
style(ax, "Linear vs saturable elimination (problem 03)", "Central concentration (ug/L)")
ax.legend(frameon=False)
fig.tight_layout(); fig.savefig(FIG / "linear_vs_saturable.png", dpi=150); plt.close(fig)

print("SBML written to", pk.export_sbml())
print("Figures written to", FIG)
