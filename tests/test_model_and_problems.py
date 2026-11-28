import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "problems"))

import pk_model as pk  # noqa: E402
import p01_trough, p02_auc_inf, p03_saturable  # noqa: E402

PROBLEMS = [p01_trough, p02_auc_inf, p03_saturable]


# ---------- model checks ----------

def test_mass_balance_single_dose():
    res = pk.simulate(t_end=48, points=4801)
    total = pk.total_mass(res)
    assert np.abs(total - 25.0).max() < 1e-4  # F * dose = 0.05 * 500


def test_mass_balance_repeated_doses():
    res = pk.simulate(doses=((0, 500), (8, 500), (16, 500)), t_end=24, points=2401)
    assert abs(pk.total_mass(res)[-1] - 75.0) < 1e-4


def test_no_negative_amounts():
    res = pk.simulate(t_end=48, points=4801)
    for col in ["[A_gut]", "[C]", "[Cp]", "[A_elim]"]:
        assert res[col].min() > -1e-9


def test_peak_is_early_and_positive():
    cmax, tmax = pk.cmax_tmax(pk.simulate())
    assert cmax > 0
    assert 0.5 < tmax < 3.0


def test_sbml_round_trip(tmp_path):
    import tellurium as te
    path = pk.export_sbml(tmp_path / "m.xml")
    a = te.loada(pk.base_antimony()).simulate(0, 24, 241)
    b = te.loadSBMLModel(str(path)).simulate(0, 24, 241)
    assert np.allclose(a["[C]"], b["[C]"], rtol=1e-6, atol=1e-12)


# ---------- problem checks ----------

@pytest.mark.parametrize("problem", PROBLEMS)
def test_oracle_passes_its_own_validator(problem):
    assert problem.validate(problem.oracle())


@pytest.mark.parametrize("problem", PROBLEMS)
def test_validator_rejects_known_mistakes(problem):
    for label, value in problem.WRONG_ANSWERS.items():
        assert not problem.validate(value), label


def test_p03_truncated_window_is_rejected():
    assert not p03_saturable.validate(p03_saturable.truncated_ratio(24))


def test_p03_is_clearly_nonlinear():
    assert p03_saturable.oracle() > 2.5
