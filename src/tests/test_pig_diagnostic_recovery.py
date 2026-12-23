from types import SimpleNamespace

import numpy as np
import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig._diagnostic_recovery import solve_velocity


class Field:
    def __init__(self, value):
        self.dat = SimpleNamespace(data_ro=np.array([value]))

    def copy(self, deepcopy):
        assert deepcopy
        return Field(self.dat.data_ro[0])


def test_retry_preserves_inputs_and_convergence_tolerances():
    log = []
    original = {"velocity": Field(3.), "surface": object(), "beta": object()}

    def fail(**kw):
        assert kw["velocity"].dat.data_ro[0] == 3
        kw["velocity"].dat.data_ro[:] = 999
        raise ArithmeticError("limit")

    def finish(**kw):
        assert kw["velocity"].dat.data_ro[0] == 3
        for k in ("surface", "beta"):
            assert kw[k] is original[k]
        return Field(5.)

    def build(params):
        assert params["snes_max_it"] == 150
        assert not any("tol" in k for k in params)
        return SimpleNamespace(diagnostic_solve=finish if "snes_linesearch_type" in params else fail)

    result, retries = solve_velocity(SimpleNamespace(diagnostic_solve=fail), build,
                                    ArithmeticError, original, recover=True, report=log.append)
    assert retries == 2 and result.dat.data_ro[0] == 5
    assert original["velocity"].dat.data_ro[0] == 3
    assert [e["status"] for e in log] == ["rejected", "rejected", "converged"]


@pytest.mark.parametrize("recover, count", [(False, 1), (True, 4)])
def test_unresolved_velocity_failure_propagates(recover, count):
    attempts = []
    def solve(**kw):
        attempts.append(kw)
        raise ArithmeticError("limit")

    solver = SimpleNamespace(diagnostic_solve=solve)
    with pytest.raises(ArithmeticError):
        solve_velocity(solver, lambda p: solver, ArithmeticError, {"velocity": Field(1.)},
                       recover=recover, report=lambda event: None)
    assert len(attempts) == count
    solver.diagnostic_solve = lambda **kw: Field(np.nan)
    with pytest.raises(FloatingPointError):
        solve_velocity(solver, lambda p: solver, ArithmeticError, {"velocity": Field(1.)},
                       recover=recover, report=lambda event: None)
