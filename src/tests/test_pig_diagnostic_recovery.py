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


def test_fresh_icepack_solver_accepts_integer_threshold(monkeypatch, capsys, tmp_path):
    """Use a real Icepack diagnostic after a forced first rejection."""
    import sys
    from pathlib import Path
    fd = pytest.importorskip("firedrake")
    pytest.importorskip("icepack")
    example = Path(__file__).resolve().parents[2] / "applications/icepack_model/examples/idealized_pig"
    monkeypatch.syspath_prepend(str(example))
    monkeypatch.chdir(example)
    monkeypatch.setattr(sys, "argv", [sys.argv[0], "--data_path", str(tmp_path/"test-output")])
    from firedrake.exceptions import ConvergenceError
    from ICESEE.applications.icepack_model.examples.idealized_pig._diagnostic_recovery import balanced_velocity

    mesh = fd.RectangleMesh(4, 4, 4000., 4000., comm=fd.COMM_SELF)
    q = fd.FunctionSpace(mesh, "CG", 1)
    v = fd.VectorFunctionSpace(mesh, "CG", 1)
    x, y = fd.SpatialCoordinate(mesh)
    velocity = fd.Function(v).interpolate(fd.as_vector([1+.001*x, 0*y]))
    fields = dict(velocity=velocity, thickness=fd.Function(q).assign(500),
                  surface=fd.Function(q).interpolate(500-.001*x),
                  beta=fd.Function(q).assign(.25), fluidity=fd.Function(q).assign(20),
                  grounded=fd.Function(q).assign(1), floating=fd.Function(q).assign(0), uThresh=300)
    def fail(**kw):
        raise ConvergenceError("test initial rejection")
    ctx = SimpleNamespace(forward_solver=SimpleNamespace(diagnostic_solve=fail))
    opts = dict(forecast_recovery={"max_halvings": 3}, analysis_member_id=2)
    result = balanced_velocity(ctx, fields, 299, opts, fd.COMM_SELF)
    log = capsys.readouterr().out
    assert '"status": "converged"' in log and np.isfinite(result.dat.data_ro).all()
    assert fields["uThresh"] == 300
    regular = balanced_velocity(ctx, fields, 299, opts, fd.COMM_SELF)
    np.testing.assert_allclose(regular.dat.data_ro, result.dat.data_ro, atol=1e-6)
