"""Retry a rejected diagnostic velocity solve without changing the analysis."""
import json

import numpy as np


def solve_velocity(solver, build, convergence_error, fields, *, recover, report):
    """Solve the same balance equation from a clean copy on each attempt.

    Keep the imposed velocity boundary data, geometry and friction fixed.
    Do not reuse a nonlinear solver's failed iterate as a new initial state.
    """
    attempts = [None]
    if recover:
        attempts.extend([{"snes_max_it": 150},
                         {"snes_max_it": 150, "snes_linesearch_type": "bt"},
                         {"snes_max_it": 150, "snes_type": "newtontr"}])
    for i, params in enumerate(attempts):
        current = solver if params is None else build(params)
        try:
            u = current.diagnostic_solve(**dict(fields, velocity=fields["velocity"].copy(deepcopy=True)))
        except convergence_error as exc:
            if recover:
                report({"status": "rejected", "attempt": i+1, "options": params, "reason": str(exc)})
            if i == len(attempts)-1:
                raise
        else:
            if not np.isfinite(u.dat.data_ro).all():
                raise FloatingPointError("Nonfinite diagnostic velocity")
            if i:
                report({"status": "converged", "attempt": i+1, "options": params})
            return u, i


def balanced_velocity(ctx, fields, timestep, options, comm):
    from firedrake import Constant
    from firedrake.exceptions import ConvergenceError
    import icepack
    from ._icepack_model import regViscosity, schoofFriction

    # A newly constructed FlowSolver registers all fields on its first
    # solve. Icepack requires a Constant for scalar rheology parameters.
    if not hasattr(fields["uThresh"], "ufl_shape"):
        fields = dict(fields, uThresh=Constant(fields["uThresh"]))

    def build(params):
        model = icepack.models.IceStream(friction=schoofFriction, viscosity=regViscosity)
        return icepack.solvers.FlowSolver(model, dirichlet_ids=[1],
            diagnostic_solver_parameters={"max_iterations": 150, "tolerance": 1e-6, **params})

    def report(event):
        print("[ICESEE] diagnostic_recovery " + json.dumps(dict(event, timestep=int(timestep),
              member=options.get("analysis_member_id")), default=int), flush=True)

    # Only retry independent serial solves. A distributed retry requires
    # agreement on failure across all ranks of the spatial communicator.
    recover = bool(options.get("forecast_recovery")) and (comm is None or comm.Get_size() == 1)
    u, retries = solve_velocity(ctx.forward_solver, build, ConvergenceError, fields,
                                recover=recover, report=report)
    if retries:
        # Discard the failed shared context and restore normal solver settings.
        ctx.forward_solver = build({})
    return u
