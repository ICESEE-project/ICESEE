"""Check the contraction operator on a saved 48-member year 53 ensemble.

Pass the directory of the completed seed 137 moderate-rtpp study as the
only argument. Run in the Icepack environment with the PIG example on
PYTHONPATH. This reuses the same balanced state on both sides of the
operator to isolate it from the analysis and physical model.
"""

import json
from pathlib import Path
import sys
from types import SimpleNamespace


def main(case):
    import firedrake as fd
    import numpy as np
    from mpi4py import MPI
    from ICESEE.applications.icepack_model.examples.idealized_pig import (
        _flotation_relaxation as policy,
        _icepack_native as native,
    )
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace.audit_melt_support import (
        geometry,
        read_run,
    )
    from ICESEE.src.parallelization.distributed_adapter import (
        DistributedBlockStateLayout,
        DistributedStateBlockLayout,
    )
    from ICESEE.src.parallelization.distributed_runtime import LocalMemberEnsemble

    report = json.loads((case / "scores-letkf.json").read_text())
    fingerprint, profile, _ = geometry(case)
    with fd.CheckpointFile(
        str(case / "inputs/extended_beta1000yrs_compact_idx20000.h5"),
        "r",
        comm=fd.COMM_SELF,
    ) as src:
        mesh = src.load_mesh()
        bed = src.load_function(mesh, "bed")
    topology = SimpleNamespace(
        world=MPI.COMM_SELF, ensemble_comm=MPI.COMM_SELF, spatial_comm=MPI.COMM_SELF
    )
    native._SHARED_CONTEXT_CACHE[id(topology)] = SimpleNamespace(
        Q=fd.FunctionSpace(mesh, "CG", 1), bed=bed
    )
    n = 54123
    layout = DistributedBlockStateLayout(
        tuple(
            DistributedStateBlockLayout(k, i * n, n, 0, n)
            for i, k in enumerate(("h", "s"))
        )
    )
    for key in ("paired_enkf", "candidate"):
        item = next(row[key] for row in report["results"] if row["year"] == 53)
        fields, _ = read_run(report["runs"][key], item, 53, fingerprint)
        ens = LocalMemberEnsemble(
            layout,
            {
                i: np.concatenate([fields[k][:, i] for k in ("h", "s")])
                for i in range(48)
            },
        )
        out = policy.contract_thickness(
            ens, ens, topology, dict(Nens=48, k=1059), 0.5, np.arange(n, 2 * n)
        )
        h = fields["h"]
        after = np.stack([out.members[i][:n] for i in range(48)], axis=1)
        p = (fields["basal_melt_field"] > 0).mean(axis=1)
        mixed = (p > 0) & (p < 1)
        assert mixed.sum() == item["current_melt_partition"]["mixed_nodes"] > 0
        np.testing.assert_allclose(
            after.mean(axis=1), h.mean(axis=1), rtol=0, atol=1e-10
        )
        before = h.std(axis=1, ddof=0)
        sd = after.std(axis=1, ddof=0)
        np.testing.assert_allclose(
            sd[mixed],
            before[mixed] * (1 - 2 * p[mixed] * (1 - p[mixed])),
            rtol=0,
            atol=1e-10,
        )
        assert sd[mixed].mean() < before[mixed].mean()
        print(
            key,
            "active disagreement nodes",
            int(mixed.sum()),
            "mean node SD before/after",
            float(before[mixed].mean()),
            float(sd[mixed].mean()),
            "max mean shift",
            float(np.max(abs(after.mean(axis=1) - h.mean(axis=1)))),
            flush=True,
        )


if __name__ == "__main__":
    # ICESEE reads its own command line when importing the native solver.
    if len(sys.argv) != 2:
        raise SystemExit("Pass the completed paired case directory")
    main(Path(sys.argv.pop(1)))
