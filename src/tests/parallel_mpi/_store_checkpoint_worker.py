"""Four-rank row-store checkpoint and changed-partition restart probe."""

from __future__ import annotations

import json
from pathlib import Path
import sys
from types import SimpleNamespace

from mpi4py import MPI
import numpy as np

from ICESEE.src.parallelization.distributed_adapter import DistributedStateLayout
from ICESEE.src.parallelization.distributed_checkpoint import (
    StoredMemberRowSource,
    restore_distributed_checkpoint_to_store,
    save_distributed_checkpoint,
)
from ICESEE.src.parallelization.distributed_member_store import InstrumentedInactiveMemberStore
from ICESEE.src.parallelization.distributed_member_store_hdf5 import HDF5MemberMajorStore


def main(root: Path) -> None:
    world = MPI.COMM_WORLD
    if world.size != 4:
        raise ValueError("this checkpoint probe requires four MPI ranks")
    rank = world.rank
    slot, spatial_rank = divmod(rank, 2)
    spatial = world.Split(slot, spatial_rank)
    ensemble = world.Split(spatial_rank, slot)
    topology = SimpleNamespace(
        world=world, spatial_comm=spatial, ensemble_comm=ensemble,
        world_rank=rank, ensemble_groups=2, ensemble_slot=slot,
        spatial_ranks=2, spatial_rank=spatial_rank,
    )
    member_ids = tuple(range(slot, 4, 2))
    if rank == 0:
        root.mkdir(parents=True, exist_ok=False)
    world.Barrier()

    source_bounds = (0, 8, 17)
    start, stop = source_bounds[spatial_rank:spatial_rank + 2]
    layout = DistributedStateLayout(17, start, stop, layout_id="mpi-store-state")
    source = InstrumentedInactiveMemberStore(
        HDF5MemberMajorStore(str(root / "working-source"), rank, layout.owned_size,
                             run_id="source")
    )
    for member_id in member_ids:
        source.put(member_id, np.arange(start, stop, dtype=np.float64) + 100 * member_id)
    checkpoint = save_distributed_checkpoint(
        root / "checkpoints", 3,
        StoredMemberRowSource(layout, member_ids, source, row_chunk_size=3),
        topology, run_id="mpi-store", metadata={"Nens": 4},
    )
    if source.stats["whole_get_count"] != 0:
        raise AssertionError("checkpoint writing read a complete member")

    target_bounds = (0, 5, 17)
    start, stop = target_bounds[spatial_rank:spatial_rank + 2]
    target_layout = DistributedStateLayout(17, start, stop, layout_id="mpi-store-state")
    target = InstrumentedInactiveMemberStore(
        HDF5MemberMajorStore(str(root / "working-target"), rank,
                             target_layout.owned_size, run_id="target")
    )
    for member_id in member_ids:
        target.put(member_id, np.full(target_layout.owned_size, np.nan))
    restored = restore_distributed_checkpoint_to_store(
        checkpoint.path, target_layout, topology, target,
        number_of_members=4, expected_run_id="mpi-store", row_chunk_size=3,
    )
    target_whole_reads_before_validation = target.stats["whole_get_count"]
    if restored.timestep != 3 or target_whole_reads_before_validation != 0:
        raise AssertionError("row-store restart did not preserve its contract")
    if target.stats["row_put_count"] == 0:
        raise AssertionError("row-store restart did not write bounded rows")
    for member_id in member_ids:
        actual = target.get(member_id)
        expected = np.arange(start, stop, dtype=np.float64) + 100 * member_id
        np.testing.assert_array_equal(actual, expected)
    summary = {
        "rank": rank,
        "source_row_reads": source.stats["row_get_count"],
        "target_row_writes": target.stats["row_put_count"],
        "source_whole_reads": source.stats["whole_get_count"],
        "target_whole_reads_before_validation": target_whole_reads_before_validation,
        "target_owned_rows": target_layout.owned_size,
    }
    summaries = world.gather(summary, root=0)
    source.close()
    target.close()
    if rank == 0:
        (root / "validation.json").write_text(
            json.dumps({"passed": True, "ranks": summaries}, indent=2) + "\n"
        )
        print(json.dumps({"passed": True, "ranks": summaries}), flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
