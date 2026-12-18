"""External PIG initial prior requires independently pinned identity and bounds."""
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import h5py
import numpy as np
import pytest

from ICESEE.src.parallelization.distributed_adapter import DistributedBlockStateLayout, DistributedStateBlockLayout
from ICESEE.src.parallelization.distributed_checkpoint import save_distributed_checkpoint
from ICESEE.src.parallelization.distributed_runtime import LocalMemberEnsemble
from ICESEE.applications.icepack_model.examples.idealized_pig._external_prior import (
    FIELDS, SCHEMA, sha256_file, validate_external_initial_prior,
)


class Comm:
    def allgather(self, x): return [x]
    def gather(self, x, root=0): return [x]
    def bcast(self, x, root=0): return x
    def Barrier(self): pass


@pytest.fixture
def prior(tmp_path):
    layout = DistributedBlockStateLayout(tuple(
        DistributedStateBlockLayout(name, i * 2, 2, 0, 2) for i, name in enumerate(FIELDS)
    ), layout_id="icepack-idealized-pig-v1")
    state = LocalMemberEnsemble(layout, {
        0: np.array([30., 31., 2., 3., 4., 5., 60., 61., 0., 5.]),
        1: np.array([31., 32., 2., 4., 4., 6., 61., 62., 1., 6.]),
    })
    comm = Comm()
    topo = SimpleNamespace(world=comm, spatial_comm=comm, world_rank=0,
                           ensemble_groups=1, ensemble_slot=0, spatial_ranks=1)
    meta = dict(checkpoint_role="initial", completed_step=-1, next_step=0,
                did_analysis=False, analysis_events_completed=0, model_time=0.)
    saved = save_distributed_checkpoint(tmp_path / "prior", 0, state, topo,
        run_id="source-prior", metadata=meta, layout_fingerprint="coords-sha256:" + "a" * 32)
    path = saved.path
    manifest = json.loads((path / "manifest.json").read_text())
    units = dict(zip(FIELDS, ("m", "m/yr", "m/yr", "m", "m/yr")))
    inputs = {"mesh": "1" * 64, "bed": "2" * 64, "surface_mass_balance": "3" * 64}
    data = dict(schema=SCHEMA, source={"id":"external-assim-2026", "description":"independent prior"},
                source_run_id="source-prior", field_units=units, physical_input_sha256=inputs,
                reference_time="2026-01-01T00:00:00Z", calendar="gregorian",
                manifest_sha256=sha256_file(path / "manifest.json"),
                shard_sha256={s["file"]: sha256_file(path / s["file"]) for s in manifest["shards"]})
    provenance = tmp_path / "provenance.json"
    def save():
        provenance.write_text(json.dumps(data, sort_keys=True) + "\n")
        return sha256_file(provenance)
    expected = dict(expected_provenance_sha256=save(), number_of_members=2,
                    field_units=units.copy(), physical_input_sha256=inputs.copy(),
                    reference_time=data["reference_time"], calendar=data["calendar"],
                    h_floor=30., melt_bounds=[0.,120.], chunk_rows=1)
    return path, provenance, data, expected, save


def check(prior):
    path, provenance, data, expected, save = prior
    return validate_external_initial_prior(path, provenance, **expected)


def test_valid_prior_reports_scope_and_does_not_modify_input(prior):
    path, provenance, data, expected, save = prior
    before = {f.name: sha256_file(f) for f in path.iterdir()}
    report = check(prior)
    assert report["number_of_members"] == 2 and report["source_run_id"] == "source-prior"
    assert report["geometry_balance_checked"] is False and report["velocity_balance_checked"] is False
    assert before == {f.name: sha256_file(f) for f in path.iterdir()}


@pytest.mark.parametrize("key,value", [
    ("field_units", {"h":"m"}), ("physical_input_sha256", {"mesh":"1"*64}),
    ("calendar", "360_day"), ("reference_time", "2027-01-01"),
    ("source_run_id", "other"), ("schema", "unknown"), ("source", {}),
    ("shard_sha256", {}),
])
def test_identity_and_required_provenance_are_enforced(prior, key, value):
    _, _, data, expected, save = prior
    data[key] = value
    expected["expected_provenance_sha256"] = save()
    with pytest.raises(ValueError): check(prior)


def test_unpinned_or_tampered_provenance_refused(prior):
    _, _, data, _, save = prior
    data["source"]["description"] = "changed"
    save()
    with pytest.raises(ValueError, match="provenance hash"): check(prior)


def test_shard_tampering_is_detected_even_when_size_unchanged(prior):
    path, _, data, _, _ = prior
    shard = path / next(iter(data["shard_sha256"]))
    with h5py.File(shard, "r+") as f: f["member_0/h"][0] = 31.
    with pytest.raises(ValueError, match="shard hash mismatch"): check(prior)


def update_shard_provenance(prior):
    path, _, data, expected, save = prior
    for shard in data["shard_sha256"]: data["shard_sha256"][shard] = sha256_file(path / shard)
    expected["expected_provenance_sha256"] = save()


@pytest.mark.parametrize("field,value,match", [
    ("h",29.,"below floor"), ("h",float("nan"),"nonfinite"),
    ("basal_melt_field",121.,"outside configured bounds"),
])
def test_finite_values_and_physical_bounds_are_checked(prior,field,value,match):
    path, _, data, _, _ = prior
    shard = path / next(iter(data["shard_sha256"]))
    with h5py.File(shard,"r+") as f: f[f"member_0/{field}"][0] = value
    update_shard_provenance(prior)
    with pytest.raises(ValueError,match=match): check(prior)


def test_wrong_member_count_is_refused(prior):
    prior[3]["number_of_members"] = 3
    with pytest.raises(ValueError,match="members"): check(prior)


def test_symlinked_shard_refused_even_with_correct_hash(prior, tmp_path):
    path, _, data, _, _ = prior
    shard = path / next(iter(data["shard_sha256"]))
    moved = tmp_path / "outside.h5"
    shard.rename(moved)
    shard.symlink_to(moved)
    with pytest.raises(ValueError,match="non-symlink"): check(prior)


def update_manifest(prior, mutate):
    path, _, data, expected, save = prior
    target = path / "manifest.json"
    manifest = json.loads(target.read_text())
    mutate(manifest)
    target.write_text(json.dumps(manifest, indent=2, sort_keys=True))
    data["manifest_sha256"] = sha256_file(target)
    expected["expected_provenance_sha256"] = save()


@pytest.mark.parametrize("mutate,match", [
    (lambda m: m["metadata"].update(checkpoint_role="restart"), "pre-forecast"),
    (lambda m: m["metadata"].update(next_step=1), "pre-forecast"),
    (lambda m: m["metadata"].update(model_time=0.05), "pre-forecast"),
    (lambda m: m["metadata"].update(analysis_events_completed=1), "pre-forecast"),
    (lambda m: m["shards"][0].pop("layout_fingerprint"), "coordinate fingerprint"),
    (lambda m: m["shards"][0].update(layout_fingerprint="coords-sha256:"+"g"*32), "coordinate fingerprint"),
    (lambda m: m["blocks"][1].update(global_offset=10), "block offsets"),
])
def test_initial_timing_layout_and_fingerprint_are_required(prior, mutate, match):
    update_manifest(prior, mutate)
    with pytest.raises(ValueError, match=match): check(prior)


def test_incomplete_checkpoint_refused(prior):
    from ICESEE.src.parallelization.distributed_checkpoint import CheckpointValidationError
    update_manifest(prior, lambda m: m.update(complete=False))
    with pytest.raises(CheckpointValidationError, match="complete"): check(prior)


def test_external_hdf5_links_are_refused(prior, tmp_path):
    path, _, data, _, _ = prior
    shard = path / next(iter(data["shard_sha256"]))
    outside = tmp_path / "external.h5"
    with h5py.File(outside, "w") as f: f.create_dataset("x", data=[30.,31.])
    with h5py.File(shard, "r+") as f:
        del f["member_0/h"]
        f["member_0/h"] = h5py.ExternalLink(str(outside), "/x")
    # HDF5 metadata changed the file size; update the checkpoint manifest and pin
    # so the independent link check, rather than a stale size/hash, must refuse.
    def size(m): m["shards"][0]["nbytes"] = shard.stat().st_size
    update_manifest(prior, size)
    update_shard_provenance(prior)
    with pytest.raises(ValueError, match="internal HDF5 hard links"): check(prior)


@pytest.mark.parametrize("storage", ["virtual", "external"])
def test_field_data_must_be_in_hashed_shard(prior, tmp_path, storage):
    path, _, data, _, _ = prior
    shard = path / next(iter(data["shard_sha256"]))
    outside = tmp_path / "unhashed-data"
    with h5py.File(shard, "r+") as f:
        del f["member_0/h"]
        if storage == "virtual":
            with h5py.File(outside, "w") as external_file:
                external_file.create_dataset("h", data=[30., 31.])
            layout = h5py.VirtualLayout(shape=(2,), dtype="f8")
            layout[:] = h5py.VirtualSource(str(outside), "h", shape=(2,))
            f["member_0"].create_virtual_dataset("h", layout)
        else:
            f["member_0"].create_dataset(
                "h", data=[30., 31.], external=[(str(outside), 0, h5py.h5f.UNLIMITED)]
            )
    update_manifest(prior, lambda m: m["shards"][0].update(nbytes=shard.stat().st_size))
    update_shard_provenance(prior)
    with pytest.raises(ValueError, match="inside the hashed shard"):
        check(prior)


def test_cli_uses_independent_identity_and_emits_audit(prior, tmp_path):
    import subprocess
    import sys
    path, provenance, _, expected, _ = prior
    identity = tmp_path / "expected.json"
    identity.write_text(json.dumps(expected))
    output = subprocess.check_output([
        sys.executable, "-m",
        "ICESEE.applications.icepack_model.examples.idealized_pig._external_prior",
        str(path), str(provenance), str(identity),
    ], text=True)
    audit = json.loads(output)
    assert audit["number_of_members"] == 2
    assert audit["geometry_balance_checked"] is False
    assert audit["provenance_sha256"] == expected["expected_provenance_sha256"]
