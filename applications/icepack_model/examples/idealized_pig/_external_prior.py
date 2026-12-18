"""Validate a pinned, external initial ensemble for the idealized PIG adapter.

This helper only validates an immutable input: it neither creates an ensemble
nor resumes or mutates one. The caller must protect the paths before output
cleanup, use native restore to check the current mesh/layout fingerprint, then
verify model-specific h/s/bed and diagnostic-velocity consistency before the
first forecast. Repeat the validation after loading to detect input changes.
"""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path
from typing import Mapping

import h5py
import numpy as np

from ICESEE.src.parallelization.distributed_checkpoint import validate_distributed_checkpoint

SCHEMA = "icesee-pig-initial-prior-v1"
FIELDS = ("h", "u", "v", "s", "basal_melt_field")
INPUTS = ("mesh", "bed", "surface_mass_balance")
_SHA256 = re.compile(r"^[0-9a-f]{64}$")
_FINGERPRINT = re.compile(r"^coords-sha256:[0-9a-f]{32}$")


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _digest(value, name):
    if not isinstance(value, str) or _SHA256.fullmatch(value) is None:
        raise ValueError(f"{name} must be a lowercase SHA-256 digest")
    return value


def _expected_mapping(value, keys, name, *, hashes=False):
    if not isinstance(value, Mapping) or set(value) != set(keys):
        raise ValueError(f"{name} must explicitly contain exactly {list(keys)}")
    out = {}
    for key in keys:
        item = value[key]
        if hashes:
            out[key] = _digest(item, f"{name}.{key}")
        elif not isinstance(item, str) or not item.strip():
            raise ValueError(f"{name}.{key} must be a nonempty string")
        else:
            out[key] = item
    return out


def validate_external_initial_prior(checkpoint_path, provenance_path, *,
                                    expected_provenance_sha256, number_of_members,
                                    field_units, physical_input_sha256,
                                    reference_time, calendar, h_floor, melt_bounds,
                                    chunk_rows=65536):
    """Validate a time-zero PIG ensemble against independently supplied identity.

    ``expected_provenance_sha256`` must be pinned independently of the prior
    files. ``physical_input_sha256`` maps mesh, bed and surface_mass_balance to
    hashes computed from the current physical inputs, not copied from the prior
    provenance. ``reference_time`` and ``calendar`` are nonempty exact-match
    strings. ``field_units`` defines units expected by the current model.

    The caller must check that checkpoint and provenance paths cannot overlap
    the fresh output *before* output cleanup, require current adapter fingerprint
    compatibility on native restore, independently check model-specific physical
    consistency, and protect the files against changes between validation and
    restore. This check does not prove an uncertainty prior is well calibrated.
    """
    checkpoint = Path(checkpoint_path).resolve(strict=True)
    provenance = Path(provenance_path).resolve(strict=True)
    if not checkpoint.is_dir() or not provenance.is_file():
        raise ValueError("initial prior checkpoint directory and provenance file are required")
    wanted = _digest(expected_provenance_sha256, "expected_provenance_sha256")
    provenance_bytes = provenance.read_bytes()
    if hashlib.sha256(provenance_bytes).hexdigest() != wanted:
        raise ValueError("prior provenance hash does not match the independently pinned value")
    units = _expected_mapping(field_units, FIELDS, "field_units")
    inputs = _expected_mapping(physical_input_sha256, INPUTS, "physical_input_sha256", hashes=True)
    if not isinstance(reference_time, str) or not reference_time.strip() or not isinstance(calendar, str) or not calendar.strip():
        raise ValueError("reference_time and calendar must be explicit nonempty strings")
    if isinstance(number_of_members, bool) or int(number_of_members) != number_of_members or int(number_of_members) < 2:
        raise ValueError("initial prior requires at least two members")
    floor = float(h_floor)
    if not np.isfinite(floor) or floor <= 0:
        raise ValueError("initial thickness floor must be finite and positive")
    if not isinstance(melt_bounds, (tuple, list)) or len(melt_bounds) != 2:
        raise ValueError("initial basal-melt bounds must be an explicit [lower, upper] pair")
    lo, hi = map(float, melt_bounds)
    if not np.isfinite([lo, hi]).all() or lo < 0 or hi <= lo:
        raise ValueError("initial basal-melt bounds must be finite, nonnegative and ordered")
    if isinstance(chunk_rows, bool) or int(chunk_rows) != chunk_rows or int(chunk_rows) < 1:
        raise ValueError("chunk_rows must be a positive integer")

    data = json.loads(provenance_bytes)
    if not isinstance(data, dict) or data.get("schema") != SCHEMA:
        raise ValueError("unsupported or missing initial prior provenance schema")
    source = data.get("source")
    if not isinstance(source, Mapping) or not isinstance(source.get("id"), str) or not source["id"].strip() or not isinstance(source.get("description"), str) or not source["description"].strip():
        raise ValueError("initial prior requires a nonempty source id and description")
    if data.get("field_units") != units or data.get("physical_input_sha256") != inputs:
        raise ValueError("prior field units or physical input identities do not match this model")
    if data.get("reference_time") != reference_time or data.get("calendar") != calendar:
        raise ValueError("prior reference time or calendar does not match this run")

    manifest_path = checkpoint / "manifest.json"
    if manifest_path.is_symlink() or not manifest_path.is_file():
        raise ValueError("initial prior manifest must be a regular non-symlink file")
    manifest_hash = sha256_file(manifest_path)
    if manifest_hash != _digest(data.get("manifest_sha256"), "manifest_sha256"):
        raise ValueError("initial prior manifest hash mismatch")
    manifest = validate_distributed_checkpoint(checkpoint, number_of_members=int(number_of_members), deep=True)
    if sha256_file(manifest_path) != manifest_hash:
        raise ValueError("initial prior manifest changed during validation")
    if manifest.get("format") != "icesee-distributed-block-checkpoint-v2" or manifest.get("layout_id") != "icepack-idealized-pig-v1":
        raise ValueError("initial prior must use the idealized PIG native block layout")
    if [block.get("name") for block in manifest.get("blocks", [])] != list(FIELDS):
        raise ValueError("initial prior must contain the expected ordered PIG state fields")
    sizes = [int(block["global_size"]) for block in manifest["blocks"]]
    if not sizes or sizes[0] <= 0 or any(size != sizes[0] for size in sizes):
        raise ValueError("initial prior requires equally sized PIG nodal blocks")
    expected_blocks = [dict(name=name, global_offset=i * sizes[0], global_size=sizes[0])
                       for i, name in enumerate(FIELDS)]
    if manifest["blocks"] != expected_blocks or int(manifest["global_size"]) != len(FIELDS) * sizes[0]:
        raise ValueError("initial prior block offsets or global size are inconsistent")
    meta = manifest.get("metadata", {})
    if (manifest.get("timestep") != 0 or meta.get("checkpoint_role") != "initial"
            or meta.get("completed_step") != -1 or meta.get("next_step") != 0
            or meta.get("analysis_events_completed") != 0 or meta.get("did_analysis") is not False
            or meta.get("model_time") != 0.0):
        raise ValueError("initial prior must be an explicit pre-forecast time-zero checkpoint")
    if not isinstance(manifest.get("run_id"), str) or not manifest["run_id"] or data.get("source_run_id") != manifest["run_id"]:
        raise ValueError("initial prior source run identity is missing or mismatched")
    shards = manifest["shards"]
    expected_hashes = data.get("shard_sha256")
    if not isinstance(expected_hashes, dict) or set(expected_hashes) != {s["file"] for s in shards}:
        raise ValueError("initial prior provenance must hash exactly every checkpoint shard")
    for shard in shards:
        name = shard["file"]
        if not isinstance(shard.get("layout_fingerprint"), str) or _FINGERPRINT.fullmatch(shard["layout_fingerprint"]) is None:
            raise ValueError("every initial prior shard requires a PIG coordinate fingerprint")
        path = checkpoint / name
        if path.is_symlink() or not path.is_file():
            raise ValueError(f"prior shard must be a regular non-symlink file: {name}")
        if sha256_file(path) != _digest(expected_hashes[name], f"shard_sha256.{name}"):
            raise ValueError(f"initial prior shard hash mismatch: {name}")
        with h5py.File(path, "r") as handle:
            if (handle.attrs.get("run_id") != manifest["run_id"]
                    or handle.attrs.get("layout_id") != manifest["layout_id"]
                    or int(handle.attrs.get("global_size", -1)) != int(manifest["global_size"])):
                raise ValueError(f"prior shard identity disagrees with manifest: {name}")
            for member in shard["member_ids"]:
                group_name = f"member_{int(member)}"
                if not isinstance(handle.get(group_name, getlink=True), h5py.HardLink):
                    raise ValueError("prior member groups must be internal HDF5 hard links")
                group = handle[group_name]
                for field in FIELDS:
                    if not isinstance(group.get(field, getlink=True), h5py.HardLink):
                        raise ValueError("prior field datasets must be internal HDF5 hard links")
                    dataset = group[field]
                    # Hard links alone do not guarantee that the dataset's raw
                    # bytes live in the hashed shard: HDF5 virtual datasets and
                    # external storage can resolve data from other files.
                    if dataset.is_virtual or dataset.id.get_create_plist().get_external_count():
                        raise ValueError("prior field datasets must store their data inside the hashed shard")
                    if dataset.dtype.kind != "f":
                        raise ValueError(f"prior field {field} must have a real floating-point dtype")
                    for offset in range(0, dataset.shape[0], int(chunk_rows)):
                        values = np.asarray(dataset[offset:offset + int(chunk_rows)])
                        if not np.isfinite(values).all():
                            raise ValueError(f"nonfinite prior field {field} for member {member}")
                        if field == "h" and np.any(values < floor):
                            raise ValueError(f"prior thickness below floor for member {member}")
                        if field == "basal_melt_field" and (np.any(values < lo) or np.any(values > hi)):
                            raise ValueError(f"prior basal melt outside configured bounds for member {member}")
        if sha256_file(path) != expected_hashes[name]:
            raise ValueError(f"initial prior shard changed during validation: {name}")
    if sha256_file(manifest_path) != manifest_hash or sha256_file(provenance) != wanted:
        raise ValueError("initial prior manifest or provenance changed during validation")
    return {"schema": SCHEMA, "checkpoint": str(checkpoint), "provenance": str(provenance),
            "provenance_sha256": wanted, "manifest_sha256": manifest_hash,
            "source": dict(source), "source_run_id": manifest["run_id"],
            "reference_time": reference_time, "calendar": calendar,
            "number_of_members": int(number_of_members), "field_units": units,
            "physical_input_sha256": inputs, "geometry_balance_checked": False,
            "velocity_balance_checked": False}


def main():
    """Validate using an independently prepared JSON expected-identity file."""
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkpoint", help="native pre-forecast checkpoint directory")
    parser.add_argument("provenance", help="separately pinned prior provenance JSON")
    parser.add_argument("expected_identity", help="JSON with independent model identity and bounds")
    args = parser.parse_args()
    expected = json.loads(Path(args.expected_identity).read_text())
    if not isinstance(expected, dict):
        raise ValueError("expected identity must be a JSON object")
    result = validate_external_initial_prior(args.checkpoint, args.provenance, **expected)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
