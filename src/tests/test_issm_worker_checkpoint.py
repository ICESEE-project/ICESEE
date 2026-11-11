"""Failure gates for published native ISSM ensemble checkpoints."""

import hashlib
import json

import pytest

from ICESEE.native.issm_worker.friction_cycle import load_published_checkpoint


def _digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.fixture
def published(tmp_path):
    bundles = (tmp_path / "bundle_0", tmp_path / "bundle_1")
    for member, root in enumerate(bundles):
        root.mkdir()
        (root / "manifest.json").write_text(json.dumps({"member_id": member}))
    worker = tmp_path / "issm_worker"
    worker.write_bytes(b"pinned worker binary")
    durable = tmp_path / "durable"
    durable.mkdir()
    records = []
    for member in range(2):
        path = durable / f"color_{member}.ckpt"
        path.write_bytes(f"complete native state {member}".encode())
        records.append({"member_id": member, "file": path.name,
                        "bytes": path.stat().st_size, "sha256": _digest(path)})
    manifest = durable / "manifest.json"
    manifest.write_text(json.dumps({
        "format": "icesee-issm-two-member-native-checkpoint-probe-v1",
        "committed_analysis_cycle": 1,
        "physical_time_years": 0.6,
        "worker_sha256": _digest(worker),
        "prepared_bundle_sha256": [_digest(root / "manifest.json") for root in bundles],
        "partitions": records,
    }))
    return manifest, bundles, worker


def _load(published):
    manifest, bundles, worker = published
    return load_published_checkpoint(
        manifest, bundle_roots=bundles, worker_binary=worker,
        times={"start": 0.4, "step": 0.2},
    )


def test_complete_checkpoint_loads(published):
    checkpoint, paths = _load(published)
    assert checkpoint["committed_analysis_cycle"] == 1
    assert [path.name for path in paths] == ["color_0.ckpt", "color_1.ckpt"]


def test_interrupted_stageout_has_no_manifest(published):
    published[0].unlink()
    with pytest.raises(FileNotFoundError):
        _load(published)


def test_missing_or_corrupt_partition_is_refused(published):
    partition = published[0].parent / "color_1.ckpt"
    partition.unlink()
    with pytest.raises(ValueError, match="missing, stale, or corrupt"):
        _load(published)
    partition.write_bytes(b"wrong state same member")
    with pytest.raises(ValueError, match="missing, stale, or corrupt"):
        _load(published)


def test_stale_epoch_is_refused(published):
    manifest = published[0]
    payload = json.loads(manifest.read_text())
    payload["physical_time_years"] = 0.8
    manifest.write_text(json.dumps(payload))
    with pytest.raises(ValueError, match="physical time"):
        _load(published)


def test_wrong_build_or_member_list_is_refused(published):
    worker = published[2]
    worker.write_bytes(b"different native worker")
    with pytest.raises(ValueError, match="worker build"):
        _load(published)
    manifest = published[0]
    payload = json.loads(manifest.read_text())
    payload["worker_sha256"] = _digest(worker)
    payload["partitions"].pop()
    manifest.write_text(json.dumps(payload))
    with pytest.raises(ValueError, match="member partition"):
        _load(published)
