"""Offline annual PIG surveys from the frozen 82-year synthetic experiment.

Only the four observation datasets and their metadata go to the solver.
Keep the JSON audit (including the added surveys' seed) outside its inputs.
"""
import argparse
import json
import os
from pathlib import Path
import tempfile

import h5py
import numpy as np

if __package__:
    from .prepare_pig_melt_experiment import checked, digest
else:
    from prepare_pig_melt_experiment import checked, digest


# Input identities recorded in docs/paper/evidence/pig-background-physics.csv.
OBS_SHA256 = "49678f2217bb24abdfd516af4b7682f32513c02d4bf7d3a7501d1ac4b6b25867"
TRUTH_SHA256 = "b043c19f4d3b9600e3a85f8e69270489d4111f992573c71cccb21acc26cf5e19"
NODES = 54123
FIELDS = ["h", "u", "v", "s", "basal_melt_field"]
SEED = 20261229


def _annual(source, state, target, seed):
    years = np.arange(15, 66)
    indices = years * 20
    size = len(FIELDS) * NODES
    surface = slice(3 * NODES, 4 * NODES)
    if (state.shape != (size, 1641)
            or source["hu_obs"].shape != (size, 26) or source["R"].shape != (26, size)
            or not np.array_equal(source["obs_index"][:], indices[::2])
            or not np.allclose(source["obs_t"][:], years[::2], rtol=0, atol=1e-10)
            or json.loads(source.attrs["observed_field_layout"]) != FIELDS
            or json.loads(source.attrs["observed_fields"]) != ["s"]
            or source.attrs["R_quantity"] != "standard_deviation"
            or source.attrs["R_layout"] != "observations_by_state"):
        raise ValueError("unexpected PIG survey layout or schedule")

    values = np.full((size, len(years)), np.nan, dtype=source["hu_obs"].dtype)
    errors = np.full(values.T.shape, np.nan, dtype=source["R"].dtype)
    values[:, ::2] = source["hu_obs"][:]
    errors[::2] = source["R"][:]
    sigma = errors[0, surface]
    if (not np.isfinite(values[surface, ::2]).all()
            or np.count_nonzero(~np.isnan(values)) != 26 * NODES
            or not np.all(errors[::2, surface] == 0.1)):
        raise ValueError("expected complete surface-only surveys with 0.1 m standard deviation")

    # A stream per added year makes the draws independent of loop order,
    # filter, ensemble seed and rank count. No new draw at a shared date.
    for j in range(1, len(years), 2):
        rng = np.random.Generator(np.random.PCG64([seed, int(years[j])]))
        values[surface, j] = state[surface, indices[j]] + rng.normal(0., sigma, NODES)
        errors[j, surface] = sigma
    if not np.isfinite(values[surface]).all():
        raise ValueError("nonfinite surface in newly generated surveys")

    times = years.astype(source["obs_t"].dtype)
    times[::2] = source["obs_t"][:]
    target.attrs.update(source.attrs)
    target.create_dataset("obs_t", data=times)
    target.create_dataset("obs_index", data=indices, dtype=source["obs_index"].dtype)
    for name, data in (("hu_obs", values), ("R", errors)):
        target.create_dataset(name, data=data, compression="gzip", compression_opts=1, shuffle=True)


def build(observations, truth, output, seed=SEED):
    """Check the frozen pair, then atomically publish a new observation file."""
    observations, truth, output = map(Path, (observations, truth, output))
    if output.exists() or output.is_symlink():
        raise FileExistsError(output)
    checked(observations, OBS_SHA256)
    checked(truth, TRUTH_SHA256)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=output.parent, delete=False) as stream:
        staging = Path(stream.name)
    try:
        with h5py.File(observations, "r") as source, h5py.File(truth, "r") as reference:
            with h5py.File(staging, "w") as target:
                _annual(source, reference["true_state"], target, seed)
        checksum = digest(staging)
        os.link(staging, output)  # Never replace another job's completed survey.
    finally:
        staging.unlink()
    return dict(output=str(output), sha256=checksum, observations_sha256=OBS_SHA256,
                truth_sha256=TRUTH_SHA256, seed=seed, rng="PCG64([seed, year])",
                numpy_version=np.__version__, surface_std_m=0.1,
                retained_years=list(range(15, 66, 2)), added_years=list(range(16, 65, 2)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--observations", type=Path, required=True)
    parser.add_argument("--truth", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=SEED)
    print(json.dumps(build(**vars(parser.parse_args())), sort_keys=True))
