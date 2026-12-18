"""Path safety for immutable reference data and fresh simulation output."""
from pathlib import Path


def validate_reference_paths(data_path, reference_path):
    if reference_path is None:
        return
    data, reference = Path(data_path).resolve(), Path(reference_path).resolve()
    if data == reference or data in reference.parents or reference in data.parents:
        raise ValueError("reference_data_path and writable data_path must be separate, non-nested directories")


def validate_immutable_input_file(data_path, input_path):
    """Protect a read-only input before the fresh-output cleanup can run.

    Both the named path and its resolved target must stay outside the output
    tree. The named-path check also protects a symlink inside that tree from
    being removed even when its target is elsewhere.
    """
    if input_path is None:
        return
    if not isinstance(input_path, (str, Path)) or not str(input_path).strip():
        raise ValueError("observation_data_file must be a nonempty path")
    import os
    output = Path(os.path.abspath(os.path.expanduser(str(data_path))))
    source = Path(os.path.abspath(os.path.expanduser(str(input_path))))
    for data, observation in ((output, source), (output.resolve(), source.resolve())):
        if observation == data or data in observation.parents:
            raise ValueError("observation_data_file must be outside the writable data_path")
    if not source.is_file():
        raise FileNotFoundError(f"observation_data_file not found: {source}")
