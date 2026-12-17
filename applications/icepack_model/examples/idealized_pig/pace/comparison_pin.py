"""Atomic common identity for paired PIG comparison launches."""
import json
import os
from pathlib import Path
import subprocess
import tempfile


def require_clean_source(source):
    status = subprocess.check_output(
        ["git", "-C", str(source), "status", "--porcelain", "--untracked-files=all"],
        text=True,
    )
    if status:
        raise ValueError("Comparison requires a clean source checkout (tracked and untracked files)")


def pin_shared_case(case, identity, *, create):
    """Publish complete JSON atomically, or validate the existing exact pin.

    Linking a completely written unique file ensures concurrent first launches
    never see a partially written pin; the link operation chooses one winner.
    """
    case = Path(case)
    target = case / "shared-run-pin.json"
    if create:
        fd, temporary = tempfile.mkstemp(prefix=".shared-run-pin-", dir=case)
        try:
            with os.fdopen(fd, "w") as stream:
                json.dump(identity, stream, sort_keys=True, indent=2)
                stream.write("\n")
                stream.flush()
                os.fsync(stream.fileno())
            try:
                os.link(temporary, target)
            except FileExistsError:
                pass
        finally:
            os.unlink(temporary)
    if not target.is_file() or target.is_symlink():
        raise ValueError("Missing or invalid shared comparison pin")
    if json.loads(target.read_text()) != identity:
        raise ValueError("Comparison source, inputs or ranks differ from the paired run")
    return target
