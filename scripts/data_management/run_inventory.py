"""Read-only inventory of run sizes and recorded dependencies; never deletes files."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import re

PATH_TOKEN = re.compile(r"(?:/|\~/)[^\s\x00\"\'<>|,;\[\]{}()]+")
TEXT_SUFFIXES = {".json", ".yaml", ".yml", ".txt", ".log", ".out", ".sbatch", ".sh"}


def inventory(root):
    root = Path(root).resolve(strict=True)
    runs = {
        path.name: dict(
            path=str(path),
            logical_bytes=0,
            allocated_bytes=0,
            files=0,
            symlinks=[],
            references=[],
            referenced_by=[],
            exit_statuses={},
            warnings=[],
        )
        for path in sorted(root.iterdir())
        if path.is_dir() and not path.is_symlink()
    }

    def owner(path):
        try:
            name = Path(os.path.abspath(path)).relative_to(root).parts[0]
            return name if name in runs else None
        except (ValueError, IndexError):
            return None

    def record(source, target, evidence):
        target = Path(os.path.abspath(os.path.expanduser(target)))
        entry = dict(target=str(target), evidence=str(evidence), exists=target.exists())
        if entry not in runs[source]["references"]:
            runs[source]["references"].append(entry)
        destination = owner(target)
        if (
            destination is not None
            and destination != source
            and source not in runs[destination]["referenced_by"]
        ):
            runs[destination]["referenced_by"].append(source)

    for name, run in runs.items():
        for directory, dirs, files in os.walk(run["path"], followlinks=False):
            for item in dirs + files:
                path = Path(directory) / item
                try:
                    stat = path.lstat()
                    if path.is_symlink():
                        target = path.resolve(strict=False)
                        run["symlinks"].append(
                            dict(
                                path=str(path),
                                target=str(target),
                                exists=target.exists(),
                            )
                        )
                        record(name, target, path)
                        # Keep both the immediate dependency and the final symlink target.
                        record(name, path.parent / os.readlink(path), path)
                        continue
                    if path.is_dir():
                        continue
                    run["files"] += 1
                    run["logical_bytes"] += stat.st_size
                    run["allocated_bytes"] += getattr(stat, "st_blocks", 0) * 512
                    if path.name == "exit-status":
                        run["exit_statuses"][str(path)] = path.read_text().strip()[:128]
                    if (
                        path.suffix.lower() in TEXT_SUFFIXES
                        and stat.st_size <= 2 * 1024 * 1024
                    ):
                        text = path.read_text(errors="replace")
                        for token in PATH_TOKEN.findall(text):
                            record(name, token.rstrip(".:"), path)
                    elif path.suffix.lower() in TEXT_SUFFIXES:
                        run["warnings"].append(
                            f"Not scanned: text file over 2 MiB: {path}"
                        )
                except OSError as exc:
                    run["warnings"].append(f"Cannot inspect {path}: {exc}")
        run["classification"] = (
            "retain: referenced by another run"
            if run["referenced_by"]
            else "review before archiving"
        )
    # Incoming references can be discovered after the referenced run was scanned.
    for run in runs.values():
        if run["referenced_by"]:
            run["classification"] = "retain: referenced by another run"
    return dict(
        root=str(root),
        read_only=True,
        runs=list(runs.values()),
        limits=[
            "No deletion or movement is authorized by this report.",
            "Dependencies outside this root, notebooks, binary files and scheduler state are not exhaustively scanned.",
            "HDF5 external links/VDS sources and relative paths in text require separate review.",
            "A zero exit status alone does not establish scientific correctness.",
        ],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", help="pace_runs or another run-parent directory")
    args = parser.parse_args()
    print(json.dumps(inventory(args.root), indent=2))


if __name__ == "__main__":
    main()
