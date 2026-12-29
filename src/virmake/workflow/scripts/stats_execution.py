"""Publish STATS tables with observed producer-runtime evidence."""

import csv
import platform
import shutil
import tempfile
from pathlib import Path

import pandas as pd

from assembly_provenance import write_json
from publish_identification import publish_files


def check_path(path):
    for ancestor in path.parents:
        if ancestor.is_symlink():
            raise ValueError(f"directory symlink is unsupported: {ancestor}")
        if ancestor.exists() and not ancestor.is_dir():
            raise ValueError(f"expected directory: {ancestor}")
    if path.is_symlink():
        raise ValueError(f"publication over symlink is unsupported: {path}")
    if path.exists() and not path.is_file():
        raise ValueError(f"expected publication file: {path}")


def validate_table(path, key):
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames
        if (
            not columns
            or any(not column for column in columns)
            or len(columns) != len(set(columns))
            or key not in columns
        ):
            raise ValueError(f"{path}: invalid statistics header")

        seen = set()
        count = 0
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{path}:{reader.line_num}: invalid row width")
            identity = row[key]
            if not identity or identity in seen:
                raise ValueError(
                    f"{path}:{reader.line_num}: empty or duplicate {key}"
                )
            seen.add(identity)
            count += 1

    return {"row_count": count, "columns": columns}


def publish_stats_table(table, destination, evidence, *, key, producer):
    destination = Path(destination).absolute()
    evidence = Path(evidence).absolute()
    for path in (destination, evidence):
        check_path(path)

    if (
        destination == evidence
        or destination in evidence.parents
        or evidence in destination.parents
    ):
        raise ValueError("statistics table and evidence destinations overlap")

    destination.parent.mkdir(parents=True, exist_ok=True)
    evidence.parent.mkdir(parents=True, exist_ok=True)

    # A new attempt must not leave prior successful evidence in place.
    evidence.unlink(missing_ok=True)

    scratch = Path(tempfile.mkdtemp(
        dir=destination.parent,
        prefix=f".{destination.name}.work.",
    ))
    staged_table = scratch / destination.name
    staged_evidence = scratch / "execution.json"

    # No finally cleanup: failed serialization/validation/publication retains
    # this attempt's scratch for diagnosis.
    table.to_csv(staged_table, sep="\t", index=False)
    summary = validate_table(staged_table, key)

    write_json(staged_evidence, {
        "schema_version": "1.0",
        "status": "completed",
        "producer": producer,
        "runtime": {
            "python": platform.python_version(),
            "pandas": pd.__version__,
        },
        "output": {
            "path": str(destination),
            **summary,
        },
        "publication": {
            "atomicity": "per_file_not_table_and_evidence_transaction",
            "failed_scratch": "retained",
        },
    })

    # Evidence is installed after the validated scientific table.
    publish_files(
        [
            (staged_table, destination),
            (staged_evidence, evidence),
        ],
        required_nonempty=[staged_table, staged_evidence],
    )
    shutil.rmtree(scratch)
