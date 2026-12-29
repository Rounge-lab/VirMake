"""Compare selected inStrain profiles or publish explicit empty-selection evidence.

No native comparison table is fabricated for an empty selection.
Failed execution/publication scratch is retained.
"""

import argparse
import gzip
import shutil
import subprocess
from pathlib import Path
import json

from assembly_provenance import write_json
from cohort_state import read_cohort_state
from publish_mapping import validate_protected_inputs
from run_mapping_index import (
    check_directory,
    contains,
    publish_directory,
)


TABLE = "output/comparison_comparisonsTable.tsv"


def run(args):
    workdir = args.workdir.absolute()
    destination = args.destination.absolute()
    profiles = [path.absolute() for path in args.profile]
    selection_path = args.selection_record.absolute()
    cohort_path = args.cohort_state.absolute()

    for path in (
        workdir,
        destination,
        *profiles,
        selection_path,
        cohort_path,
    ):
        if ".." in path.parts:
            raise ValueError(f"path traversal is unsupported: {path}")

    check_directory(workdir)
    check_directory(destination)

    work = workdir.resolve()
    retained = destination.resolve()
    if contains(work, retained) or contains(retained, work):
        raise ValueError("comparison destination overlaps scratch")

    validate_protected_inputs(
        workdir,
        [destination],
        [*profiles, selection_path, cohort_path],
    )

    if len(profiles) != len({path.resolve() for path in profiles}):
        raise ValueError("duplicate comparison profile")
    for path in profiles:
        check_directory(path)
        if not path.is_dir():
            raise ValueError(f"missing comparison profile: {path}")

    if args.threads < 1:
        raise ValueError("threads must be positive")

    cohort = read_cohort_state(cohort_path)
    selection = json.loads(selection_path.read_text(encoding="utf-8"))

    if not isinstance(selection, dict):
        raise ValueError("expected coverage selection evidence object")

    expected_status = (
        "skipped_empty" if cohort["state"] == "empty" else "completed"
    )
    if (
        selection.get("schema_version") != "1.0"
        or selection.get("status") != expected_status
    ):
        raise ValueError("coverage evidence disagrees with cohort state")

    selection_inputs = selection.get("inputs")
    if not isinstance(selection_inputs, dict):
        raise ValueError("missing coverage input evidence")

    recorded_cohort = selection_inputs.get("cohort_state")
    if (
        not isinstance(recorded_cohort, str)
        or not recorded_cohort
        or Path(recorded_cohort).resolve() != cohort_path.resolve()
    ):
        raise ValueError("coverage cohort identity mismatch")

    if cohort["state"] == "empty":
        if selection.get("reason") != "empty_votu_reference":
            raise ValueError("invalid empty-reference coverage evidence")
        if profiles:
            raise ValueError("profiles supplied for an empty reference")

    # Geometry is checked before invalidating prior completion evidence.
    (destination / "execution.json").unlink(missing_ok=True)

    if workdir.exists():
        shutil.rmtree(workdir)
    workdir.mkdir(parents=True)

    # Keep the native basename 'comparison': inStrain uses the output
    # directory name when naming its result tables.
    native = workdir / "comparison"

    if profiles:
        command = [
            "inStrain", "compare",
            "--force_compress",
            "-i", *(str(path) for path in profiles),
            "-o", str(native),
            "-p", str(args.threads),
        ]
        subprocess.run(command, check=True)

        table = native / TABLE
        compressed = Path(str(table) + ".gz")
        if not compressed.is_file():
            raise ValueError(
                f"missing compressed comparison table: {compressed}"
            )

        with gzip.open(compressed, "rb") as source:
            with table.open("wb") as target:
                shutil.copyfileobj(source, target)
        compressed.unlink()

        if not table.is_file() or table.stat().st_size == 0:
            raise ValueError(f"missing or empty comparison table: {table}")

        execution = {
            "status": "completed",
            "reason": None,
            "command": command,
            "returncode": 0,
        }
        artifacts = [{"path": TABLE}]

    else:
        native.mkdir()
        execution = {
            "status": "skipped_empty",
            "reason": "no_profiles_selected",
            "command": None,
            "returncode": None,
        }
        artifacts = []

    write_json(native / "execution.json", {
        "schema_version": "1.0",
        "operation": "instrain_compare",
        "inputs": {
            "profiles": [str(path) for path in profiles],
            "selection_record": str(args.selection_record.absolute()),
            "cohort_state": str(args.cohort_state.absolute()),
        },
        "selection_policy": "n_present > 0",
        "execution": execution,
        "artifacts": artifacts,
        "publication": {
            "stale_artifact_policy": "replace_complete_comparison_collection",
            "transaction_scope": (
                "staged directory replacement with backup/rollback"
            ),
        },
    })

    publish_directory(native, destination)

    # No failure cleanup: failed attempts retain scratch.
    shutil.rmtree(workdir)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--destination", type=Path, required=True)
    parser.add_argument("--profile", type=Path, action="append", default=[])
    parser.add_argument("--selection-record", type=Path, required=True)
    parser.add_argument("--cohort-state", type=Path, required=True)
    parser.add_argument("--threads", type=int, required=True)
    run(parser.parse_args())


if __name__ == "__main__":
    main()
