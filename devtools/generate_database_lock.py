"""Generate reviewed artifact locks; never invoked during workflow execution."""

import argparse
import copy
import os
import tempfile
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import yaml
from dbmgr.definition import validate_definition
from dbmgr.identity import artifact_id
from dbmgr.loading import load_definition
from dbmgr.lockfile import validate_lockfile


def _definitions_by_name(
    definitions: Sequence[dict[str, Any]],
) -> dict[str, dict[str, Any]]:
    indexed = {}
    for definition in definitions:
        validate_definition(definition)
        specification = copy.deepcopy(definition)
        name = specification["name"]
        if name in indexed:
            raise ValueError(f"duplicate artifact name: {name!r}")
        if specification.get("constraints"):
            raise ValueError(f"artifact {name!r}: nonempty constraints are unsupported")
        specification.pop("constraints", None)
        indexed[name] = specification
    return indexed


def build_lock(
    definitions: Sequence[dict[str, Any]],
    requirements: Mapping[str, Sequence[str]],
) -> dict[str, Any]:
    """Translate validated named definitions into an exact, validated lock."""
    indexed = _definitions_by_name(definitions)
    identities: dict[str, str] = {}
    entries: dict[str, dict[str, Any]] = {}
    active: list[str] = []

    def resolve(name: str) -> str:
        if name in identities:
            return identities[name]
        if name not in indexed:
            raise ValueError(f"unknown artifact name: {name!r}")
        if name in active:
            raise ValueError(
                "artifact dependency cycle: " + " -> ".join(active + [name])
            )

        active.append(name)
        specification = copy.deepcopy(indexed[name])
        acquisition = specification.pop("acquisition", None)
        if specification["kind"] == "index":
            for input_entry in specification["inputs"]:
                input_entry["artifact_id"] = resolve(input_entry.pop("artifact"))

        identity = artifact_id(specification)
        entry = {"specification": specification}
        if acquisition is not None:
            entry["acquisition"] = acquisition
        entries[name] = entry
        identities[name] = identity
        active.pop()
        return identity

    # Calculate dependencies first, but emit artifacts in declaration order.
    for name in indexed:
        resolve(name)

    lock = {
        "schema_version": 1,
        "artifacts": {identities[name]: entries[name] for name in indexed},
        "requirements": {
            name: {"acceptable": [resolve(candidate) for candidate in candidates]}
            for name, candidates in requirements.items()
        },
    }
    validate_lockfile(lock)
    return lock


def write_lock(destination: Path, lock: dict[str, Any]) -> None:
    """Validate and atomically replace a lock using a sibling temporary file."""
    validate_lockfile(lock)
    payload = yaml.safe_dump(lock, sort_keys=False)
    destination.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary = tempfile.mkstemp(
        prefix=f".{destination.name}.",
        suffix=".tmp",
        dir=destination.parent,
    )
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8", newline="\n") as stream:
            stream.write(payload)
        os.replace(temporary, destination)
    finally:
        Path(temporary).unlink(missing_ok=True)


def _requirements(declarations: Sequence[str]) -> dict[str, list[str]]:
    requirements: dict[str, list[str]] = {}
    for declaration in declarations:
        name, separator, artifact = declaration.partition("=")
        if not separator or not name or not artifact:
            raise ValueError("--requirement must be REQUIREMENT=ARTIFACT_NAME")
        requirements.setdefault(name, []).append(artifact)
    return requirements


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--definition", type=Path, action="append", required=True)
    parser.add_argument("--requirement", action="append", required=True)
    parser.add_argument("--output", type=Path, required=True)
    arguments = parser.parse_args()
    try:
        definitions = [load_definition(path) for path in arguments.definition]
        lock = build_lock(definitions, _requirements(arguments.requirement))
        write_lock(arguments.output, lock)
    except (ValueError, TypeError, OSError) as error:
        parser.exit(1, f"error: {error}\n")


if __name__ == "__main__":
    main()
