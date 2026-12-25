"""Run vConTACT3 in owned scratch and publish the static taxonomy contract.

Empty input is explicitly unsupported. Header-only exports from a successful
nonempty-input execution are accepted. Failed execution scratch is retained.
"""

import argparse
import csv
import json
import shutil
import subprocess
from pathlib import Path

from assembly_provenance import tool_record, write_json
from publish_identification import publish_files
from taxonomy_spec import (
    ASSIGNMENT_COLUMNS,
    TAXONOMY_ARTIFACTS,
    taxonomy_artifact_paths,
)


def check_ancestors(path):
    """Reject directory symlinks without resolving them away first."""
    for ancestor in reversed(path.parents):
        if ancestor.is_symlink():
            raise ValueError(f"directory symlink is unsupported: {ancestor}")
        if ancestor.exists() and not ancestor.is_dir():
            raise ValueError(f"expected directory: {ancestor}")


def read_object(path):
    document = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(document, dict):
        raise ValueError(f"{path}: expected JSON object")
    return document


def validate_csv(
    path, required_columns=(), *, allow_unnamed_index=False
):
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f"missing or empty required CSV: {path}")
    check_ancestors(path)
    with path.open(encoding="utf-8", newline="") as stream:
        rows = csv.reader(stream, strict=True)
        header = next(rows, None)
        if not header:
            raise ValueError(f"{path}: invalid CSV header")

        named_columns = header
        if allow_unnamed_index and header[0] == "":
            named_columns = header[1:]

        if (
            not named_columns
            or any(not column.strip() for column in named_columns)
            or len(header) != len(set(header))
        ):
            raise ValueError(f"{path}: invalid CSV header")
        if not set(required_columns).issubset(header):
            raise ValueError(f"{path}: missing required columns")
        count = 0
        for row in rows:
            if len(row) != len(header):
                raise ValueError(f"{path}: invalid CSV row width")
            count += 1
    return count


def validate_geometry(workdir, destinations):
    check_ancestors(workdir)
    if workdir.is_symlink():
        raise ValueError(f"execution directory symlink is unsupported: {workdir}")
    if workdir.exists() and not workdir.is_dir():
        raise ValueError(f"expected execution directory: {workdir}")

    resolved_work = workdir.resolve()
    resolved_destinations = []
    for destination in destinations:
        check_ancestors(destination)
        if destination.is_symlink():
            raise ValueError(f"publication over symlink: {destination}")
        if destination.exists() and not destination.is_file():
            raise ValueError(f"expected publication file: {destination}")
        resolved = destination.resolve()
        if resolved == resolved_work or resolved_work in resolved.parents:
            raise ValueError("retained destination collides with execution scratch")
        resolved_destinations.append(resolved)
    if len(resolved_destinations) != len(set(resolved_destinations)):
        raise ValueError("duplicate publication destination")


def run(args):
    output = args.output.absolute()
    workdir = output / "taxonomy/work/vcontact3/cohort"
    destinations = [output / path for path in taxonomy_artifact_paths()]
    validate_geometry(workdir, destinations)

    # Inputs are read directly; never copied, renamed, or deleted.
    if not args.genomes.is_file():
        raise ValueError(f"missing genome input: {args.genomes}")
    if args.genomes.stat().st_size == 0:
        raise ValueError(
            "TAXONOMY does not support an empty vOTU FASTA; "
            "no vConTACT3 execution or fallback results were produced"
        )

    metadata = read_object(args.database_metadata)
    check = read_object(args.database_check)
    read_object(args.identification_manifest)
    if metadata.get("database") != "vcontact3":
        raise ValueError("unexpected database metadata identity")
    if check.get("database") != "vcontact3":
        raise ValueError("unexpected database check identity")
    if check.get("integrity_check", {}).get("status") != "passed":
        raise ValueError("database integrity check did not pass")
    release = metadata.get("resolved_release")
    if (
        not isinstance(release, str)
        or not release.isascii()
        or not release.isdecimal()
    ):
        raise ValueError("invalid resolved database release")

    # Retries start clean; resume is not implemented.
    if workdir.exists():
        shutil.rmtree(workdir)
    workdir.mkdir(parents=True)

    native = workdir / "native"
    command = [
        "vcontact3", "run",
        "--nucleotide", str(args.genomes),
        "--output", str(native),
        "--threads", str(args.threads),
        "--db-path", str(args.database),
        "--db-domain", "prokaryotes",
        "--db-version", release,
        "--no-progress",
        "--force-overwrite",
        "--verbose",
    ]
    print(
        f"[taxonomy runner] Starting vConTACT3; scratch={workdir}",
        flush=True,
    )
    result = subprocess.run(command, check=False)
    print(
        f"[taxonomy runner] vConTACT3 returned {result.returncode}",
        flush=True,
    )
    result.check_returncode()

    print(
        "[taxonomy runner] Capturing tool version and validating exports",
        flush=True,
    )

    tool = tool_record("vcontact3", ["vcontact3", "version"])
    final = native / "exports/final_assignments.csv"
    metrics = native / "exports/performance_metrics.csv"
    selected = workdir / "vOTU_assignments.csv"

    final_rows = validate_csv(final, ASSIGNMENT_COLUMNS)
    validate_csv(
        metrics,
        required_columns=("realm", "rank"),
        allow_unnamed_index=True,
    )

    # Preserve historical awk selection and record the exact expression.
    # No Python-regex substitution or CSV reserialization.
    expression = "^" + args.prefix + ".*" + args.suffix + "$"
    with selected.open("wb") as stream:
        subprocess.run(
            [
                "awk", "-F,", "-v", "selection=" + expression,
                "NR==1 || $1 ~ selection",
                str(final),
            ],
            stdout=stream,
            check=True,
        )
    selected_rows = validate_csv(selected, ASSIGNMENT_COLUMNS)

    provenance = workdir / "provenance.json"
    write_json(
        provenance,
        {
            "schema_version": "1.0",
            "producer": {"name": "virmake", "version": args.producer_version},
            "inputs": {
                "genomes": str(args.genomes),
                "upstream_manifests": {
                    "identification": str(args.identification_manifest)
                },
                "database_metadata": metadata,
                "database_check": {
                    "record": str(args.database_check),
                    "assessment": check,
                },
                "database_immutability_assumption": (
                    "Shared database contents remain unchanged between "
                    "validation and execution."
                ),
            },
            "execution": {"status": "completed", "tool": tool},
            "parameters": {
                "db_domain": "prokaryotes",
                "resolved_release": release,
                "threads": args.threads,
                "assignment_selection": {
                    "policy": "historical-awk-first-comma-field-regex",
                    "expression": expression,
                    "prefix": args.prefix,
                    "suffix": args.suffix,
                },
                "serialization": "native CSV; selected lines preserved by awk",
            },
            "artifacts": [
                {"role": role, "path": path, "format": artifact_format}
                for role, path, artifact_format, _ in TAXONOMY_ARTIFACTS
            ],
            "summary": {
                "execution_status": "completed",
                "tool_version": tool["version"],
                "resolved_database_release": release,
                "final_assignment_rows": final_rows,
                "votu_assignment_rows": selected_rows,
            },
        },
    )

    sources = [final, selected, metrics, provenance]
    pairs = list(zip(sources, destinations, strict=True))
    # Recheck all destinations after execution and before any replacement.
    validate_geometry(workdir, destinations)
    for source in sources:
        check_ancestors(source)
        if not source.is_file():
            raise ValueError(f"missing required publication source: {source}")

    # Materializes file symlinks. All files are staged before replacement.
    # Atomic per file, not atomic across the set.
    publish_files(pairs, required_nonempty=sources)

    # No finally cleanup: failed scratch remains available for diagnosis.
    shutil.rmtree(workdir)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in (
        "output", "genomes", "database", "database-metadata",
        "database-check", "identification-manifest",
    ):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--suffix", required=True)
    parser.add_argument("--producer-version", required=True)
    run(parser.parse_args())


if __name__ == "__main__":
    main()
