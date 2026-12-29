"""Build a Bowtie2 index in owned scratch and publish a complete directory.

Failed execution/publication scratch is retained. Directory replacement uses
a staged sibling and backup/rollback, not transaction-wide atomicity.
"""

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from mapping_validation import validate_bowtie2_index


def check_ancestors(path):
    for ancestor in path.parents:
        if ancestor.is_symlink():
            raise ValueError(f"directory symlink is unsupported: {ancestor}")
        if ancestor.exists() and not ancestor.is_dir():
            raise ValueError(f"expected directory: {ancestor}")


def check_directory(path):
    check_ancestors(path)
    if path.is_symlink():
        raise ValueError(f"directory symlink is unsupported: {path}")
    if path.exists() and not path.is_dir():
        raise ValueError(f"expected directory: {path}")


def contains(parent, child):
    return parent == child or parent in child.parents


def validate_geometry(workdir, destination, genomes):
    check_directory(workdir)
    check_directory(destination)
    check_ancestors(genomes)

    work = workdir.resolve()
    retained = destination.resolve()
    reference = genomes.resolve()

    if contains(work, retained) or contains(retained, work):
        raise ValueError("index destination overlaps execution scratch")
    if contains(work, reference) or contains(retained, reference):
        raise ValueError("genome input overlaps index execution/publication")


def write_json(path, document):
    path.write_text(
        json.dumps(document, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )


def publish_directory(source, destination):
    """Stage the complete directory, then replace with best-effort rollback.

    A failed rollback leaves the previous directory at the reported backup
    path for manual recovery. Publication assumes no concurrent writers.
    """
    check_directory(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)

    container = Path(
        tempfile.mkdtemp(
            dir=destination.parent,
            prefix=f".{destination.name}.publication.",
        )
    )
    staged = container / "new"
    backup = container / "previous"

    try:
        # Materialize files; never retain links into disposable scratch.
        shutil.copytree(source, staged, symlinks=False)

        # Recheck after staging, before modifying the published directory.
        check_directory(destination)
        had_previous = destination.exists()
        if had_previous:
            os.replace(destination, backup)

        try:
            os.replace(staged, destination)
        except OSError as publication_error:
            if had_previous:
                try:
                    os.replace(backup, destination)
                except OSError as rollback_error:
                    raise RuntimeError(
                        "Index publication and rollback failed; "
                        f"previous index retained at {backup}; "
                        f"publication error: {publication_error}"
                    ) from rollback_error
            raise
    finally:
        # Never delete a previous index that could not be restored.
        if backup.exists() and not destination.exists():
            print(
                f"[index runner] Recovery directory retained: {container}",
                flush=True,
            )
        else:
            shutil.rmtree(container)


def run(args):
    # Reject lexical traversal before any producer-owned cleanup.
    for path in (args.output, args.genomes):
        if ".." in path.parts:
            raise ValueError(f"path traversal is unsupported: {path}")

    output = args.output.absolute()
    genomes = args.genomes.absolute()
    workdir = output / "mapping/work/build_index/cohort"
    destination = output / "mapping/index"

    validate_geometry(workdir, destination, genomes)

    if not genomes.is_file():
        raise ValueError(f"missing genome input: {genomes}")
    if genomes.stat().st_size == 0:
        raise ValueError(
            "MAPPING does not support an empty vOTU FASTA; "
            "no Bowtie2 index was produced"
        )
    if args.threads < 1:
        raise ValueError("threads must be positive")
    if not args.producer_version.strip():
        raise ValueError("producer_version must be non-blank")

    if workdir.exists():
        shutil.rmtree(workdir)
    workdir.mkdir(parents=True)

    native = workdir / "native"
    native.mkdir()
    command = [
        "bowtie2-build",
        "--threads",
        str(args.threads),
        str(genomes),
        str(native / "mapping_index"),
    ]

    print(f"[index runner] Starting build; scratch={workdir}", flush=True)
    subprocess.run(command, check=True)

    files = validate_bowtie2_index(native)

    version_command = ["bowtie2-build", "--version"]
    version_result = subprocess.run(
        version_command,
        check=True,
        capture_output=True,
        text=True,
    )
    version_output = (
        version_result.stdout + version_result.stderr
    ).strip()
    if not version_output:
        raise ValueError("bowtie2-build returned empty version evidence")

    write_json(
        native / "inventory.json",
        {
            "schema_version": "1.0",
            "index_prefix": "mapping_index",
            "index_extension": files[0].suffix,
            "files": [
                {"path": path.name, "size_bytes": path.stat().st_size}
                for path in files
            ],
        },
    )
    write_json(
        native / "execution.json",
        {
            "schema_version": "1.0",
            "producer": {
                "name": "virmake",
                "version": args.producer_version,
            },
            "inputs": {"genomes": str(genomes)},
            "parameters": {"threads": args.threads},
            "execution": {
                "status": "completed",
                "command": command,
                "returncode": 0,
                "tool": {
                    "name": "bowtie2-build",
                    "version_command": version_command,
                    "version_output": version_output,
                    "returncode": version_result.returncode,
                },
            },
        },
    )

    validate_geometry(workdir, destination, genomes)
    publish_directory(native, destination)

    # No finally cleanup: retain scratch on execution/publication failure.
    shutil.rmtree(workdir)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--genomes", type=Path, required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--producer-version", required=True)
    run(parser.parse_args())


if __name__ == "__main__":
    main()
