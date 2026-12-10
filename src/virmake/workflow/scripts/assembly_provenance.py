"""Capture tool and reference provenance inside producer environments."""

import argparse
import hashlib
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path


def write_json(destination, document):
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=destination.parent,
            prefix=f".{destination.name}.",
            delete=False,
        ) as handle:
            temporary = Path(handle.name)
            json.dump(document, handle, indent=2, ensure_ascii=False)
            handle.write("\n")
        os.replace(temporary, destination)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def tool_record(name, command):
    result = subprocess.run(
        command,
        capture_output=True,
        text=True,
        check=True,
        timeout=60,
    )
    output = "\n".join(
        part.strip()
        for part in (result.stdout, result.stderr)
        if part.strip()
    )
    match = re.search(
        r"\b\d+\.\d+(?:\.\d+)*(?:[-+][A-Za-z0-9._-]+)?",
        output,
    )
    if match is None:
        raise ValueError(
            f"cannot identify {name} version from: {output!r}"
        )
    return {
        "name": name,
        "version": match.group(0),
        "version_output": output,
    }


def reference_record(fasta, database_version):
    digest = hashlib.sha256()
    with Path(fasta).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)

    return {
        "name": "refseq-viral-fasta",
        # This is the dbmgr build identifier, not an inferred upstream release.
        "database_version": database_version,
        "sha256": digest.hexdigest(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="operation", required=True)

    tool = subparsers.add_parser("tool")
    tool.add_argument("--name", required=True)
    tool.add_argument("--output", required=True)
    tool.add_argument("command", nargs=argparse.REMAINDER)

    reference = subparsers.add_parser("reference")
    reference.add_argument("--fasta", required=True)
    reference.add_argument("--database-version", required=True)
    reference.add_argument("--output", required=True)

    args = parser.parse_args()
    if args.operation == "tool":
        command = args.command
        if command and command[0] == "--":
            command = command[1:]
        if not command:
            parser.error("tool requires a version command after --")
        document = tool_record(args.name, command)
    else:
        document = reference_record(args.fasta, args.database_version)

    write_json(args.output, document)


if __name__ == "__main__":
    main()
