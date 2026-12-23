#!/usr/bin/env python3
"""Generate packaged expectations from a tested developer installation."""

import argparse
import importlib.util
import json
import sys
from pathlib import Path

import yaml

DATABASES = (
    "refseq-viral-fasta",
    "virsorter2",
    "genomad",
    "checkv",
    "vcontact3",
    "dram",
)

REPOSITORY = Path(__file__).resolve().parents[1]
EXPECTATIONS = REPOSITORY / "src" / "virmake" / "resources" / "databases" / "expected"


def load_runtime_helper():
    """Load the same inventory implementation used by database verification."""
    helper_path = (
        REPOSITORY / "src" / "virmake" / "workflow" / "scripts" / "tool_database.py"
    )
    spec = importlib.util.spec_from_file_location(
        "virmake_database_baseline_runtime",
        helper_path,
    )
    if spec is None or spec.loader is None:
        raise ValueError(f"Could not load runtime helper: {helper_path}")

    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def manifest(database, data):
    helper = load_runtime_helper()
    helper.NAME = database

    helper.check_runtime_environments(data)
    helper.check_required_files(data)
    return helper.manifest(data)


def generate(database, root, sizes_only):  # noqa: C901
    if database == "dram":
        raise ValueError(
            "DRAM packaged baseline generation is not implemented. "
            "A portable semantic expectation representation is required; "
            "raw installation files contain paths, timestamps, and other "
            "installation-specific content. Keep dram.yaml files: null."
        )

    installation = root / database
    provenance_path = installation / f"{database}.json"

    if installation.is_symlink() or not installation.is_dir():
        raise ValueError(f"Missing or invalid published installation: {installation}")
    if provenance_path.is_symlink():
        raise ValueError(f"Provenance must not be a symlink: {provenance_path}")

    provenance = json.loads(provenance_path.read_text(encoding="utf-8"))
    if (
        not isinstance(provenance, dict)
        or provenance.get("schema_version") != 1
        or provenance.get("database") != database
    ):
        raise ValueError(f"Invalid provenance: {provenance_path}")

    recorded = provenance.get("files")
    if not isinstance(recorded, dict) or not recorded:
        raise ValueError("Provenance has no valid file manifest.")

    print(f"Verifying installed files: {installation}", file=sys.stderr)
    actual = manifest(database, installation / "data")
    if actual != recorded:
        differences = sorted(
            name
            for name in actual.keys() | recorded.keys()
            if actual.get(name) != recorded.get(name)
        )
        raise ValueError(
            "Installation differs from recorded provenance. "
            "Rebuild and test it before generating expectations.\n"
            + "\n".join(f"  {name}" for name in differences[:20])
        )

    if database == "refseq-viral-fasta":
        if sizes_only:
            raise ValueError(
                "--sizes-only is not supported for RefSeq source expectations."
            )

        acquisition = provenance["acquisition"]
        fasta = actual["viral_refseq.fna"]
        if acquisition["fasta_sha256"] != fasta["sha256"]:
            raise ValueError("RefSeq acquisition and FASTA provenance disagree.")

        source = acquisition["source"]
        checksum = source["observed_sha256"]
        if (
            not isinstance(checksum, str)
            or len(checksum) != 64
            or any(c not in "0123456789abcdef" for c in checksum)
        ):
            raise ValueError("Invalid recorded RefSeq source checksum.")

        # The source archive is no longer retained. Its checksum comes
        # from acquisition provenance, not a fresh archive verification.
        return {
            "schema_version": 1,
            "database": database,
            "source": {
                "filename": source["filename"],
                "url": source["url"],
                "sha256": checksum,
            },
        }

    if provenance.get("validation", {}).get("native_setup") != "passed":
        raise ValueError("Provenance does not record successful native setup.")

    if database == "dram":
        print(
            "WARNING: DRAM expectations currently include the raw native "
            "configuration, absolute installation paths, acquisition "
            "timestamps, and all retained payload files. This baseline is "
            "installation-specific; another valid installation may differ. "
            "--sizes-only does not make it portable.",
            file=sys.stderr,
        )

    fields = ("size",) if sizes_only else ("size", "sha256")
    files = {
        name: {field: details[field] for field in fields}
        for name, details in actual.items()
    }

    return {
        "schema_version": 1,
        "database": database,
        "files": files,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", choices=DATABASES)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument(
        "--sizes-only",
        action="store_true",
        help="Use file sizes rather than hashes in tool database expectations.",
    )
    parser.add_argument(
        "--write",
        action="store_true",
        help="Write the packaged expectation file; otherwise print YAML.",
    )
    parser.add_argument(
        "--tested",
        action="store_true",
        help="Confirm that this installation has been tested by a developer.",
    )
    args = parser.parse_args()

    if args.write and not args.tested:
        parser.error("--write requires --tested")

    try:
        document = generate(
            args.database,
            args.root.expanduser().resolve(),
            args.sizes_only,
        )
        content = yaml.safe_dump(document, sort_keys=False)

        if args.write:
            target = EXPECTATIONS / f"{args.database}.yaml"
            target.parent.mkdir(parents=True, exist_ok=True)

            temporary = target.with_name(target.name + ".tmp")
            temporary.write_text(content, encoding="utf-8")
            temporary.replace(target)

            print(f"Wrote {target}", file=sys.stderr)
            print(
                "Review the Git diff and commit the baseline only after "
                "confirming your database tests passed.",
                file=sys.stderr,
            )
        else:
            sys.stdout.write(content)
            print(
                "Preview only; no packaged files were changed.",
                file=sys.stderr,
            )

    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.exit(1, f"ERROR: {error}\n")


if __name__ == "__main__":
    main()
