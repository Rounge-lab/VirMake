"""Manage the lifecycle of a shared vConTACT3 database.

Native acquisition is performed by the Snakemake installation rule.
"""

import argparse
import json
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path

import yaml

import tool_database as common


common.NAME = "vcontact3"


def installation_paths(args):
    published = args.root / "vcontact3"
    staging = args.root / "staging" / "vcontact3"
    return published, staging


def validate_published(args):
    published, _ = installation_paths(args)
    provenance, actual = common.validate_installation(published)

    try:
        metadata = common.vcontact3_metadata(published / "data")
        for key, value in metadata.items():
            if provenance.get(key) != value:
                raise ValueError(
                    f"Native metadata disagrees with provenance: {key}"
                )
    except (OSError, ValueError, KeyError, TypeError) as error:
        raise common.rebuild_error(published, str(error)) from error

    # A requested-release mismatch does not authorize replacing an installation.
    common.vcontact3_metadata(
        published / "data",
        args.release,
    )

    return provenance, actual, metadata


def prepare(args):
    published, staging = installation_paths(args)
    expectation = common.load_expectation(args.expectation)

    if published.is_symlink():
        raise common.rebuild_error(
            published,
            "Published directory is a symlink.",
        )

    if published.exists():
        if not published.is_dir():
            raise common.rebuild_error(
                published,
                "Published path is not a directory.",
            )

        provenance_path = published / "vcontact3.json"

        if provenance_path.exists() or provenance_path.is_symlink():
            _, actual, _ = validate_published(args)
            common.assess(actual, expectation, args.policy)
            print("reuse")
            return

        if any(published.iterdir()):
            raise common.rebuild_error(
                published,
                "Existing directory has no completion provenance.",
            )

        # Snakemake can create an empty parent for the provenance output.
        published.rmdir()

    if staging.is_symlink():
        raise ValueError(
            f"Refusing to remove a staging symlink: {staging}"
        )

    if staging.exists():
        if not staging.is_dir():
            raise ValueError(
                f"Staging path is not a directory: {staging}"
            )
        try:
            shutil.rmtree(staging)
        except OSError as error:
            raise ValueError(
                f"Could not remove stale staging directory {staging}. "
                "Remove it explicitly before retrying."
            ) from error

    (staging / "data").mkdir(parents=True)
    print("build")


def remove_acquisition_artifacts(data, release):
    """Remove only known acquisition artifacts before recording."""
    for path in data.rglob("._*"):
        if path.is_symlink() or not path.is_file():
            raise ValueError(
                f"Unexpected AppleDouble artifact: {path}"
            )
        path.unlink()

    for suffix in (".tar.xz", ".tar.gz"):
        archive = data / f"v{release}{suffix}"
        if archive.is_symlink():
            raise ValueError(
                f"Acquisition archive must not be a symlink: {archive}"
            )
        if archive.exists():
            if not archive.is_file():
                raise ValueError(
                    f"Acquisition archive is not a regular file: {archive}"
                )
            archive.unlink()


def record(args):
    published, staging = installation_paths(args)

    if published.exists() or published.is_symlink():
        raise common.rebuild_error(
            published,
            "Refusing to publish over an existing installation.",
        )

    if staging.is_symlink() or not staging.is_dir():
        raise ValueError(
            f"Staging installation is missing or invalid: {staging}"
        )

    provenance_path = staging / "vcontact3.json"
    if provenance_path.exists() or provenance_path.is_symlink():
        raise ValueError(
            "Staging already contains provenance. "
            "Rerun installation preparation; do not regenerate provenance."
        )

    data = staging / "data"
    if data.is_symlink() or not data.is_dir():
        raise ValueError(
            f"Staging data directory is missing or invalid: {data}"
        )

    common.normalize_database_links(data)
    metadata = common.vcontact3_metadata(data, args.release)

    # Validate references before removing artifacts, then validate again.
    remove_acquisition_artifacts(
        data,
        metadata["resolved_release"],
    )
    common.vcontact3_metadata(data, args.release)

    files = common.manifest(data)
    expectation = common.load_expectation(args.expectation)
    assessment = common.assess(files, expectation, args.policy)

    document = {
        "schema_version": 1,
        "database": "vcontact3",
        "installed_at": datetime.now(timezone.utc).isoformat(),
        "requested_release": args.release,
        **metadata,
        "tool_version": args.tool_version,
        "setup_command": [
            "vcontact3",
            "prepare_databases",
            "--get-version",
            args.release,
            "--set-location",
            str(data),
        ],
        "post_setup_commands": [],
        "installation_mode": "staging",
        "manifest_exclusions": [],
        "validation": {
            "native_setup": "passed",
            "native_metadata_and_file_structure": "passed",
            "nonempty_database": "passed",
        },
        "files": files,
        "expectation_assessment": assessment,
    }

    common.write_json(provenance_path, document)

    # Publication is a same-filesystem rename, not a copy.
    staging.rename(published)


def verify(args):
    published, _ = installation_paths(args)
    provenance, actual, metadata = validate_published(args)

    expectation = common.load_expectation(args.expectation)
    assessment = common.assess(actual, expectation, args.policy)

    result = {
        "schema_version": 1,
        "database": "vcontact3",
        "installation": {
            "path": str(published),
            "data": str(published / "data"),
            "provenance": str(published / "vcontact3.json"),
            "installed_at": provenance["installed_at"],
            "tool_version": provenance["tool_version"],
            **metadata,
        },
        "requested_release": args.release,
        "integrity_check": {
            "status": "passed",
            "method": "sha256",
        },
        "expectation_assessment": assessment,
        "verified_at": datetime.now(timezone.utc).isoformat(),
    }

    # All validation finishes before either successful output is written.
    common.write_json(
        args.metadata,
        {
            "schema_version": 1,
            "database": "vcontact3",
            **metadata,
        },
    )
    common.write_json(args.check, result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)

    for name in ("prepare", "record", "verify"):
        command = commands.add_parser(name)
        command.add_argument("--root", type=Path, required=True)
        command.add_argument("--expectation", type=Path, required=True)
        command.add_argument(
            "--policy",
            choices=("permissive", "strict"),
            default="permissive",
        )
        command.add_argument("--release", default="latest")

        if name == "record":
            command.add_argument("--tool-version", required=True)
        elif name == "verify":
            command.add_argument("--metadata", type=Path, required=True)
            command.add_argument("--check", type=Path, required=True)

    args = parser.parse_args()
    args.root = args.root.expanduser().resolve()

    if args.release != "latest" and not (
        args.release.isascii() and args.release.isdecimal()
    ):
        parser.error("--release must be 'latest' or a numeric release")

    try:
        {
            "prepare": prepare,
            "record": record,
            "verify": verify,
        }[args.command](args)
    except (
        OSError,
        ValueError,
        KeyError,
        TypeError,
        RuntimeError,
        yaml.YAMLError,
    ) as error:
        parser.exit(1, f"ERROR: {error}\n")


if __name__ == "__main__":
    main()
