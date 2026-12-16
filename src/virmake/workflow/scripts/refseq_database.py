"""Install and verify the shared QUAST RefSeq FASTA."""

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import yaml

from refseq_fasta import BUILDER_NAME, BUILDER_VERSION, build_fasta


NAME = "refseq-viral-fasta"
FASTA = "viral_refseq.fna"

EXPLANATION = (
    "A difference from VirMake's tested baseline may reflect different "
    "downloaded content, tool versions, platform differences, or "
    "nondeterministic setup. It does not establish that upstream changed. "
    "No remote upstream check is performed after installation."
)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_json(path, document):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(
        json.dumps(document, indent=2) + "\n", encoding="utf-8"
    )
    temporary.replace(path)


def load_expectation(path):
    document = yaml.safe_load(path.read_text(encoding="utf-8"))
    if (
        not isinstance(document, dict)
        or document.get("schema_version") != 1
        or document.get("database") != NAME
    ):
        raise ValueError("Invalid RefSeq expectation document.")

    source = document.get("source")
    if not isinstance(source, dict):
        raise ValueError("RefSeq expectation source must be a mapping.")

    filename = source.get("filename")
    if (
        not isinstance(filename, str)
        or filename in ("", ".", "..")
        or "/" in filename
        or "\\" in filename
    ):
        raise ValueError("RefSeq source filename must be a plain filename.")

    url = source.get("url")
    if (
        not isinstance(url, str)
        or not url.startswith("https://")
        or any(character.isspace() for character in url)
    ):
        raise ValueError("RefSeq source URL must be HTTPS without whitespace.")

    expected = source.get("sha256")
    if expected is not None and (
        not isinstance(expected, str)
        or len(expected) != 64
        or any(character not in "0123456789abcdef" for character in expected)
    ):
        raise ValueError("Invalid expected RefSeq SHA-256.")

    return document


def assess(acquisition, expectation, policy):
    """Compare recorded acquisition with the CURRENT packaged baseline."""
    source = expectation["source"]
    recorded = acquisition["source"]
    expected = source.get("sha256")
    observed = recorded["observed_sha256"]

    if (
        source["url"] != recorded["url"]
        or source["filename"] != recorded["filename"]
    ):
        status = "unknown"
        issues = [
            "The recorded source differs from the current packaged source; "
            "equivalence to the tested baseline cannot be assessed."
        ]
    elif expected is None:
        status = "unknown"
        issues = ["The packaged source checksum baseline is unavailable."]
    elif expected != observed:
        status = "mismatch"
        issues = [
            "The installed database source differs from VirMake's tested "
            "source checksum."
        ]
    else:
        status = "match"
        issues = []

    assessment = {
        "policy": policy,
        "status": status,
        "expected_sha256": expected,
        "observed_sha256": observed,
        "issues": issues,
        "explanation": EXPLANATION,
    }

    if issues:
        message = " ".join(issues) + " " + EXPLANATION
        if policy == "strict":
            raise ValueError("Strict database validation failed. " + message)
        print("WARNING: " + message, file=sys.stderr)

    return assessment


def manifest(data):
    """Hash all published data files; no runtime exclusions are needed here."""
    files = {}
    for path in sorted(data.rglob("*")):
        if path.is_symlink():
            raise ValueError(f"Unexpected symlink in RefSeq database: {path}")
        if path.is_file():
            files[path.relative_to(data).as_posix()] = {
                "size": path.stat().st_size,
                "sha256": sha256(path),
            }
    return files


def rebuild_error(published, reason):
    return ValueError(
        f"RefSeq database is incomplete or modified: {reason}\n"
        f"Published installation: {published}\n"
        "To rebuild, explicitly remove this published directory, then "
        "rerun VirMake. Do not edit or regenerate provenance to accept "
        "modified files."
    )


def download(source, destination):
    subprocess.run(
        [
            "curl", "--fail", "--location",
            "--proto", "=https",
            "--proto-redir", "=https",
            "--connect-timeout", "30",
            "--max-time", "3600",
            "--retry", "3",
            "--retry-max-time", "14400",
            "--output", str(destination),
            source["url"],
        ],
        check=True,
    )


def setup(args):
    published = args.root / NAME
    stage = args.root / "staging" / NAME

    if published.is_symlink():
        raise rebuild_error(published, "Published directory is a symlink.")

    if published.exists():
        if not published.is_dir():
            raise rebuild_error(published, "Published path is not a directory.")

        if any(published.iterdir()):
            provenance, actual = validate_installation(published)
            expectation = load_expectation(args.expectation)
            assess(provenance["acquisition"], expectation, args.policy)

            print(
                f"Verified existing {NAME} installation; reusing {published}",
                file=sys.stderr,
            )
            return

        # Allow an empty output parent directory created by Snakemake.
        # rmdir() removes only an empty directory.
        published.rmdir()

    # Staging is disposable; published installations are not.
    if stage.is_symlink():
        raise ValueError(f"Refusing to remove a staging symlink: {stage}")
    if stage.exists():
        print(f"Removing unfinished staging build: {stage}", file=sys.stderr)
        shutil.rmtree(stage)

    data = stage / "data"
    inputs = stage / "inputs"
    data.mkdir(parents=True)
    inputs.mkdir()

    expectation = load_expectation(args.expectation)
    source = expectation["source"]
    downloaded = inputs / source["filename"]

    download(source, downloaded)
    observed = sha256(downloaded)

    # Validates gzip integrity and FASTA structure while constructing output.
    build_fasta([downloaded], data / FASTA)

    acquisition = {
        "schema_version": 1,
        "database": NAME,
        "observed_database_release": None,
        "acquired_at": datetime.now(timezone.utc).isoformat(),
        "source": {
            "url": source["url"],
            "filename": source["filename"],
            "observed_sha256": observed,
        },
        "builder": {
            "name": BUILDER_NAME,
            "version": BUILDER_VERSION,
        },
        "validation": {
            "gzip_integrity": "passed",
            "fasta_structure": "passed",
        },
        "fasta_sha256": sha256(data / FASTA),
    }

    assessment = assess(acquisition, expectation, args.policy)

    # Do not retain the downloaded archive in the published installation.
    shutil.rmtree(inputs)

    provenance = {
        "schema_version": 1,
        "database": NAME,
        "files": manifest(data),
        "acquisition": acquisition,
        "expectation_assessment": assessment,
    }
    write_json(stage / f"{NAME}.json", provenance)

    # Both directories are under the same configured root.
    stage.rename(published)


def validate_installation(published):
    data = published / "data"
    provenance_path = published / f"{NAME}.json"

    try:
        if published.is_symlink() or not published.is_dir():
            raise ValueError("Published installation is not a regular directory.")
        if provenance_path.is_symlink():
            raise ValueError("Provenance must not be a symlink.")

        provenance = json.loads(provenance_path.read_text(encoding="utf-8"))
        if (
            provenance["schema_version"] != 1
            or provenance["database"] != NAME
            or not isinstance(provenance["files"], dict)
            or not provenance["files"]
        ):
            raise ValueError("Invalid provenance.")

        if data.is_symlink() or not data.is_dir():
            raise ValueError("Invalid database data directory.")

        fasta = data / FASTA
        if not fasta.is_file() or fasta.stat().st_size == 0:
            raise ValueError("Required FASTA is missing or empty.")

        actual = manifest(data)
        expected = provenance["files"]
        if actual != expected:
            changed = sorted(
                name
                for name in actual.keys() | expected.keys()
                if actual.get(name) != expected.get(name)
            )
            raise ValueError(
                "File inventory or contents differ: " + ", ".join(changed)
            )

        acquisition = provenance["acquisition"]
        if acquisition["fasta_sha256"] != actual[FASTA]["sha256"]:
            raise ValueError("Inconsistent FASTA acquisition provenance.")

        return provenance, actual

    except (OSError, ValueError, KeyError, TypeError) as error:
        raise rebuild_error(published, str(error)) from error


def verify(args):
    published = args.root / NAME
    data = published / "data"
    fasta = data / FASTA
    provenance_path = published / f"{NAME}.json"

    provenance, actual = validate_installation(published)
    acquisition = provenance["acquisition"]

    expectation = load_expectation(args.expectation)
    assessment = assess(acquisition, expectation, args.policy)

    # Retain the main fields consumed by assembly provenance.
    metadata = {
        "name": NAME,
        "database_version": None,
        "sha256": actual[FASTA]["sha256"],
        "observed_database_release": acquisition["observed_database_release"],
        "acquisition": acquisition,
        "expectation_assessment": assessment,
        "installation": {
            "path": str(published),
            "provenance": str(provenance_path),
        },
        "integrity_check": {
            "status": "passed",
            "method": "sha256",
        },
    }

    write_json(args.metadata, metadata)
    args.reference_path.parent.mkdir(parents=True, exist_ok=True)
    args.reference_path.write_text(
        str(fasta) + "\n", encoding="utf-8"
    )
    write_json(args.check, metadata)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)

    for name in ("setup", "verify"):
        command = commands.add_parser(name)
        command.add_argument("--root", type=Path, required=True)
        command.add_argument("--expectation", type=Path, required=True)
        command.add_argument(
            "--policy",
            choices=("permissive", "strict"),
            default="permissive",
        )
        if name == "verify":
            command.add_argument("--reference-path", type=Path, required=True)
            command.add_argument("--metadata", type=Path, required=True)
            command.add_argument("--check", type=Path, required=True)

    args = parser.parse_args()
    args.root = args.root.expanduser().resolve()

    try:
        {"setup": setup, "verify": verify}[args.command](args)
    except (
        OSError, EOFError, ValueError, KeyError, TypeError,
        yaml.YAMLError, subprocess.CalledProcessError,
    ) as error:
        parser.exit(1, f"ERROR: {error}\n")


if __name__ == "__main__":
    main()
