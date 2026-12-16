"""Install and verify shared tool-native databases."""

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import yaml


NAME = "virsorter2"

EXPLANATION = (
    "Differences from VirMake's tested database may reflect different "
    "downloaded content, tool versions, platform differences, or "
    "nondeterministic setup. They do not establish that upstream changed. "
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
        json.dumps(document, indent=2) + "\n",
        encoding="utf-8",
    )
    temporary.replace(path)


def manifest(data):
    if not data.is_dir() or data.is_symlink():
        raise ValueError(f"Database data directory is missing or invalid: {data}")

    files = {}
    for path in sorted(data.rglob("*")):
        if path.is_symlink():
            raise ValueError(f"Unexpected database symlink: {path}")
        if path.is_file():
            files[path.relative_to(data).as_posix()] = {
                "size": path.stat().st_size,
                "sha256": sha256(path),
            }

    if not files:
        raise ValueError("Database contains no files.")

    return files


def load_expectation(path):
    document = yaml.safe_load(path.read_text(encoding="utf-8"))

    if (
        not isinstance(document, dict)
        or document.get("schema_version") != 1
        or document.get("database") != NAME
    ):
        raise ValueError(f"Invalid {NAME} expectation document.")

    files = document.get("files")
    if files is not None:
        if not isinstance(files, dict) or not files:
            raise ValueError("Expected files must be a nonempty mapping or null.")

        for name, details in files.items():
            if (
                not isinstance(name, str)
                or not name
                or Path(name).is_absolute()
                or ".." in Path(name).parts
                or not isinstance(details, dict)
                or not details
                or set(details) - {"size", "sha256"}
            ):
                raise ValueError(f"Invalid expected file entry: {name!r}")

            size = details.get("size")
            if size is not None and (
                not isinstance(size, int)
                or isinstance(size, bool)
                or size < 0
            ):
                raise ValueError(f"Invalid expected size: {name}")

            checksum = details.get("sha256")
            if checksum is not None and (
                not isinstance(checksum, str)
                or len(checksum) != 64
                or any(c not in "0123456789abcdef" for c in checksum)
            ):
                raise ValueError(f"Invalid expected SHA-256: {name}")

    return document


def assess(actual, expectation, policy):
    expected = expectation.get("files")
    differences = []

    if expected is None:
        status = "unknown"
        differences.append("No packaged database file baseline is available.")
    else:
        # The expectation describes the complete file inventory.
        for name in sorted(actual.keys() | expected.keys()):
            if name not in actual:
                differences.append(f"Missing expected file: {name}")
            elif name not in expected:
                differences.append(f"Additional file: {name}")
            else:
                for field, value in expected[name].items():
                    if actual[name][field] != value:
                        differences.append(f"{name}: {field} differs")

        status = "mismatch" if differences else "match"

    result = {
        "policy": policy,
        "status": status,
        "issues": differences,
        "explanation": EXPLANATION,
    }

    if status != "match":
        message = " ".join(differences[:10])
        if len(differences) > 10:
            message += f" ({len(differences)} differences in total.)"
        message += " " + EXPLANATION

        if policy == "strict":
            raise ValueError("Strict database validation failed. " + message)

        print("WARNING: " + message, file=sys.stderr)

    return result


def rebuild_error(published, reason):
    return ValueError(
        f"{NAME} database is incomplete or modified: {reason}\n"
        f"Published installation: {published}\n"
        "Explicitly remove this published directory, then rerun VirMake "
        "to rebuild it. Do not regenerate provenance to accept modifications."
    )


def check_required_files(data):
    if NAME == "genomad":
        required = [
            data / "genomad_db" / "version.txt",
        ]
    elif NAME == "checkv":
        required = [
            data / "checkv-db" / "genome_db" / "checkv_reps.faa",
            data / "checkv-db" / "genome_db" / "checkv_reps.dmnd",
        ]
    else:
        required = []

    for path in required:
        if (
            path.is_symlink()
            or not path.is_file()
            or path.stat().st_size == 0
        ):
            raise ValueError(
                f"Required {NAME} database file is missing, empty, "
                f"or invalid: {path}"
            )


def setup(args):
    published = args.root / NAME
    staging = args.root / "staging" / NAME

    if published.is_symlink():
        raise rebuild_error(published, "Published directory is a symlink.")

    if published.exists():
        if not published.is_dir():
            raise rebuild_error(published, "Published path is not a directory.")

        if any(published.iterdir()):
            # Setup may be rescheduled by Snakemake. Reuse only after checking
            # the existing installation against its original provenance.
            provenance, actual = validate_installation(published)
            expectation = load_expectation(args.expectation)
            assess(actual, expectation, args.policy)

            print(
                f"Verified existing {NAME} installation; reusing {published}",
                file=sys.stderr,
            )
            return

        # Snakemake may have created this empty output parent directory.
        # Remove only an empty directory, never database contents.
        published.rmdir()

    if staging.is_symlink():
        raise ValueError(f"Refusing to remove a staging symlink: {staging}")
    if staging.exists():
        print(f"Removing unfinished staging build: {staging}", file=sys.stderr)
        shutil.rmtree(staging)

    build = published if args.direct else staging
    build.mkdir(parents=True)
    data = build / "data"

    expectation = load_expectation(args.expectation)
    post_setup_commands = []

    if NAME == "virsorter2":
        command = [
            "virsorter", "setup",
            "-d", str(data),
            "-j", str(args.threads),
        ]
    elif NAME == "genomad":
        command = [
            "genomad", "download-database",
            str(data),
        ]
    elif NAME == "checkv":
        # Download separately, then normalize the release directory name.
        downloads = build / "downloads"
        command = [
            "checkv", "download_database",
            str(downloads),
        ]
    else:
        raise ValueError(f"Unsupported database: {NAME}")

    subprocess.run(command, check=True)

    if NAME == "checkv":
        releases = [
            path
            for path in downloads.glob("checkv-db-*")
            if path.is_dir() and not path.is_symlink()
        ]
        if len(releases) != 1:
            raise ValueError(
                "Expected exactly one downloaded checkv-db-* directory; "
                f"found {len(releases)}."
            )

        downloaded_release = releases[0].name
        data.mkdir()
        database = data / "checkv-db"
        releases[0].rename(database)
        shutil.rmtree(downloads)

        # Build once, before recording provenance.
        index_command = [
            "diamond", "makedb",
            "--in", str(database / "genome_db" / "checkv_reps.faa"),
            "--db", str(database / "genome_db" / "checkv_reps"),
            "--threads", str(args.threads),
        ]
        subprocess.run(index_command, check=True)
        post_setup_commands.append(index_command)

    check_required_files(data)
    files = manifest(data)
    assessment = assess(files, expectation, args.policy)

    provenance = {
        "schema_version": 1,
        "database": NAME,
        "installed_at":  datetime.now(timezone.utc).isoformat(),
        "setup_command": command,
        "post_setup_commands": post_setup_commands,
        "installation_mode": "direct" if args.direct else "staging",
        "validation": {
            "native_setup": "passed",
            "nonempty_database": "passed",
        },
        "files": files,
        "expectation_assessment": assessment,
    }
    if NAME == "checkv":
        provenance["downloaded_release_directory"] = downloaded_release

    # Completion metadata is written only after setup and checks succeed.
    write_json(build / f"{NAME}.json", provenance)

    if not args.direct:
        staging.rename(published)


def validate_installation(published):
    provenance_path = published / f"{NAME}.json"

    try:
        if published.is_symlink() or not published.is_dir():
            raise ValueError("Published installation is not a regular directory.")
        if provenance_path.is_symlink():
            raise ValueError("Provenance must not be a symlink.")

        provenance = json.loads(
            provenance_path.read_text(encoding="utf-8")
        )
        if (
            provenance["schema_version"] != 1
            or provenance["database"] != NAME
            or not isinstance(provenance["files"], dict)
            or not provenance["files"]
            or provenance["validation"]["native_setup"] != "passed"
            or not isinstance(provenance["installed_at"], str)
        ):
            raise ValueError("Invalid installation provenance.")

        check_required_files(published / "data")
        actual = manifest(published / "data")
        expected = provenance["files"]

        if actual != expected:
            differences = sorted(
                name
                for name in actual.keys() | expected.keys()
                if actual.get(name) != expected.get(name)
            )
            raise ValueError(
                "File inventory or contents differ: "
                + ", ".join(differences[:10])
            )

        return provenance, actual

    except (OSError, ValueError, KeyError, TypeError) as error:
        raise rebuild_error(published, str(error)) from error


def verify(args):
    published = args.root / NAME
    provenance_path = published / f"{NAME}.json"

    provenance, actual = validate_installation(published)

    expectation = load_expectation(args.expectation)
    assessment = assess(actual, expectation, args.policy)

    result = {
        "schema_version": 1,
        "database": NAME,
        "installation": {
            "path": str(published),
            "data": str(published / "data"),
            "provenance": str(provenance_path),
            "installed_at": provenance["installed_at"],
        },
        "integrity_check": {
            "status": "passed",
            "method": "sha256",
        },
        "expectation_assessment": assessment,
    }
    if NAME == "checkv":
        result["installation"]["downloaded_release_directory"] = (
            provenance.get("downloaded_release_directory")
        )

    write_json(args.check, result)


def main():
    global NAME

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
        command.add_argument(
            "--database",
            choices=("virsorter2", "genomad", "checkv"),
            default="virsorter2",
        )

        if name == "setup":
            command.add_argument("--threads", type=int, default=4)
            command.add_argument("--direct", action="store_true")
        else:
            command.add_argument("--check", type=Path, required=True)

    args = parser.parse_args()
    NAME = args.database
    args.root = args.root.expanduser().resolve()

    try:
        {"setup": setup, "verify": verify}[args.command](args)
    except (
        OSError, ValueError, KeyError, TypeError,
        yaml.YAMLError, subprocess.CalledProcessError,
    ) as error:
        parser.exit(1, f"ERROR: {error}\n")


if __name__ == "__main__":
    main()
