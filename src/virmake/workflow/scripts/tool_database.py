"""Install and verify shared tool-native databases."""

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import yaml
from datetime import datetime, timezone
from pathlib import Path, PurePosixPath


# New installations hash small files only. Existing provenance determines
# verification strength independently of this threshold.
HASH_MAX_BYTES = 100 * 1024 * 1024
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


def internal_file_target(path, data):
    try:
        target = path.resolve(strict=True)
        target.relative_to(data.resolve(strict=True))
    except (OSError, RuntimeError, ValueError) as error:
        raise ValueError(
            f"Database symlink is broken, cyclic, or escapes data directory: "
            f"{path}"
        ) from error

    if not target.is_file():
        raise ValueError(
            f"Database symlink must resolve to a regular file: {path}"
        )

    return target


def normalize_database_links(data):
    """Make internal file links relocatable before recording provenance."""
    def traversal_error(error):
        raise error

    for directory, directories, filenames in os.walk(
        data,
        followlinks=False,
        onerror=traversal_error,
    ):
        parent = Path(directory)

        if parent == data:
            directories[:] = [
                name
                for name in directories
                if name not in excluded_runtime_paths()
            ]

        for name in directories:
            path = parent / name
            if path.is_symlink():
                raise ValueError(
                    f"Database directory symlinks are unsupported: {path}"
                )

        for name in filenames:
            path = parent / name
            if not path.is_symlink():
                continue

            target = internal_file_target(path, data)
            link = os.readlink(path)

            if os.path.isabs(link):
                relative_target = os.path.relpath(target, start=path.parent)
                path.unlink()
                path.symlink_to(relative_target)


def excluded_runtime_paths():
    """Runtime environments are not scientific database content."""
    return {"conda_envs"} if NAME == "virsorter2" else set()


def check_runtime_environments(data):
    """Check environment structure; this is not a full usability test."""
    if NAME != "virsorter2":
        return

    environments = data / "conda_envs"
    if environments.is_symlink() or not environments.is_dir():
        raise ValueError(
            f"VirSorter2 runtime environment directory is missing or invalid: "
            f"{environments}"
        )

    # Do not hash Conda environment contents. They contain legitimate symlinks
    # and platform-specific files, and are installed at their final prefix.
    for directory, directories, files in os.walk(environments, followlinks=False):
        parent = Path(directory)
        for name in directories + files:
            path = parent / name
            if path.is_symlink() and not path.exists():
                raise ValueError(f"Broken runtime environment symlink: {path}")


def vcontact3_metadata(data, requested_release="latest"):
    """Validate native metadata and resolve the installed release.

    This checks ordinary file references and MMseqs family structure.
    It is not a substitute for a native database usability smoke test.
    """
    candidates = [
        path
        for path in data.glob("*.json")
        if path.stem.isdecimal()
        and path.is_file()
        and not path.is_symlink()
    ]

    if len(candidates) != 1:
        raise ValueError(
            "Expected exactly one native numeric release JSON; "
            f"found {len(candidates)}."
        )

    metadata_path = candidates[0]
    release = metadata_path.stem
    requested = str(requested_release)

    if requested != "latest" and requested != release:
        raise ValueError(
            f"Requested vConTACT3 release {requested}, but installation "
            f"contains {release}. Explicitly rebuild to change releases."
        )

    document = json.loads(metadata_path.read_text(encoding="utf-8"))

    if (
        not isinstance(document, dict)
        or set(document) != {release}
        or not isinstance(document[release], dict)
    ):
        raise ValueError("Invalid vConTACT3 release metadata.")

    native = document[release]
    refseq = native.get("RefSeq")
    vogdb = native.get("VOGDB")

    if not isinstance(refseq, dict) or not isinstance(vogdb, dict):
        raise ValueError("Native metadata lacks RefSeq or VOGDB.")

    domains = refseq.get("domains")
    if (
        not isinstance(domains, dict)
        or not isinstance(domains.get("prokaryotes"), dict)
    ):
        raise ValueError("Native metadata lacks the prokaryotes domain.")

    prokaryotes = domains["prokaryotes"]
    for key in ("Genomes Report", "gene2genome", "proteins", "nucleotides"):
        if not isinstance(prokaryotes.get(key), str):
            raise ValueError(f"Missing prokaryotes metadata field: {key}")

    identities = prokaryotes.get("identities")
    if not isinstance(identities, dict) or not identities:
        raise ValueError("Missing prokaryotes identity databases.")

    for key in ("mmseqs_db", "host_domain", "rank_exclusivity"):
        if not isinstance(vogdb.get(key), str):
            raise ValueError(f"Missing VOGDB metadata field: {key}")

    root = data.resolve(strict=True)
    prefixes = []
    ordinary = []

    def resolve_reference(value):
        relative = PurePosixPath(value)
        if (
            not value
            or "\\" in value
            or relative.is_absolute()
            or ".." in relative.parts
            or relative.parts[0] != f"v{release}"
        ):
            raise ValueError(f"Invalid native database reference: {value!r}")

        path = data.joinpath(*relative.parts)
        try:
            path.resolve().relative_to(root)
        except (OSError, RuntimeError, ValueError) as error:
            raise ValueError(
                f"Native database reference escapes data/: {value}"
            ) from error
        return path

    def walk(node):
        if not isinstance(node, dict):
            raise ValueError("Unexpected native metadata structure.")

        for key, value in node.items():
            if isinstance(value, dict):
                walk(value)
            elif isinstance(value, str):
                if key == "base_url":
                    # Descriptive acquisition metadata, not a local file.
                    continue
                path = resolve_reference(value)
                if key in {"db", "cluster", "mmseqs_db"}:
                    prefixes.append(path)
                else:
                    ordinary.append(path)
            else:
                raise ValueError(f"Unexpected metadata value for {key!r}")

    walk(native)

    for path in ordinary:
        if not path.is_file():
            raise ValueError(f"Missing native database file: {path}")

    for prefix in prefixes:
        # These are basic family checks, not complete MMseqs validation.
        for suffix in (".dbtype", ".index"):
            companion = Path(str(prefix) + suffix)
            if not companion.is_file():
                raise ValueError(
                    f"Missing MMseqs database companion: {companion}"
                )

        numbered = [
            path
            for path in prefix.parent.glob(prefix.name + ".*")
            if path.name[len(prefix.name) + 1:].isdecimal()
            and path.is_file()
        ]
        if not prefix.is_file() and not numbered:
            raise ValueError(f"Missing MMseqs database payload: {prefix}")

    return {
        "resolved_release": release,
        "native_metadata_relative_path": metadata_path.name,
    }


def manifest(data, recorded=None):
    if not data.is_dir() or data.is_symlink():
        raise ValueError(f"Database data directory is missing or invalid: {data}")

    excluded = excluded_runtime_paths()
    files = {}

    def traversal_error(error):
        raise error

    for directory, directories, filenames in os.walk(
        data,
        followlinks=False,
        onerror=traversal_error,
    ):
        parent = Path(directory)

        if parent == data:
            directories[:] = [
                name for name in directories if name not in excluded
            ]

        for name in directories:
            path = parent / name
            if path.is_symlink():
                raise ValueError(
                    f"Database directory symlinks are unsupported: {path}"
                )

        for name in filenames:
            path = parent / name
            record = {}

            if path.is_symlink():
                target = internal_file_target(path, data)
                link = os.readlink(path)

                if os.path.isabs(link):
                    raise ValueError(
                        f"Absolute database symlink is not relocatable: {path}"
                    )

                record["symlink_target"] = link
            else:
                target = path
                if not target.is_file():
                    raise ValueError(f"Unexpected database entry: {path}")

            name = path.relative_to(data).as_posix()
            size = target.stat().st_size
            record["size"] = size

            if recorded is None:
                hash_file = size <= HASH_MAX_BYTES
            else:
                # Preserve the recorded method, including legacy manifests
                # that hash every file. New/additional files need only be
                # inventoried to fail the exact-inventory comparison.
                hash_file = "sha256" in recorded.get(name, {})

            if hash_file:
                record["sha256"] = sha256(target)

            files[name] = record

    if not files:
        raise ValueError("Database contains no files.")

    return dict(sorted(files.items()))


def validate_recorded_manifest(files):
    """Reject malformed provenance before choosing verification methods."""
    for name, details in files.items():
        if (
            not isinstance(name, str)
            or not name
            or "\\" in name
            or PurePosixPath(name).is_absolute()
            or ".." in PurePosixPath(name).parts
            or not isinstance(details, dict)
            or "size" not in details
            or set(details) - {"size", "sha256", "symlink_target"}
        ):
            raise ValueError(f"Invalid recorded file entry: {name!r}")

        size = details["size"]
        if (
            not isinstance(size, int)
            or isinstance(size, bool)
            or size < 0
        ):
            raise ValueError(f"Invalid recorded size: {name}")

        if "sha256" in details:
            checksum = details["sha256"]
            if (
                not isinstance(checksum, str)
                or len(checksum) != 64
                or any(c not in "0123456789abcdef" for c in checksum)
            ):
                raise ValueError(f"Invalid recorded SHA-256: {name}")

        if "symlink_target" in details:
            link = details["symlink_target"]
            if (
                not isinstance(link, str)
                or not link
                or os.path.isabs(link)
            ):
                raise ValueError(f"Invalid recorded symlink: {name}")


def load_expectation(path):
    document = yaml.safe_load(path.read_text(encoding="utf-8"))

    if (
        not isinstance(document, dict)
        or document.get("schema_version") != 1
        or document.get("database") != NAME
    ):
        raise ValueError(f"Invalid {NAME} expectation document.")

    if document.get("inventory_scope", "complete") not in {
        "complete",
        "subset",
    }:
        raise ValueError("inventory_scope must be complete or subset.")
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


def integrity_summary(files):
    hashed = sum("sha256" in details for details in files.values())
    size_only = len(files) - hashed

    if size_only == 0:
        # Preserve the existing output for fully hashed installations.
        return {
            "status": "passed",
            "method": "sha256",
        }

    return {
        "status": "passed",
        "method": (
            "size-and-selective-sha256" if hashed else "size"
        ),
        "sha256_file_count": hashed,
        "size_only_file_count": size_only,
        "limitation": (
            "Size-only checks do not detect same-size content changes."
        ),
    }


def assess(actual, expectation, policy):
    expected = expectation.get("files")
    differences = []

    if expected is None:
        status = "unknown"
        differences.append("No packaged database file baseline is available.")
    else:
        # The expectation describes the complete file inventory.
        scope = expectation.get("inventory_scope", "complete")
        names = (
            actual.keys() | expected.keys()
            if scope == "complete"
            else expected.keys()
        )

        for name in sorted(names):
            if name not in actual:
                differences.append(f"Missing expected file: {name}")
            elif name not in expected:
                differences.append(f"Additional file: {name}")
            else:
                for field, value in expected[name].items():
                    if field not in actual[name]:
                        differences.append(
                            f"{name}: {field} was not calculated "
                            "by the installation validation policy"
                        )
                    elif actual[name][field] != value:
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


BUILD_MARKER = ".virmake-installing.json"


def build_marker_document(published):
    return {
        "schema_version": 1,
        "database": NAME,
        "published_path": str(published),
        "purpose": "incomplete-direct-installation",
    }


def is_owned_incomplete_build(published):
    marker = published / BUILD_MARKER

    if marker.is_symlink() or not marker.is_file():
        return False

    try:
        document = json.loads(marker.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False

    return document == build_marker_document(published)


def setup(args):
    published = args.root / NAME
    staging = args.root / "staging" / NAME

    # VirSorter2 creates Conda environments with installation-specific prefixes.
    direct = args.direct or NAME == "virsorter2"

    # Validate configuration before removing any incomplete build.
    expectation = load_expectation(args.expectation)

    if published.is_symlink():
        raise rebuild_error(published, "Published directory is a symlink.")

    if published.exists():
        if not published.is_dir():
            raise rebuild_error(published, "Published path is not a directory.")

        provenance_path = published / f"{NAME}.json"

        # Completion metadata takes precedence over an incomplete-build marker.
        # A crash after writing provenance must never authorize deletion.
        if provenance_path.exists() or provenance_path.is_symlink():
            provenance, actual = validate_installation(published)
            assess(actual, expectation, args.policy)

            marker = published / BUILD_MARKER
            if is_owned_incomplete_build(published):
                marker.unlink()

            print(
                f"Verified existing {NAME} installation; reusing {published}",
                file=sys.stderr,
            )
            return

        if direct and is_owned_incomplete_build(published):
            print(
                f"Removing installer-owned incomplete build: {published}",
                file=sys.stderr,
            )
            shutil.rmtree(published)
        elif not any(published.iterdir()):
            # Snakemake may create an empty output parent directory.
            published.rmdir()
        else:
            raise rebuild_error(
                published,
                "Existing directory has no completion provenance and no "
                "recognized incomplete-build marker.",
            )

    if staging.is_symlink():
        raise ValueError(f"Refusing to remove a staging symlink: {staging}")

    if staging.exists():
        if not staging.is_dir():
            raise ValueError(f"Staging path is not a directory: {staging}")

        print(f"Removing unfinished staging build: {staging}", file=sys.stderr)
        shutil.rmtree(staging)

    build = published if direct else staging
    build.mkdir(parents=True)

    if direct:
        write_json(
            build / BUILD_MARKER,
            build_marker_document(published),
        )

    data = build / "data"
    post_setup_commands = []

    if NAME == "virsorter2":
        command = [
            "virsorter", "setup",
            "-d", str(data),
            "-j", str(args.threads),
        ]
    elif NAME == "genomad":
        data.mkdir(parents=True, exist_ok=True)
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

    normalize_database_links(data)
    check_runtime_environments(data)
    check_required_files(data)
    files = manifest(data)
    assessment = assess(files, expectation, args.policy)

    provenance = {
        "schema_version": 1,
        "database": NAME,
        "installed_at":  datetime.now(timezone.utc).isoformat(),
        "setup_command": command,
        "post_setup_commands": post_setup_commands,
        "installation_mode": "direct" if direct else "staging",
        "manifest_exclusions": sorted(excluded_runtime_paths()),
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

    if direct:
        (build / BUILD_MARKER).unlink()
    else:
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

        recorded_exclusions = provenance.get("manifest_exclusions", [])
        if recorded_exclusions != sorted(excluded_runtime_paths()):
            raise ValueError(
                "Installation provenance uses a different manifest-exclusion policy."
            )

        check_runtime_environments(published / "data")
        check_required_files(published / "data")
        expected = provenance["files"]
        validate_recorded_manifest(expected)
        actual = manifest(published / "data", recorded=expected)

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
        "integrity_check": integrity_summary(actual),
        "expectation_assessment": assessment,
        "verified_at": datetime.now(timezone.utc).isoformat(),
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
