"""Manage DRAM database configuration and installation lifecycle."""

import argparse
import json
import shutil
import sqlite3
import sys
from datetime import datetime, timezone
from pathlib import Path

import tool_database as common

common.NAME = "dram"

REQUIRED_PATHS = {
    "search_databases": {
        "kofam_hmm",
        "kofam_ko_list",
        "pfam",
        "dbcan",
        "viral",
        "peptidase",
        "vogdb",
    },
    "database_descriptions": {
        "pfam_hmm",
        "dbcan_fam_activities",
        "dbcan_subfam_ec",
        "vog_annotations",
    },
    "dram_sheets": {
        "genome_summary_form",
        "module_step_form",
        "etc_module_database",
        "function_heatmap_form",
        "amg_database",
    },
}

HMM_DATABASES = {"kofam_hmm", "dbcan", "vogdb"}
MMSEQS_DATABASES = {"pfam", "viral", "peptidase"}


def initialize_config(path):
    """Create a clean installer-owned DRAM 1.5.0 configuration."""
    if path.exists() or path.is_symlink():
        raise ValueError(
            f"Refusing to overwrite existing setup configuration: {path}"
        )

    document = {
        "search_databases": {},
        "database_descriptions": {},
        "dram_sheets": {},
        "dram_version": "1.5.0",
        "description_db": None,
        "setup_info": {},
        "log_path": None,
    }

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8") as stream:
        stream.write(json.dumps(document, indent=2) + "\n")


def check_search_database(data, key, reference):
    """Check basic native family structure, not complete search usability."""
    if key in HMM_DATABASES:
        suffixes = (".h3f", ".h3i", ".h3m", ".h3p")
    elif key in MMSEQS_DATABASES:
        suffixes = (".dbtype", ".index")
    else:
        suffixes = ()

    for suffix in suffixes:
        referenced_file(data, str(reference) + suffix)


def check_config_section(data, document, section):
    values = document.get(section)
    if not isinstance(values, dict):
        raise ValueError(f"DRAM config lacks mapping: {section}")

    for key in REQUIRED_PATHS[section]:
        if values.get(key) is None:
            raise ValueError(
                f"Required DRAM configuration reference is unset: "
                f"{section}.{key}"
            )

    for key, value in values.items():
        if value is None:
            continue

        reference = referenced_file(data, value)
        if section == "search_databases":
            check_search_database(data, key, reference)


def check_description_database(reference):
    """Run SQLite integrity checking using a read-only connection."""
    uri = reference.resolve(strict=True).as_uri() + "?mode=ro"

    try:
        with sqlite3.connect(uri, uri=True) as connection:
            connection.execute("PRAGMA query_only = ON")
            result = connection.execute(
                "PRAGMA integrity_check"
            ).fetchall()
    except sqlite3.Error as error:
        raise ValueError(
            f"Could not validate DRAM description database: {error}"
        ) from error

    if result != [("ok",)]:
        raise ValueError(
            f"DRAM description database integrity check failed: {result}"
        )


def validate_native_config(data):
    """Validate the selected DRAM database configuration and payload."""
    if data.is_symlink() or not data.is_dir():
        raise ValueError(
            f"DRAM data directory is missing or invalid: {data}"
        )

    config_path = data / "DRAM.config"
    if config_path.is_symlink() or not config_path.is_file():
        raise ValueError(
            f"DRAM native config is missing or invalid: {config_path}"
        )

    document = json.loads(config_path.read_text(encoding="utf-8"))
    if not isinstance(document, dict):
        raise ValueError("DRAM config must be a JSON mapping.")

    if document.get("dram_version") != "1.5.0":
        raise ValueError("Expected a DRAM 1.5.0 native configuration.")

    for section in REQUIRED_PATHS:
        check_config_section(data, document, section)

    searches = document["search_databases"]
    for key in ("kegg", "uniref"):
        if searches.get(key) is not None:
            raise ValueError(
                f"Unexpected {key} database for VirMake's current "
                "DRAM setup selection."
            )

    description = referenced_file(
        data,
        document.get("description_db"),
    )
    check_description_database(description)

    if document.get("log_path") is not None:
        raise ValueError(
            "Published DRAM configuration must have log_path set to null."
        )

    if not isinstance(document.get("setup_info"), dict):
        raise ValueError("DRAM config lacks setup_info metadata.")

    return document


def referenced_file(data, value):
    """Require an absolute reference to a nonempty internal regular file."""
    if not isinstance(value, str) or not value:
        raise ValueError(f"Invalid DRAM database reference: {value!r}")

    reference = Path(value)
    if not reference.is_absolute():
        raise ValueError(
            f"DRAM database reference must be absolute: {value}"
        )

    try:
        target = reference.resolve(strict=True)
        target.relative_to(data.resolve(strict=True))
    except (OSError, RuntimeError, ValueError) as error:
        raise ValueError(
            f"DRAM database reference is missing or escapes data/: {value}"
        ) from error

    if not target.is_file() or target.stat().st_size == 0:
        raise ValueError(
            f"DRAM database reference is not a nonempty regular file: {value}"
        )

    return reference


def published_path(args):
    return args.root / "dram"


def validate_published(args):
    published = published_path(args)
    provenance, actual = common.validate_installation(published)

    try:
        document = validate_native_config(published / "data")
    except (OSError, ValueError, KeyError, TypeError) as error:
        raise common.rebuild_error(published, str(error)) from error

    return provenance, actual, document


def prepare(args):
    """Reuse completed installations or initialize an owned direct build."""
    published = published_path(args)
    expectation = common.load_expectation(args.expectation)

    if published.is_symlink():
        raise common.rebuild_error(
            published, "Published directory is a symlink."
        )

    if published.exists():
        if not published.is_dir():
            raise common.rebuild_error(
                published, "Published path is not a directory."
            )

        provenance = published / "dram.json"
        if provenance.exists() or provenance.is_symlink():
            _, actual, _ = validate_published(args)
            common.assess(actual, expectation, args.policy)

            if common.is_owned_incomplete_build(published):
                (published / common.BUILD_MARKER).unlink()

            print("reuse")
            return

        if common.is_owned_incomplete_build(published):
            shutil.rmtree(published)
        elif not any(published.iterdir()):
            published.rmdir()
        else:
            raise common.rebuild_error(
                published,
                "Existing directory has no provenance and no recognized "
                "incomplete-build marker.",
            )

    published.mkdir(parents=True)
    common.write_json(
        published / common.BUILD_MARKER,
        common.build_marker_document(published),
    )

    (published / "downloads").mkdir()
    initialize_config(published / "setup.config")
    print("build")


def normalize_native_config(data):
    """Keep native absolute paths, but remove installer logging state."""
    config_path = data / "DRAM.config"
    if config_path.is_symlink() or not config_path.is_file():
        raise ValueError(f"Invalid native configuration: {config_path}")

    document = json.loads(config_path.read_text(encoding="utf-8"))
    if not isinstance(document, dict):
        raise ValueError("DRAM config must be a JSON mapping.")

    document["log_path"] = None
    common.write_json(config_path, document)


def record(args):
    """Publish completion provenance after native acquisition succeeds."""
    published = published_path(args)
    provenance_path = published / "dram.json"

    if published.is_symlink() or not published.is_dir():
        raise ValueError(f"Invalid direct installation: {published}")
    if provenance_path.exists() or provenance_path.is_symlink():
        raise ValueError("Refusing to regenerate existing DRAM provenance.")
    if not common.is_owned_incomplete_build(published):
        raise ValueError("Direct installation has no recognized ownership marker.")

    data = published / "data"
    normalize_native_config(data)
    common.normalize_database_links(data)
    native = validate_native_config(data)

    files = common.manifest(data)
    expectation = common.load_expectation(args.expectation)
    assessment = common.assess(files, expectation, args.policy)

    # Scratch state is outside the scientific payload. Remove it before
    # writing completion provenance.
    downloads = published / "downloads"
    setup_config = published / "setup.config"
    if downloads.is_symlink() or not downloads.is_dir():
        raise ValueError(f"Invalid download scratch directory: {downloads}")
    if setup_config.is_symlink() or not setup_config.is_file():
        raise ValueError(f"Invalid setup configuration: {setup_config}")

    shutil.rmtree(downloads)
    setup_config.unlink()

    document = {
        "schema_version": 1,
        "database": "dram",
        "installed_at": datetime.now(timezone.utc).isoformat(),
        "tool_version": native["dram_version"],
        "installation_mode": "direct",
        "manifest_exclusions": [],
        "setup_command": [
            "DRAM-setup.py",
            "prepare_databases",
            "--output_dir",
            str(data),
            "--verbose",
            "--skip_uniref",
            "--threads",
            str(args.threads),
            "--vogdb_loc",
            str(published / "downloads" / "vog.hmm.tar.gz"),
        ],
        "post_setup_commands": [
            [
                "DRAM-setup.py",
                "export_config",
                "--output_file",
                str(data / "DRAM.config"),
            ],
        ],
        "acquisition": {
            "vog_url": args.vog_url,
            "vog_archive_layout": "repacked-top-level-hmm",
            "download_host_patch": {
                "bcb.unl.edu": "pro.unl.edu",
                "fileshare.csb.univie.ac.at": "fileshare.lisc.univie.ac.at",
            },
        },
        "native_setup_info": native["setup_info"],
        "validation": {
            "native_setup": "passed",
            "native_configuration_and_file_structure": "passed",
            "description_sqlite_integrity": "passed",
            "nonempty_database": "passed",
        },
        "files": files,
        "expectation_assessment": assessment,
    }

    common.write_json(provenance_path, document)
    (published / common.BUILD_MARKER).unlink()


def verify(args):
    """Validate the published payload before writing successful outputs."""
    published = published_path(args)
    provenance, actual, native = validate_published(args)

    expectation = common.load_expectation(args.expectation)
    assessment = common.assess(actual, expectation, args.policy)

    result = {
        "schema_version": 1,
        "database": "dram",
        "installation": {
            "path": str(published),
            "data": str(published / "data"),
            "provenance": str(published / "dram.json"),
            "installed_at": provenance["installed_at"],
            "tool_version": provenance["tool_version"],
            "native_setup_info": native["setup_info"],
        },
        "integrity_check": common.integrity_summary(actual),
        "manifest_policy": {
            "hash_max_bytes": common.HASH_MAX_BYTES,
            "verification_method_source": "recorded-per-file-fields",
        },
        "expectation_assessment": assessment,
        "verified_at": datetime.now(timezone.utc).isoformat(),
    }

    # Native references already use the final direct-installation prefix.
    common.write_json(args.config, native)
    common.write_json(args.check, result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)

    initialize = commands.add_parser("initialize-config")
    initialize.add_argument("--config", type=Path, required=True)

    for name in ("prepare", "record", "verify"):
        command = commands.add_parser(name)
        command.add_argument("--root", type=Path, required=True)
        command.add_argument("--expectation", type=Path, required=True)
        command.add_argument(
            "--policy",
            choices=("permissive", "strict"),
            default="permissive",
        )

        if name == "record":
            command.add_argument("--threads", type=int, required=True)
            command.add_argument("--vog-url", required=True)
        elif name == "verify":
            command.add_argument("--config", type=Path, required=True)
            command.add_argument("--check", type=Path, required=True)

    args = parser.parse_args()
    if hasattr(args, "root"):
        args.root = args.root.expanduser().resolve()

    try:
        if args.command == "initialize-config":
            initialize_config(args.config)
        else:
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
        common.yaml.YAMLError,
    ) as error:
        parser.exit(1, f"ERROR: {error}\n")


if __name__ == "__main__":
    main()
