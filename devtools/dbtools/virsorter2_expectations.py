#!/usr/bin/env python3
"""Check or explicitly update the VirSorter2 payload baseline."""

import argparse
import difflib
import hashlib
import os
import sys
import tempfile
from pathlib import Path

TREES = ("group", "hmm", "rbs")
SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_EXPECTATION = SCRIPT_DIR / "expected" / "virsorter2.sha256"


def payload_manifest(database):  # noqa: C901
    """Return a sorted SHA-256 manifest of regular payload files."""
    database = database.resolve(strict=True)
    if not database.is_dir():
        raise ValueError(f"not a database directory: {database}")

    files = []
    for name in TREES:
        tree = database / name
        if tree.is_symlink() or not tree.is_dir():
            raise ValueError(f"missing directory or symlinked payload tree: {tree}")

        tree_files = []
        for directory, directories, filenames in os.walk(
            tree, followlinks=False, onerror=raise_walk_error
        ):
            directory = Path(directory)

            for entry in directories:
                path = directory / entry
                if path.is_symlink():
                    raise ValueError(f"payload contains a symlink: {path}")

            for entry in filenames:
                path = directory / entry
                if path.is_symlink() or not path.is_file():
                    raise ValueError(f"payload is not a regular file: {path}")

                relative = path.relative_to(database).as_posix()
                if any(character in relative for character in "\n\r\\"):
                    raise ValueError(f"unsupported payload filename: {relative!r}")
                tree_files.append((relative, path))

        if not tree_files:
            raise ValueError(f"payload tree contains no files: {tree}")
        files.extend(tree_files)

    lines = []
    for relative, path in sorted(files):
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for block in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(block)
        lines.append(f"{digest.hexdigest()}  {relative}\n")

    return "".join(lines)


def raise_walk_error(error):
    raise error


def validate_expectation(text):
    """Reject malformed or incomplete expectations."""
    paths = []
    for line in text.splitlines():
        digest, separator, relative = line.partition("  ")
        if (
            not separator
            or len(digest) != 64
            or any(character not in "0123456789abcdef" for character in digest)
            or not relative
            or any(character in relative for character in "\r\\")
        ):
            raise ValueError(f"malformed expectation line: {line!r}")

        parts = relative.split("/")
        if (
            parts[0] not in TREES
            or len(parts) < 2
            or any(part in ("", ".", "..") for part in parts)
        ):
            raise ValueError(f"invalid expectation path: {relative!r}")
        paths.append(relative)

    if paths != sorted(set(paths)):
        raise ValueError("expectation paths must be unique and sorted")

    if {path.split("/")[0] for path in paths} != set(TREES):
        raise ValueError("expectation must include all three payload trees")

    if not text.endswith("\n"):
        raise ValueError("expectation must end with a newline")


def atomic_write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            newline="\n",
            dir=path.parent,
            prefix=f".{path.name}.",
            delete=False,
        ) as handle:
            temporary = Path(handle.name)
            handle.write(text)
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("check", "update"))
    parser.add_argument("database", type=Path, help="native database root")
    parser.add_argument(
        "--expectation",
        type=Path,
        default=DEFAULT_EXPECTATION,
        help="manifest path (default: devtools/dbtools/expected/virsorter2.sha256)",
    )
    args = parser.parse_args()

    try:
        actual = payload_manifest(args.database)

        if args.command == "update":
            atomic_write(args.expectation, actual)
            print(f"Updated expectation: {args.expectation}")
            print(f"Payload files: {len(actual.splitlines())}")
            print("Review the manifest diff before committing.")
            return 0

        expected = args.expectation.read_text(encoding="utf-8")
        validate_expectation(expected)

        if actual != expected:
            sys.stdout.writelines(
                difflib.unified_diff(
                    expected.splitlines(keepends=True),
                    actual.splitlines(keepends=True),
                    fromfile=str(args.expectation),
                    tofile="observed VirSorter2 payload",
                )
            )
            print("FAIL: VirSorter2 payload differs from expectation.", file=sys.stderr)
            return 1

        print(f"PASS: VirSorter2 payload matches ({len(actual.splitlines())} files).")
        return 0

    except (OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
