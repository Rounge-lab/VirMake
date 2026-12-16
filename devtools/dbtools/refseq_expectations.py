"""Check or explicitly update the RefSeq source expectation.

Exit codes:
  0: expectation matched, or update succeeded
  1: validated source differed from the expectation
  2: acquisition, validation, configuration, or update failed
"""

import argparse
import hashlib
import os
import re
import subprocess
import sys
import tempfile
from datetime import UTC, datetime
from pathlib import Path

import yaml

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[1]

EXPECTATION = (
    ROOT
    / "src"
    / "virmake"
    / "resources"
    / "databases"
    / "expected"
    / "refseq-viral-fasta.yaml"
)
BUILDER = ROOT / "src" / "virmake" / "workflow" / "scripts" / "refseq_fasta.py"


def load_expectation(path: Path) -> dict:
    document = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not isinstance(document, dict):
        raise ValueError("expectation must be a mapping")
    if document.get("schema_version") != 1:
        raise ValueError("unsupported expectation schema")
    if document.get("database") != "refseq-viral-fasta":
        raise ValueError("unexpected database identity")

    source = document.get("source")
    if not isinstance(source, dict):
        raise ValueError("source must be a mapping")

    filename = source.get("filename")
    if (
        not isinstance(filename, str)
        or filename in ("", ".", "..")
        or "/" in filename
        or "\\" in filename
    ):
        raise ValueError("source filename must be a plain filename")

    url = source.get("url")
    if (
        not isinstance(url, str)
        or not url.startswith("https://")
        or any(character.isspace() for character in url)
    ):
        raise ValueError("source URL must be an HTTPS URL without whitespace")

    checksum = source.get("sha256")
    if not isinstance(checksum, str) or not re.fullmatch(r"[0-9a-f]{64}", checksum):
        raise ValueError("source SHA-256 must be 64 lowercase hexadecimal digits")

    return document


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def write_expectation(path: Path, document: dict, original: bytes) -> None:
    """Replace the expectation atomically, retaining its file permissions."""
    if path.is_symlink():
        raise ValueError("refusing to update a symlink")
    if path.read_bytes() != original:
        raise ValueError("expectation changed during acquisition; retry")

    contents = yaml.safe_dump(document, sort_keys=False)
    descriptor, name = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
    temporary = Path(name)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            stream.write(contents)
            stream.flush()
            os.fsync(stream.fileno())
        temporary.chmod(path.stat().st_mode & 0o777)
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def run(arguments: argparse.Namespace) -> int:
    path = arguments.expectation.absolute()
    if path.is_symlink():
        raise ValueError("expectation must not be a symlink")

    original = path.read_bytes()
    document = load_expectation(path)
    source = document["source"]

    scratch = arguments.scratch_dir
    if scratch is not None and not scratch.is_dir():
        raise ValueError("scratch directory must already exist")

    with tempfile.TemporaryDirectory(
        prefix="virmake-refseq-", dir=scratch
    ) as directory:
        work = Path(directory)
        downloaded = work / source["filename"]

        print(f"Source: {source['url']}", flush=True)
        subprocess.run(
            [
                "curl",
                "--fail",
                "--location",
                "--proto",
                "=https",
                "--proto-redir",
                "=https",
                "--connect-timeout",
                "30",
                "--max-time",
                "3600",
                "--retry",
                "3",
                "--retry-max-time",
                "14400",
                "--output",
                str(downloaded),
                source["url"],
            ],
            check=True,
        )

        observed = sha256(downloaded)

        # Reading the complete gzip stream validates its integrity. The
        # existing builder also validates FASTA headers and DNA sequences.
        subprocess.run(
            [
                sys.executable,
                str(BUILDER),
                "--volume",
                str(downloaded),
                "--output",
                str(work / "validated.fna"),
            ],
            check=True,
        )

        expected = source["sha256"]
        print("Gzip and FASTA validation: passed")
        print(f"Expected SHA-256: {expected}")
        print(f"Observed SHA-256: {observed}")
        print(
            "These checks do not establish publisher authenticity "
            "or biological correctness."
        )

        if observed == expected:
            print("Expectation matched; no files changed.")
            return 0

        print(
            "WARNING: The downloaded source differs from VirMake's "
            "expectation. This may indicate an upstream update, a different "
            "source artifact, or a corrupted or unexpected download. "
            "The mismatch alone does not identify the cause.",
            file=sys.stderr,
        )

        if not arguments.update:
            print(
                "Review provider release information and any available "
                "checksums. If none are available, an independent repeat "
                "download can help detect inconsistent acquisition, but "
                "does not prove authenticity. Use --update only after review.",
                file=sys.stderr,
            )
            return 1

        document["source"]["sha256"] = observed
        document["baseline"] = {
            "origin": "source downloaded by VirMake expectation devtool",
            "independently_authenticated": False,
            "observed_at": datetime.now(UTC).isoformat(),
        }
        write_expectation(path, document, original)
        print(f"Updated: {path}")
        print(
            "Review the Git diff. No database release, managed build ID, "
            "or installed database was changed."
        )
        return 0


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--update",
        action="store_true",
        help="Update the checksum after successful validation; default is check.",
    )
    parser.add_argument("--expectation", type=Path, default=EXPECTATION)
    parser.add_argument(
        "--scratch-dir",
        type=Path,
        help="Existing scratch directory; otherwise use the system temporary directory.",
    )
    arguments = parser.parse_args()

    try:
        status = run(arguments)
    except (
        OSError,
        ValueError,
        yaml.YAMLError,
        subprocess.CalledProcessError,
    ) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        status = 2
    raise SystemExit(status)


if __name__ == "__main__":
    main()
