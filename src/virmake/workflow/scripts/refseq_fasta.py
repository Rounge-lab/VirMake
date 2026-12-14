"""Deterministic, streaming gzip FASTA concatenation.

Input checksum verification is the caller's responsibility.
"""

import argparse
import gzip
from collections.abc import Sequence
from pathlib import Path
from typing import BinaryIO

BUILDER_NAME = "virmake-refseq-fasta"
BUILDER_VERSION = "1"

_DNA_SYMBOLS = frozenset(b"ACGTRYSWKMBDHVNacgtryswkmbdhvn")


def _copy_volume(source: Path, destination: BinaryIO) -> None:
    has_header = False
    has_sequence = False

    with gzip.open(source, "rb") as stream:
        for number, raw_line in enumerate(stream, start=1):
            line = raw_line.removesuffix(b"\n").removesuffix(b"\r")
            location = f"{source}: line {number}"

            if line.startswith(b">"):
                if has_header and not has_sequence:
                    raise ValueError(f"{location}: previous record has no sequence")
                try:
                    description = line[1:].decode("utf-8")
                except UnicodeDecodeError as error:
                    raise ValueError(
                        f"{location}: header is not valid UTF-8"
                    ) from error
                if not description.strip():
                    raise ValueError(f"{location}: empty FASTA header")
                if any(ord(character) < 32 for character in description):
                    raise ValueError(f"{location}: control character in FASTA header")
                has_header = True
                has_sequence = False
            else:
                if not has_header:
                    raise ValueError(f"{location}: expected a FASTA header")
                if not line or not set(line).issubset(_DNA_SYMBOLS):
                    raise ValueError(f"{location}: invalid DNA sequence line")
                has_sequence = True

            destination.write(line + b"\n")

    if not has_header:
        raise ValueError(f"{source}: empty FASTA volume")
    if not has_sequence:
        raise ValueError(f"{source}: final record has no sequence")


def build_fasta(volumes: Sequence[Path], output: Path) -> None:
    """Concatenate ordered gzip FASTA volumes without replacing existing output."""
    if not volumes:
        raise ValueError("at least one source volume is required")

    # Exclusive creation also refuses an existing directory or dangling symlink.
    with output.open("xb") as destination:
        try:
            for volume in volumes:
                _copy_volume(volume, destination)
            destination.flush()
        except BaseException:
            # Close before unlinking, including on Windows.
            destination.close()
            output.unlink()
            raise


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--volume",
        type=Path,
        action="append",
        required=True,
        help="Source gzip FASTA; repeat in declaration order.",
    )
    parser.add_argument("--output", type=Path, required=True)
    arguments = parser.parse_args()

    try:
        build_fasta(arguments.volume, arguments.output)
    except (OSError, EOFError, ValueError) as error:
        parser.exit(1, f"error: {error}\n")


if __name__ == "__main__":
    main()
