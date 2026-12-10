"""Publish the declared MetaQUAST tables."""

import argparse
import os
import shutil
import tempfile
from pathlib import Path

from assembly_spec import SUMMARY_TABLES


def publish_metaquast(workdir, destination):
    root = Path(workdir)
    destination = Path(destination)

    pairs = [
        (
            root / "combined_reference" / "report.tsv",
            destination / "report.tsv",
        ),
        *(
            (
                root / "summary" / "TSV" / name,
                destination / "summary" / name,
            )
            for name in SUMMARY_TABLES
        ),
    ]

    # Check every source before touching any published table.
    for source, _ in pairs:
        if not source.is_file() or source.stat().st_size == 0:
            raise ValueError(f"missing or empty MetaQUAST table: {source}")

    staged = []
    try:
        for source, target in pairs:
            target.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.NamedTemporaryFile(
                dir=target.parent,
                prefix=f".{target.name}.",
                delete=False,
            ) as handle:
                temporary = Path(handle.name)
            staged.append((temporary, target))
            shutil.copyfile(source, temporary)

        for temporary, target in staged:
            os.replace(temporary, target)
    finally:
        for temporary, _ in staged:
            temporary.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", required=True)
    parser.add_argument("--destination", required=True)
    args = parser.parse_args()

    publish_metaquast(args.workdir, args.destination)


if __name__ == "__main__":
    main()
