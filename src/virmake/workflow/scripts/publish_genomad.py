"""Publish geNomad summary data with one canonical viral FASTA.

The viral FASTA is relocated out of the retained summary directory.
Other summary filenames have only their known input prefix removed.

Sources are read-only. All files are staged before publication starts.
Replacement is atomic per file, not across the complete output set.
"""

import argparse
import os
import shutil
import tempfile
from pathlib import Path


def publish_genomad(
    workdir: str | Path,
    fasta: str | Path,
    summary: str | Path,
) -> None:
    root = Path(workdir)
    summaries = sorted(
        path for path in root.glob("*_summary") if path.is_dir()
    )
    if len(summaries) != 1:
        raise ValueError(
            f"{root}: expected one geNomad summary directory, "
            f"found {len(summaries)}"
        )

    source_summary = summaries[0]
    tables = sorted(source_summary.glob("*_virus_summary.tsv"))
    if len(tables) != 1:
        raise ValueError(
            f"{source_summary}: expected one virus summary table, "
            f"found {len(tables)}"
        )

    source_table = tables[0]
    prefix = source_table.name.removesuffix("_virus_summary.tsv")
    source_fasta = source_table.with_name(f"{prefix}_virus.fna")

    if not source_table.is_file() or source_table.stat().st_size == 0:
        raise ValueError(f"missing or empty virus summary: {source_table}")
    # An empty FASTA is valid after successful identification of no viruses.
    if not source_fasta.is_file():
        raise ValueError(f"missing virus FASTA: {source_fasta}")

    destination_summary = Path(summary)
    pairs = []

    # Materialize file symlinks rather than retaining links into deleted work.
    # Refuse directory symlinks: traversing them could import unrelated trees.
    for directory, directories, files in os.walk(
        source_summary, followlinks=False
    ):
        parent = Path(directory)
        for name in directories:
            if (parent / name).is_symlink():
                raise ValueError(
                    f"unexpected summary directory symlink: {parent / name}"
                )

        for name in sorted(files):
            source = parent / name
            if not source.is_file():
                raise ValueError(f"invalid summary file: {source}")

            # This file is retained only at the canonical FASTA destination.
            if source == source_fasta:
                continue

            relative = source.relative_to(source_summary)
            normalized_name = relative.name.removeprefix(f"{prefix}_")
            if not normalized_name:
                raise ValueError(
                    f"invalid normalized summary filename: {source}"
                )

            normalized = relative.with_name(normalized_name)
            pairs.append((source, destination_summary / normalized))

    pairs.append((source_fasta, Path(fasta)))

    destinations = [target.absolute() for _, target in pairs]
    if len(destinations) != len(set(destinations)):
        raise ValueError("geNomad publication destinations overlap")

    # A changed output inventory must not silently leave stale summary files.
    # Historical output trees are not removed automatically.
    if destination_summary.exists():
        expected = {
            target.relative_to(destination_summary)
            for _, target in pairs
            if target.is_relative_to(destination_summary)
        }
        existing = set()
        for directory, directories, files in os.walk(
            destination_summary, followlinks=False
        ):
            parent = Path(directory)
            for name in directories + files:
                if (parent / name).is_symlink():
                    raise ValueError(
                        f"refusing publication over symlink: {parent / name}"
                    )
            existing.update(
                (parent / name).relative_to(destination_summary)
                for name in files
            )
        unexpected = existing - expected
        if unexpected:
            raise ValueError(
                "existing geNomad summary contains files outside the "
                "current inventory: "
                + ", ".join(sorted(str(path) for path in unexpected))
            )

    staged = []
    try:
        for source, target in pairs:
            target.parent.mkdir(parents=True, exist_ok=True)
            if target.is_symlink():
                raise ValueError(f"refusing publication over symlink: {target}")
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


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", required=True)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--summary", required=True)
    args = parser.parse_args()

    publish_genomad(
        args.workdir,
        args.fasta,
        args.summary,
    )


if __name__ == "__main__":
    main()
