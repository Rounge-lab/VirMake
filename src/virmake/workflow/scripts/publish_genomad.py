"""Publish the unique geNomad virus summary pair."""

import argparse
import shutil
from pathlib import Path


def publish_genomad(
    workdir: str | Path,
    fasta: str | Path,
    table: str | Path,
) -> None:
    root = Path(workdir)
    tables = sorted(root.glob("*_summary/*_virus_summary.tsv"))

    if len(tables) != 1:
        raise ValueError(
            f"expected one geNomad virus summary table in {root}, "
            f"found {len(tables)}"
        )

    source_table = tables[0]
    prefix = source_table.name.removesuffix("_virus_summary.tsv")
    source_fasta = source_table.with_name(f"{prefix}_virus.fna")

    if not source_fasta.is_file():
        raise ValueError(f"missing geNomad virus FASTA: {source_fasta}")

    destination_fasta = Path(fasta)
    destination_table = Path(table)
    destination_fasta.parent.mkdir(parents=True, exist_ok=True)
    destination_table.parent.mkdir(parents=True, exist_ok=True)

    # An empty FASTA is valid when no viruses were identified.
    shutil.copyfile(source_fasta, destination_fasta)
    shutil.copyfile(source_table, destination_table)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", required=True)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--table", required=True)
    args = parser.parse_args()

    publish_genomad(args.workdir, args.fasta, args.table)


if __name__ == "__main__":
    main()
