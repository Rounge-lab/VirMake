"""Gather selected prediction quality and construct Galah's quality input.

The gathered table contains pipeline-selected prediction records, not native
CheckV quality_summary.tsv records.

Header-only inputs are valid. Missing, empty, malformed, or incompatible
tables fail before any destination is replaced.
"""

import argparse
import csv
import os
import tempfile
from pathlib import Path


REQUIRED_COLUMNS = ("virus_id", "completeness")

CHECKM_COLUMNS = (
    "Bin Id",
    "Marker lineage",
    "# genomes",
    "# markers",
    "# marker sets",
    "0",
    "1",
    "2",
    "3",
    "4",
    "5+",
    "Completeness",
    "Contamination",
    "Strain heterogeneity",
)


def read_tables(paths):
    """Read declared inputs in workflow order, preserving row order."""
    if not paths:
        raise ValueError("at least one prediction-quality table is required")

    columns = None
    rows = []
    seen_ids = set()

    for filename in paths:
        path = Path(filename)
        with path.open(encoding="utf-8", newline="") as handle:
            reader = csv.reader(handle, delimiter="\t")
            try:
                header = next(reader)
            except StopIteration as error:
                raise ValueError(f"{path}: missing table header") from error

            if (
                not header
                or any(not name.strip() for name in header)
                or len(header) != len(set(header))
            ):
                raise ValueError(f"{path}: invalid or duplicate column names")

            missing = set(REQUIRED_COLUMNS) - set(header)
            if missing:
                raise ValueError(
                    f"{path}: missing columns: {', '.join(sorted(missing))}"
                )

            if columns is None:
                columns = header
            elif set(header) != set(columns):
                raise ValueError(
                    f"{path}: incompatible prediction-quality columns"
                )

            for number, values in enumerate(reader, start=2):
                if len(values) != len(header):
                    raise ValueError(
                        f"{path}: row {number}: invalid column count"
                    )

                row = dict(zip(header, values))
                virus_id = row["virus_id"]
                if not virus_id or any(c.isspace() for c in virus_id):
                    raise ValueError(
                        f"{path}: row {number}: invalid virus_id"
                    )
                if virus_id in seen_ids:
                    raise ValueError(
                        f"{path}: duplicate virus_id: {virus_id!r}"
                    )

                seen_ids.add(virus_id)
                rows.append(row)

    return columns, rows


def checkm_rows(rows):
    """Preserve the existing completeness-based Galah quality semantics."""
    for row in rows:
        result = {column: "0" for column in CHECKM_COLUMNS}
        result["Bin Id"] = row["virus_id"]
        # Preserve native missing-value text instead of inventing an estimate.
        result["Completeness"] = row["completeness"]
        result["Contamination"] = "0"
        yield result


def gather_checkv(inputs, gathered, checkm):
    """Stage both outputs before replacing either destination.

    Replacement is atomic per file, not across the complete output pair.
    """
    columns, rows = read_tables(inputs)
    gathered = Path(gathered)
    checkm = Path(checkm)

    if gathered.resolve() == checkm.resolve():
        raise ValueError("gathered and CheckM destinations must differ")

    input_paths = {Path(path).resolve() for path in inputs}
    if gathered.resolve() in input_paths or checkm.resolve() in input_paths:
        raise ValueError("publication must not overwrite an input table")

    staged = []
    try:
        for target, header, records in (
            (gathered, columns, rows),
            (checkm, CHECKM_COLUMNS, checkm_rows(rows)),
        ):
            target.parent.mkdir(parents=True, exist_ok=True)
            if target.is_symlink():
                raise ValueError(
                    f"refusing publication over symlink: {target}"
                )

            with tempfile.NamedTemporaryFile(
                mode="w",
                encoding="utf-8",
                newline="",
                dir=target.parent,
                prefix=f".{target.name}.",
                delete=False,
            ) as handle:
                temporary = Path(handle.name)
                staged.append((temporary, target))
                writer = csv.DictWriter(
                    handle,
                    fieldnames=header,
                    delimiter="\t",
                    lineterminator="\n",
                )
                writer.writeheader()
                writer.writerows(records)

        for temporary, target in staged:
            os.replace(temporary, target)
    finally:
        for temporary, _ in staged:
            temporary.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", action="append", required=True)
    parser.add_argument("--gathered", required=True)
    parser.add_argument("--checkm", required=True)
    args = parser.parse_args()
    gather_checkv(args.input, args.gathered, args.checkm)


if __name__ == "__main__":
    main()
