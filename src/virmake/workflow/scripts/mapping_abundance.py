"""Export existing coverage-derived fractions with supplied vOTU taxonomy."""

import os
import tempfile
import csv
from decimal import Decimal, InvalidOperation
from pathlib import Path

RANKS = (
    "realm", "kingdom", "phylum", "class",
    "order", "family", "subfamily", "genus",
)

DENOMINATOR = "sum_of_breadth_filtered_median_binned_coverage_over_votu_reference"


def read_table(path, delimiter):
    path = Path(path)
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter=delimiter, strict=True)
        header = next(reader, None)
        if (
            not header
            or any(not field.strip() for field in header)
            or len(header) != len(set(header))
        ):
            raise ValueError(f"{path}: invalid header")

        rows = []
        for line, fields in enumerate(reader, start=2):
            if len(fields) != len(header):
                raise ValueError(f"{path}:{line}: invalid row width")
            rows.append(dict(zip(header, fields)))
    return header, rows


def abundance_literal(value):
    # readr writes unavailable numeric results as NA. A zero denominator
    # can produce NaN. Export these as unavailable, never as zero.
    if value in {"", "NA", "NaN"}:
        return ""

    try:
        number = Decimal(value)
    except InvalidOperation as error:
        raise ValueError(f"invalid abundance: {value!r}") from error

    if not number.is_finite() or number < 0 or number > 1:
        raise ValueError(f"invalid abundance fraction: {value!r}")
    return value


def build_profile(abundance_file, taxonomy_file, sample_id):
    header, abundance = read_table(abundance_file, "\t")
    if header[0] != "vOTU":
        raise ValueError("abundance table must start with vOTU")
    if sample_id == "vOTU" or sample_id not in header[1:]:
        raise ValueError(f"missing abundance sample: {sample_id!r}")

    taxonomy_header, taxonomy_rows = read_table(taxonomy_file, ",")
    required = {"Genome", *(rank + "_prediction" for rank in RANKS)}
    if not required.issubset(taxonomy_header):
        raise ValueError("taxonomy table lacks required prediction columns")

    taxonomy = {}
    for row in taxonomy_rows:
        identifier = row["Genome"]
        if not identifier.strip() or identifier in taxonomy:
            raise ValueError("empty or duplicate taxonomy Genome")
        taxonomy[identifier] = row

    records = []
    seen = set()
    for row in abundance:
        identifier = row["vOTU"]
        if not identifier.strip() or identifier in seen:
            raise ValueError("empty or duplicate abundance vOTU")
        seen.add(identifier)
        assignment = taxonomy.get(identifier, {})
        records.append(
            [
                identifier,
                *(assignment.get(rank + "_prediction", "") for rank in RANKS),
                abundance_literal(row[sample_id]),
            ]
        )
    return records


def write_profile(destination, records):
    """Stage a complete profile before replacing its published destination."""
    destination = Path(destination).absolute()

    for ancestor in destination.parents:
        if ancestor.is_symlink():
            raise ValueError(
                f"profile destination has a directory symlink: {ancestor}"
            )
        if ancestor.exists() and not ancestor.is_dir():
            raise ValueError(f"expected directory: {ancestor}")

    if destination.is_symlink():
        raise ValueError(f"publication over symlink: {destination}")
    if destination.exists() and not destination.is_file():
        raise ValueError(f"expected profile file: {destination}")

    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            newline="",
            dir=destination.parent,
            prefix=f".{destination.name}.",
            delete=False,
        ) as handle:
            temporary = Path(handle.name)
            handle.write("# schema_version=1.0\n")
            handle.write("# ranks=" + ",".join(RANKS) + "\n")
            handle.write("# units=fraction\n")
            handle.write("# denominator=" + DENOMINATOR + "\n")

            # Reference membership has not yet been validated against FASTA.
            # Do not claim that this is a complete reference profile.
            handle.write("# completeness=subset\n")

            writer = csv.writer(
                handle,
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writerow(["feature_id", *RANKS, "abundance"])
            writer.writerows(records)

        os.replace(temporary, destination)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def main():
    records = build_profile(
        snakemake.input.abundance,
        snakemake.input.taxonomy,
        snakemake.wildcards.sample,
    )
    write_profile(snakemake.output.profile, records)


if __name__ == "__main__":
    main()
