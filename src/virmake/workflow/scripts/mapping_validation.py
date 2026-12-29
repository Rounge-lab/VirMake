"""Validate retained native samtools and BBMap outputs."""

import csv
import gzip
from decimal import Decimal, InvalidOperation
from pathlib import Path


COVERAGE_COLUMNS = (
    "#ID",
    "Avg_fold",
    "Length",
    "Ref_GC",
    "Covered_percent",
    "Covered_bases",
    "Plus_reads",
    "Minus_reads",
    "Read_GC",
    "Median_fold",
    "Std_Dev",
)

BINNED_COLUMNS = ("#RefName", "Cov", "Pos", "RunningPos")
HISTOGRAM_COLUMNS = ("#Coverage", "numBases")


def number(text, *, integer=False, maximum=None):
    try:
        value = Decimal(text)
    except InvalidOperation as error:
        raise ValueError(f"invalid numeric value: {text!r}") from error

    if not value.is_finite() or value < 0:
        raise ValueError(f"invalid non-negative value: {text!r}")
    if integer and value != value.to_integral_value():
        raise ValueError(f"invalid integer value: {text!r}")
    if maximum is not None and value > maximum:
        raise ValueError(f"value exceeds {maximum}: {text!r}")
    return value


def _rows(path, expected_header, skip=0):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", strict=True)
        for _ in range(skip):
            if next(reader, None) is None:
                raise ValueError(f"{path}: missing metadata")

        header = next(reader, None)
        if header != list(expected_header):
            raise ValueError(f"{path}: unexpected native header")

        for line, row in enumerate(reader, start=skip + 2):
            if len(row) != len(expected_header):
                raise ValueError(f"{path}:{line}: invalid row width")
            yield row


def validate_covstats(path):
    seen = set()
    for row in _rows(path, COVERAGE_COLUMNS):
        identifier = row[0]
        if not identifier.strip() or identifier in seen:
            raise ValueError(f"{path}: empty or duplicate feature")
        seen.add(identifier)

        for index in (1, 9, 10):
            number(row[index])
        length = number(row[2], integer=True)
        for index in (3, 8):
            number(row[index], maximum=1)
        number(row[4], maximum=100)
        covered = number(row[5], integer=True)
        for index in (6, 7):
            number(row[index], integer=True)

        if covered > length:
            raise ValueError(f"{path}: covered bases exceed feature length")
    return seen


def validate_binned(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", strict=True)
        for expected in ("#Mean", "#STDev"):
            row = next(reader, None)
            if row is None or len(row) != 2 or row[0] != expected:
                raise ValueError(f"{path}: unexpected binned metadata")
            number(row[1])

    features = set()
    bins = set()
    for row in _rows(path, BINNED_COLUMNS, skip=2):
        identifier = row[0]
        if not identifier.strip():
            raise ValueError(f"{path}: empty binned feature")
        number(row[1])
        position = number(row[2], integer=True)
        number(row[3], integer=True)

        key = (identifier, position)
        if key in bins:
            raise ValueError(f"{path}: duplicate feature bin")
        bins.add(key)
        features.add(identifier)
    return features


def validate_histogram(path):
    seen = set()
    for row in _rows(path, HISTOGRAM_COLUMNS):
        coverage = number(row[0], integer=True)
        number(row[1], integer=True)
        if coverage in seen:
            raise ValueError(f"{path}: duplicate histogram coverage")
        seen.add(coverage)


def validate_basecov(path):
    """Validate sectioned base coverage while streaming gzip contents."""
    features = set()
    current = None
    previous_position = None

    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        for line_number, line in enumerate(handle, start=1):
            text = line.rstrip("\r\n")
            if text.startswith("#"):
                identifier = text[1:]
                if not identifier.strip() or identifier in features:
                    raise ValueError(
                        f"{path}:{line_number}: empty or duplicate section"
                    )
                features.add(identifier)
                current = identifier
                previous_position = None
                continue

            fields = text.split("\t")
            if current is None or len(fields) != 2:
                raise ValueError(
                    f"{path}:{line_number}: invalid base coverage row"
                )

            position = number(fields[0], integer=True)
            number(fields[1], integer=True)
            if (
                previous_position is not None
                and position <= previous_position
            ):
                raise ValueError(
                    f"{path}:{line_number}: non-increasing base position"
                )
            previous_position = position

    return features


def validate_flagstat(path):
    required = {
        "total (QC-passed reads + QC-failed reads)",
        "mapped",
        "mapped %",
    }
    seen = set()

    with Path(path).open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", strict=True)
        for row in reader:
            if len(row) != 3:
                raise ValueError(f"{path}: invalid flagstat row width")

            passed, failed, label = row
            if not label.strip() or label in seen:
                raise ValueError(f"{path}: empty or duplicate flagstat label")
            seen.add(label)

            for value in (passed, failed):
                if label.endswith(" %"):
                    if value != "N/A":
                        if not value.endswith("%"):
                            raise ValueError(
                                f"{path}: invalid flagstat percentage"
                            )
                        number(value[:-1], maximum=100)
                else:
                    number(value, integer=True)

    if not required.issubset(seen):
        raise ValueError(f"{path}: missing required flagstat records")


def validate_pileup(workdir):
    root = Path(workdir)
    stats = validate_covstats(root / "postfilter_coverage_stats.txt")
    binned = validate_binned(root / "postfilter_coverage_binned.txt")
    validate_histogram(root / "postfilter_coverage_histogram.txt")
    bases = validate_basecov(root / "postfilter_base_coverage.txt.gz")

    # Missing bins are allowed here: the existing R left join preserves
    # unavailable median coverage. Do not silently turn it into zero.
    if not binned.issubset(stats) or not bases.issubset(stats):
        raise ValueError("pileup output contains an unknown feature")


INDEX_PARTS = ("1", "2", "3", "4", "rev.1", "rev.2")


def validate_bowtie2_index(directory):
    """Return one complete native Bowtie2 index family in stable order.

    Both small (.bt2) and large (.bt2l) indexes are supported. The native
    execution directory must contain exactly the selected six regular,
    nonempty files. Inventory and provenance are generated after validation.
    """
    root = Path(directory)

    for ancestor in root.parents:
        if ancestor.is_symlink():
            raise ValueError(f"directory symlink is unsupported: {ancestor}")

    if root.is_symlink() or not root.is_dir():
        raise ValueError(f"expected regular index directory: {root}")

    families = {
        extension: [
            f"mapping_index.{part}.{extension}"
            for part in INDEX_PARTS
        ]
        for extension in ("bt2", "bt2l")
    }
    actual = {entry.name for entry in root.iterdir()}

    selected = [
        extension
        for extension, names in families.items()
        if actual == set(names)
    ]
    if len(selected) != 1:
        raise ValueError(
            "expected exactly one complete Bowtie2 index family "
            "(.bt2 or .bt2l), without extra files"
        )

    files = [root / name for name in families[selected[0]]]
    for path in files:
        if path.is_symlink() or not path.is_file():
            raise ValueError(f"expected regular index file: {path}")
        if path.stat().st_size == 0:
            raise ValueError(f"empty index file: {path}")

    return files
