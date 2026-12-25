"""Mapping abundance export without scientific tool execution."""

import csv

import pytest

from virmake.workflow.scripts import mapping_abundance as abundance


def _table(path, header, rows, delimiter):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter=delimiter, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    return path


def _inputs(tmp_path, *, values=("0.25000", "0", "NA")):
    matrix = _table(
        tmp_path / "abundance.tsv",
        ["vOTU", "B", "A"],
        [
            ["vOTU2", values[0], "0.1"],
            ["vOTU1", values[1], "0.2"],
            ["vOTU3", values[2], "0.7"],
        ],
        "\t",
    )
    taxonomy = _table(
        tmp_path / "taxonomy.csv",
        ["Genome", *(rank + "_prediction" for rank in abundance.RANKS)],
        [
            ["vOTU2", *([""] * 7), "Example genus"],
            ["reference-only", *([""] * 8)],
        ],
        ",",
    )
    return matrix, taxonomy


def test_feature_order_values_and_missing_taxonomy(tmp_path):
    matrix, taxonomy = _inputs(tmp_path)

    records = abundance.build_profile(matrix, taxonomy, "B")

    assert [row[0] for row in records] == ["vOTU2", "vOTU1", "vOTU3"]
    assert [row[-1] for row in records] == ["0.25000", "0", ""]
    assert records[0][-2] == "Example genus"
    assert records[1][1:-1] == [""] * len(abundance.RANKS)
    assert not any(row[0] == "reference-only" for row in records)


@pytest.mark.parametrize("value", ["", "NA", "NaN"])
def test_unavailable_abundance_remains_unavailable(value):
    assert abundance.abundance_literal(value) == ""


@pytest.mark.parametrize("value", ["0", "0.00000", "0.25000", "1"])
def test_available_literal_is_preserved(value):
    assert abundance.abundance_literal(value) == value


@pytest.mark.parametrize(
    "value", ["-0.1", "1.1", "Infinity", "-Infinity", "nan", "text"]
)
def test_invalid_fraction_is_rejected(value):
    with pytest.raises(ValueError, match="invalid abundance"):
        abundance.abundance_literal(value)


def test_missing_sample_is_rejected(tmp_path):
    matrix, taxonomy = _inputs(tmp_path)
    with pytest.raises(ValueError, match="missing abundance sample"):
        abundance.build_profile(matrix, taxonomy, "unknown")


def test_duplicate_abundance_feature_is_rejected(tmp_path):
    matrix, taxonomy = _inputs(tmp_path)
    with matrix.open("a", encoding="utf-8") as handle:
        handle.write("vOTU2\t0.1\t0.1\n")

    with pytest.raises(ValueError, match="duplicate abundance vOTU"):
        abundance.build_profile(matrix, taxonomy, "B")


def test_duplicate_taxonomy_feature_is_rejected(tmp_path):
    matrix, taxonomy = _inputs(tmp_path)
    with taxonomy.open("a", encoding="utf-8", newline="") as handle:
        csv.writer(handle).writerow(["vOTU2", *([""] * 8)])

    with pytest.raises(ValueError, match="duplicate taxonomy Genome"):
        abundance.build_profile(matrix, taxonomy, "B")


def test_profile_metadata_and_literals(tmp_path):
    destination = tmp_path / "published/profile.tsv"
    abundance.write_profile(
        destination,
        [["vOTU1", *([""] * 8), "0.25000"]],
    )

    text = destination.read_text(encoding="utf-8")
    assert "# units=fraction\n" in text
    assert "# completeness=subset\n" in text
    assert "# denominator=" + abundance.DENOMINATOR + "\n" in text
    assert text.endswith("\t0.25000\n")
    assert list(destination.parent.glob(f".{destination.name}.*")) == []


def test_failed_write_preserves_existing_profile(tmp_path):
    destination = tmp_path / "profile.tsv"
    destination.write_bytes(b"previous publication\n")

    def failing_records():
        yield ["vOTU1", *([""] * 8), "0.1"]
        raise OSError("injected record failure")

    with pytest.raises(OSError, match="injected record failure"):
        abundance.write_profile(destination, failing_records())

    assert destination.read_bytes() == b"previous publication\n"
    assert list(tmp_path.glob(f".{destination.name}.*")) == []


def test_header_only_profile(tmp_path):
    matrix = _table(tmp_path / "abundance.tsv", ["vOTU", "A"], [], "\t")
    taxonomy = _table(
        tmp_path / "taxonomy.csv",
        ["Genome", *(rank + "_prediction" for rank in abundance.RANKS)],
        [],
        ",",
    )

    records = abundance.build_profile(matrix, taxonomy, "A")
    assert records == []

    destination = tmp_path / "profile.tsv"
    abundance.write_profile(destination, records)
    assert destination.read_text().endswith(
        "\t".join(["feature_id", *abundance.RANKS, "abundance"]) + "\n"
    )
