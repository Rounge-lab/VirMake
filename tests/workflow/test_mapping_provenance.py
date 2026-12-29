"""Core mapping provenance validation without scientific tools."""

import copy
import json

import pytest

from virmake.workflow.scripts import mapping_provenance as provenance


def _write(path, document):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(document), encoding="utf-8")
    return path


def _coverage_document():
    return {
        "schema_version": "1.0",
        "status": "completed",
        "tools": {
            "R": {
                "name": "R",
                "version": "4.3.3",
                "version_output": "R version 4.3.3",
            },
            "packages": {
                name: "1.0.0"
                for name in (
                    "tidyverse",
                    "dplyr",
                    "readr",
                    "tidyr",
                    "jsonlite",
                )
            },
        },
        "inputs": {
            "sample_ids": ["B", "A"],
            "covstats": ["B.stats.tsv", "A.stats.tsv"],
            "binned_coverage": ["B.bins.tsv", "A.bins.tsv"],
        },
        "parameters": {"min_coverage": 75},
        "calculation": {
            "breadth_filter": "Covered_percent >= min_coverage",
            "mapped_reads": "Plus_reads + Minus_reads after breadth filtering",
            "binned_statistic": "median(Cov) per sample_id/vOTU",
            "denominator": (
                "sum_of_breadth_filtered_median_binned_coverage_over_votu_reference"
            ),
            "denominator_na_rm": False,
            "rounding_digits": 5,
            "missing_bins": "preserved as unavailable by left join",
            "zero_denominator": "unavailable; not replaced with zero",
        },
    }


def test_coverage_evidence_is_preserved(tmp_path):
    document = _coverage_document()
    path = _write(tmp_path / "coverage.json", document)

    assert provenance.validate_coverage(path, ["B", "A"]) == document


def test_coverage_sample_order_mismatch_is_rejected(tmp_path):
    path = _write(tmp_path / "coverage.json", _coverage_document())

    with pytest.raises(ValueError, match="sample order mismatch"):
        provenance.validate_coverage(path, ["A", "B"])


@pytest.mark.parametrize(
    ("section", "key", "value", "message"),
    [
        (None, "schema_version", "2.0", "unsupported coverage evidence schema"),
        (None, "status", "failed", "must be completed"),
        ("inputs", "covstats", ["B.stats.tsv"], "input inventory"),
        ("inputs", "binned_coverage", "bins.tsv", "input inventory"),
        ("parameters", "min_coverage", True, "breadth threshold"),
        ("parameters", "min_coverage", -1, "breadth threshold"),
        ("parameters", "min_coverage", 101, "breadth threshold"),
        ("parameters", "min_coverage", float("inf"), "breadth threshold"),
        ("parameters", "min_coverage", float("nan"), "breadth threshold"),
        ("calculation", "rounding_digits", 4, "calculation policy"),
        ("calculation", "denominator_na_rm", True, "calculation policy"),
        ("calculation", "denominator_na_rm", 0, "calculation policy"),
        ("calculation", "rounding_digits", 5.0, "calculation policy"),
    ],
)
def test_invalid_coverage_evidence_is_rejected(tmp_path, section, key, value, message):
    document = copy.deepcopy(_coverage_document())
    target = document if section is None else document[section]
    target[key] = value
    path = _write(tmp_path / "coverage.json", document)

    with pytest.raises(ValueError, match=message):
        provenance.validate_coverage(path, ["B", "A"])


def test_missing_package_version_is_rejected(tmp_path):
    document = _coverage_document()
    del document["tools"]["packages"]["readr"]
    path = _write(tmp_path / "coverage.json", document)

    with pytest.raises(ValueError, match="missing coverage package versions"):
        provenance.validate_coverage(path, ["B", "A"])


def test_wrong_r_identity_is_rejected(tmp_path):
    document = _coverage_document()
    document["tools"]["R"]["name"] = "other"
    path = _write(tmp_path / "coverage.json", document)

    with pytest.raises(ValueError, match="unexpected tool name"):
        provenance.validate_coverage(path, ["B", "A"])


@pytest.mark.parametrize(
    "records",
    [
        {"B": "B.json"},
        {"B": "B.json", "A": "A.json", "extra": "extra.json"},
    ],
)
def test_record_membership_mismatch_is_rejected(records):
    with pytest.raises(ValueError, match="record sample mismatch"):
        provenance.require_record_samples(records, ["B", "A"], "mapping")


def test_failed_build_preserves_existing_provenance(tmp_path, monkeypatch):
    destination = tmp_path / "mapping/provenance.json"
    destination.parent.mkdir()
    original = b"previous provenance\n"
    destination.write_bytes(original)

    def failed_build(**kwargs):
        raise ValueError("invalid producer evidence")

    monkeypatch.setattr(
        provenance,
        "build_mapping_provenance",
        failed_build,
    )

    with pytest.raises(ValueError, match="invalid producer evidence"):
        provenance.write_mapping_provenance(destination)

    assert destination.read_bytes() == original


def test_writer_persists_completed_document(tmp_path, monkeypatch):
    destination = tmp_path / "mapping/provenance.json"
    document = {"schema_version": "1.0", "summary": {"sample_count": 2}}

    monkeypatch.setattr(
        provenance,
        "build_mapping_provenance",
        lambda **kwargs: document,
    )

    provenance.write_mapping_provenance(destination)

    assert json.loads(destination.read_text(encoding="utf-8")) == document
    assert list(destination.parent.glob(f".{destination.name}.*")) == []
