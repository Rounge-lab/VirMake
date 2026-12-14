"""Cohort QC provenance extracted without external tools."""

import json
from pathlib import Path

import pytest

from virmake.sample_sheet import Sample
from virmake.workflow.scripts.qc_provenance import (
    build_qc_provenance,
    read_fastp,
    read_fastqc,
    write_qc_provenance,
)


def _sample(sample_id, *, stage="raw", paired=False, read_type="short"):
    return Sample(
        sample_id=sample_id,
        read_type=read_type,
        read_layout="paired" if paired else "single",
        read_stage=stage,
        r1=Path(f"{sample_id}_1.fastq"),
        r2=Path(f"{sample_id}_2.fastq") if paired else None,
    )


def _fastp(
    root,
    sample_id,
    *,
    version="0.23.4",
    input_reads=100,
    retained_reads=80,
    input_bases=1000,
    retained_bases=800,
    q30_bases=600,
    adapter_reads=10,
    adapter_bases=50,
):
    document = {
        "summary": {
            "fastp_version": version,
            "before_filtering": {
                "total_reads": input_reads,
                "total_bases": input_bases,
            },
            "after_filtering": {
                "total_reads": retained_reads,
                "total_bases": retained_bases,
            },
        },
        "adapter_cutting": {},
    }
    if q30_bases is not None:
        document["summary"]["after_filtering"]["q30_bases"] = q30_bases
    if adapter_reads is not None:
        document["adapter_cutting"]["adapter_trimmed_reads"] = adapter_reads
    if adapter_bases is not None:
        document["adapter_cutting"]["adapter_trimmed_bases"] = adapter_bases

    path = root / "qc" / "fastp" / f"{sample_id}.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(document), encoding="utf-8")
    return path


def _fastqc(root, sample_id, mate, total, version="0.12.1"):
    path = root / "qc" / "fastqc" / f"{sample_id}_{mate}_fastqc_data.txt"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        f"##FastQC\t{version}\n"
        ">>Basic Statistics\tpass\n"
        "#Measure\tValue\n"
        f"Total Sequences\t{total}\n"
        ">>END_MODULE\n",
        encoding="utf-8",
    )
    return path


def test_mixed_cohort_inventory_and_totals(tmp_path):
    samples = (
        _sample("A", paired=True),
        _sample("B"),
        _sample("C", stage="qc", paired=True),
        _sample("D", stage="qc"),
        Sample(sample_id="contigs", contigs=Path("contigs.fasta")),
    )
    _fastp(tmp_path, "A")
    _fastp(
        tmp_path,
        "B",
        version="0.24.0",
        input_reads=50,
        retained_reads=40,
        input_bases=500,
        retained_bases=400,
        q30_bases=200,
        adapter_reads=5,
        adapter_bases=25,
    )
    for sample_id, mate, total in (
        ("A", 1, 40),
        ("A", 2, 40),
        ("B", 1, 40),
        ("C", 1, 30),
        ("C", 2, 30),
        ("D", 1, 20),
    ):
        _fastqc(tmp_path, sample_id, mate, total)

    document = build_qc_provenance(samples, tmp_path)

    assert document["schema_version"] == "1.0"
    assert document["inputs"] == {
        "raw_read_files": 3,
        "supplied_qc_read_files": 3,
        "paired_samples": 2,
        "single_samples": 2,
        "raw_paired_samples": 1,
        "raw_single_samples": 1,
        "supplied_qc_paired_samples": 1,
        "supplied_qc_single_samples": 1,
    }
    assert document["tools"] == {
        "fastp_executed": True,
        "fastp_versions": ["0.23.4", "0.24.0"],
        "fastqc_versions": ["0.12.1"],
    }
    summary = document["summary"]
    assert summary["fastp_input_reads"] == 150
    assert summary["fastp_retained_reads"] == 120
    assert summary["fastp_input_bases"] == 1500
    assert summary["fastp_retained_bases"] == 1200
    assert summary["adapter_trimmed_reads"] == 15
    assert summary["adapter_trimmed_bases"] == 75
    assert summary["read_retention_percent"] == pytest.approx(80)
    # Weighted by bases, not the mean of sample percentages.
    assert summary["post_fastp_q30_percent"] == pytest.approx(100 * 800 / 1200)
    assert summary["fastqc_evaluated_sequences"] == 200
    assert summary["fastqc_sequences_from_fastp_outputs"] == 120
    assert summary["fastqc_sequences_from_supplied_qc"] == 80

    assert set(document) == {"schema_version", "tools", "inputs", "summary"}


def test_supplied_qc_only_has_no_fastp_measurements(tmp_path):
    samples = (_sample("A", stage="qc", paired=True),)
    _fastqc(tmp_path, "A", 1, 25, version="0.11.9")
    _fastqc(tmp_path, "A", 2, 25)

    document = build_qc_provenance(samples, tmp_path)

    assert document["tools"] == {
        "fastp_executed": False,
        "fastp_versions": [],
        "fastqc_versions": ["0.11.9", "0.12.1"],
    }
    summary = document["summary"]
    for key in (
        "fastp_input_reads",
        "fastp_retained_reads",
        "fastp_input_bases",
        "fastp_retained_bases",
        "adapter_trimmed_reads",
        "adapter_trimmed_bases",
        "read_retention_percent",
        "post_fastp_q30_percent",
    ):
        assert summary[key] is None

    assert summary["fastqc_evaluated_sequences"] == 50
    assert summary["fastqc_sequences_from_fastp_outputs"] == 0
    assert summary["fastqc_sequences_from_supplied_qc"] == 50


def test_missing_optional_measurements_do_not_produce_partial_totals(tmp_path):
    samples = (_sample("A"), _sample("B"))
    _fastp(tmp_path, "A")
    _fastp(tmp_path, "B", adapter_reads=None, q30_bases=None)
    _fastqc(tmp_path, "A", 1, 80)
    _fastqc(tmp_path, "B", 1, 80)

    summary = build_qc_provenance(samples, tmp_path)["summary"]

    assert summary["adapter_trimmed_reads"] is None
    assert summary["post_fastp_q30_percent"] is None
    assert summary["adapter_trimmed_bases"] == 100
    assert summary["fastp_retained_reads"] == 160


def test_zero_counts_are_not_missing(tmp_path):
    samples = (_sample("A"),)
    _fastp(
        tmp_path,
        "A",
        input_reads=0,
        retained_reads=0,
        input_bases=0,
        retained_bases=0,
        q30_bases=0,
        adapter_reads=0,
        adapter_bases=0,
    )
    _fastqc(tmp_path, "A", 1, 0)

    summary = build_qc_provenance(samples, tmp_path)["summary"]

    assert summary["fastp_input_reads"] == 0
    assert summary["adapter_trimmed_reads"] == 0
    assert summary["fastqc_evaluated_sequences"] == 0
    assert summary["read_retention_percent"] is None
    assert summary["post_fastp_q30_percent"] is None


@pytest.mark.parametrize("value", [-1, True, 1.5, "100"])
def test_invalid_fastp_counts_are_rejected(tmp_path, value):
    path = _fastp(tmp_path, "A", input_reads=value)

    with pytest.raises(ValueError, match="non-negative integer"):
        read_fastp(path)


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"retained_reads": 101}, "retained reads exceed"),
        ({"retained_bases": 1001}, "retained bases exceed"),
        ({"q30_bases": 801}, "Q30 bases exceed"),
    ],
)
def test_inconsistent_fastp_counts_are_rejected(tmp_path, kwargs, message):
    path = _fastp(tmp_path, "A", **kwargs)

    with pytest.raises(ValueError, match=message):
        read_fastp(path)


@pytest.mark.parametrize(
    ("text", "message"),
    [
        (
            ">>Basic Statistics\tpass\nTotal Sequences\t10\n",
            "missing FastQC version",
        ),
        ("##FastQC\t0.12.1\n", "missing Basic Statistics"),
        (
            "##FastQC\t0.12.1\n>>Basic Statistics\tpass\nTotal Sequences\t-1\n",
            "invalid Total Sequences",
        ),
        (
            "##FastQC\t0.12.1\n"
            ">>Basic Statistics\tpass\n"
            "Total Sequences\t10\nTotal Sequences\t20\n",
            "duplicate Total Sequences",
        ),
        (
            "##FastQC\t0.12.1\n>>Other module\tpass\nTotal Sequences\t10\n",
            "missing Basic Statistics",
        ),
    ],
)
def test_invalid_fastqc_measurements_are_rejected(tmp_path, text, message):
    path = tmp_path / "fastqc_data.txt"
    path.write_text(text, encoding="utf-8")

    with pytest.raises(ValueError, match=message):
        read_fastqc(path)


@pytest.mark.parametrize(
    "samples",
    [
        (),
        (Sample(sample_id="contigs", contigs=Path("contigs.fasta")),),
    ],
)
def test_no_qc_participants_are_rejected(tmp_path, samples):
    with pytest.raises(ValueError, match="at least one read-bearing sample"):
        build_qc_provenance(samples, tmp_path)


def test_duplicate_samples_are_rejected(tmp_path):
    sample = _sample("A")
    with pytest.raises(ValueError, match="duplicate sample_id"):
        build_qc_provenance((sample, sample), tmp_path)


def test_long_reads_are_rejected(tmp_path):
    with pytest.raises(ValueError, match="long-read QC"):
        build_qc_provenance((_sample("A", read_type="long"),), tmp_path)


def test_writer_persists_cohort_document(tmp_path):
    samples = (_sample("A", stage="qc"),)
    _fastqc(tmp_path, "A", 1, 42)
    destination = tmp_path / "qc" / "provenance.json"

    write_qc_provenance(destination, samples, tmp_path)

    document = json.loads(destination.read_text(encoding="utf-8"))
    assert document == build_qc_provenance(samples, tmp_path)
