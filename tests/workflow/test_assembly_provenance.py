import subprocess

import pytest

from virmake.workflow.scripts.assembly_provenance import (
    assembly_evaluation_summary,
    provenance_summary,
    tool_record,
)


def _report(tmp_path, text):
    path = tmp_path / "report.tsv"
    path.write_text(text, encoding="utf-8")
    return path


@pytest.mark.parametrize(
    ("output", "expected"),
    [
        (
            "SPAdes genome assembler v3.15.5 [metaSPAdes mode]",
            "3.15.5",
        ),
        (
            "QUAST v5.2.0 (MetaQUAST mode)",
            "5.2.0",
        ),
        ("MEGAHIT v1.2.9", "1.2.9"),
    ],
)
def test_tool_version(monkeypatch, output, expected):
    def fake_run(command, **kwargs):
        return subprocess.CompletedProcess(command, 0, stdout=output, stderr="")

    monkeypatch.setattr(subprocess, "run", fake_run)

    assert tool_record("tool", ["tool", "--version"])["version"] == expected


def test_supplied_only_summary_without_metaquast():
    summary = provenance_summary(
        [
            {
                "sample_id": "external_contigs",
                "source": "supplied",
                "assembler": None,
            }
        ],
        {"enabled": False},
    )

    assert summary["generated_count"] == 0
    assert summary["supplied_count"] == 1
    assert summary["assembler_groups"] == "None"
    assert summary["supplied_samples"] == "external_contigs"
    assert summary["metaquast_status"] == "Not executed"
    assert summary["reference_sha256"] == "Not applicable"


def test_cohort_assembly_evaluation(tmp_path):
    path = _report(
        tmp_path,
        "Assembly\tB\tA\n"
        "# contigs\t3\t2\n"
        "Total length\t900\t500\n"
        "Largest contig\t400\t300\n"
        "N50\t300\t200\n"
        "\n",
    )

    # Header order need not match declaration order.
    assert assembly_evaluation_summary(path, ["A", "B"]) == {
        "evaluated_assembly_count": 2,
        "evaluated_contig_count": 5,
        "evaluated_total_length_bp": 1400,
        "largest_evaluated_contig_bp": 400,
    }


def test_disabled_assembly_evaluation():
    assert assembly_evaluation_summary(None, ["A"]) == {
        "evaluated_assembly_count": None,
        "evaluated_contig_count": None,
        "evaluated_total_length_bp": None,
        "largest_evaluated_contig_bp": None,
    }


def test_missing_and_unavailable_metrics_do_not_produce_partial_totals(tmp_path):
    path = _report(
        tmp_path,
        "Assembly\tA\tB\n# contigs\t2\t-\nTotal length\t500\t900\n",
    )

    summary = assembly_evaluation_summary(path, ["A", "B"])

    assert summary["evaluated_assembly_count"] == 2
    assert summary["evaluated_contig_count"] is None
    assert summary["evaluated_total_length_bp"] == 1400
    assert summary["largest_evaluated_contig_bp"] is None


def test_zero_assembly_measurements_are_preserved(tmp_path):
    path = _report(
        tmp_path,
        "Assembly\tA\n# contigs\t0\nTotal length\t0\nLargest contig\t0\n",
    )

    assert assembly_evaluation_summary(path, ["A"]) == {
        "evaluated_assembly_count": 1,
        "evaluated_contig_count": 0,
        "evaluated_total_length_bp": 0,
        "largest_evaluated_contig_bp": 0,
    }


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("", "empty MetaQUAST report"),
        ("Assemblies\tA\n", "invalid Assembly header"),
        ("Assembly\tA\tA\n", "duplicate assembly labels"),
        ("Assembly\tA\t\n", "assembly labels"),
        ("Assembly\tA\n# contigs\t1\t2\n", "row width"),
        (
            "Assembly\tA\n# contigs\t1\n # contigs \t2\n",
            "duplicate metric label",
        ),
        ("Assembly\tA\n# contigs\t-1\n", "invalid # contigs value"),
        ("Assembly\tA\nTotal length\t1.5\n", "invalid Total length value"),
        ("Assembly\tA\nLargest contig\t\n", "invalid Largest contig value"),
    ],
)
def test_invalid_assembly_reports_are_rejected(tmp_path, text, message):
    path = _report(tmp_path, text)

    with pytest.raises(ValueError, match=message):
        assembly_evaluation_summary(path, ["A"])


@pytest.mark.parametrize("expected", [["B"], ["A", "B"], ["A", "A"]])
def test_unexpected_assembly_membership_is_rejected(tmp_path, expected):
    path = _report(tmp_path, "Assembly\tA\n# contigs\t1\n")

    with pytest.raises(ValueError, match="assembly membership"):
        assembly_evaluation_summary(path, expected)
