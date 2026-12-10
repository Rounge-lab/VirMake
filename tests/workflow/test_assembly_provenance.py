import subprocess

import pytest

from virmake.workflow.scripts.assembly_provenance import (
    provenance_summary,
    tool_record,
)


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
