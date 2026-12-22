"""Galah input validation and publication, without external tools."""

import importlib
import json
import subprocess
from argparse import Namespace

import pytest

from virmake import paths


@pytest.fixture
def galah(monkeypatch):
    # run_galah uses sibling imports for standalone script execution.
    monkeypatch.syspath_prepend(str(paths.scripts_dir()))
    return importlib.import_module("virmake.workflow.scripts.run_galah")


def _file(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _quality(path, identifiers):
    return _file(
        path,
        "Bin Id\tCompleteness\tContamination\n"
        + "".join(f"{identifier}\t90\t0\n" for identifier in identifiers),
    )


def _args(tmp_path, *, empty=False):
    fasta = _file(
        tmp_path / "inputs/selected.fasta",
        "" if empty else ">B description\nTTAA\n>A description\nACGT\n>C\nGGCC\n",
    )
    quality = _quality(
        tmp_path / "inputs/quality.tsv",
        [] if empty else ["B", "A", "C"],
    )
    return Namespace(
        input=[str(fasta)],
        quality=str(quality),
        workdir=str(tmp_path / "scratch"),
        fasta=str(tmp_path / "published/vOTUs.fasta"),
        clusters=str(tmp_path / "published/clusters.tsv"),
        mapping=str(tmp_path / "published/old_to_new_ids.tsv"),
        summary=str(tmp_path / "published/summary.json"),
        ani=95.0,
        precluster_ani=90.0,
        min_aligned_fraction=0.85,
        quality_formula="completeness - 5 * contamination",
        threads=2,
        prefix="vOTU",
        suffix="None",
        start=1,
        width=3,
    )


def _mock_tool(galah, monkeypatch):
    tool = {
        "name": "galah",
        "version": "0.5.0",
        "version_output": "galah 0.5.0",
    }
    calls = []

    def fake_tool_record(name, command):
        calls.append((name, command))
        return tool.copy()

    monkeypatch.setattr(galah, "tool_record", fake_tool_record)
    return tool, calls


def test_reads_fastas_in_declared_order(galah, tmp_path):
    first = _file(tmp_path / "first.fasta", ">B description\nTT\nAA\n")
    second = _file(tmp_path / "second.fasta", ">A\nACGT\n")

    records = galah.read_fastas([first, second])

    assert list(records) == ["B", "A"]
    assert records == {
        "B": ("B description", "TTAA"),
        "A": ("A", "ACGT"),
    }


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("ACGT\n", "sequence before FASTA header"),
        (">\nACGT\n", "empty FASTA header"),
        (">A\n", "empty sequence"),
        (">A\nAC GT\n", "whitespace within sequence"),
        (">A\nACGT\n>A\nTTAA\n", "duplicate sequence ID"),
        (">../A\nACGT\n", "unsafe sequence ID"),
        (">A\\B\nACGT\n", "unsafe sequence ID"),
        (">.\nACGT\n", "unsafe sequence ID"),
    ],
)
def test_invalid_fastas_are_rejected(galah, tmp_path, text, message):
    fasta = _file(tmp_path / "input.fasta", text)

    with pytest.raises(ValueError, match=message):
        galah.read_fastas([fasta])


def test_duplicate_ids_across_fastas_are_rejected(galah, tmp_path):
    first = _file(tmp_path / "first.fasta", ">A first\nACGT\n")
    second = _file(tmp_path / "second.fasta", ">A second\nTTAA\n")

    with pytest.raises(ValueError, match="duplicate sequence ID"):
        galah.read_fastas([first, second])


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("Bin Id\tCompleteness\nA\t90\n", "invalid Galah quality table header"),
        (
            "Bin Id\tCompleteness\tContamination\nA\t90\t0\nA\t80\t0\n",
            "duplicate quality ID",
        ),
        (
            "Bin Id\tCompleteness\tContamination\nB\t90\t0\n",
            "quality/FASTA ID mismatch",
        ),
    ],
)
def test_invalid_quality_tables_are_rejected(galah, tmp_path, text, message):
    quality = _file(tmp_path / "quality.tsv", text)

    with pytest.raises(ValueError, match=message):
        galah.validate_quality(quality, ["A"])


def test_header_only_quality_accepts_empty_input(galah, tmp_path):
    quality = _quality(tmp_path / "quality.tsv", [])

    galah.validate_quality(quality, [])


@pytest.mark.parametrize(
    ("rows", "message"),
    [
        ([("A",)], "expected two columns"),
        ([("unknown", "A")], "unknown split FASTA path"),
        ([("A", "A"), ("A", "A")], "duplicate cluster member"),
        ([("A", "A")], "do not cover"),
        ([("B", "A"), ("A", "B")], "lacks self-membership"),
    ],
)
def test_invalid_clusters_are_rejected(galah, tmp_path, rows, message):
    split_paths = {
        identifier: tmp_path / f"{identifier}.fna"
        for identifier in ["A", "B", "unknown"]
    }
    table = _file(
        tmp_path / "clusters.tsv",
        "".join(
            "\t".join(str(split_paths[value]) for value in row) + "\n" for row in rows
        ),
    )
    path_to_id = {
        str(split_paths[identifier].resolve()): identifier for identifier in ["A", "B"]
    }

    with pytest.raises(ValueError, match=message):
        galah.read_clusters(table, path_to_id, ["A", "B"])


def test_completed_run_publishes_deterministic_path_free_results(
    galah, tmp_path, monkeypatch
):
    args = _args(tmp_path)
    tool, version_calls = _mock_tool(galah, monkeypatch)
    commands = []

    def fake_run(command, **kwargs):
        commands.append((command, kwargs))
        work = tmp_path / "scratch"
        split = work / "split"

        assert not (work / "stale.txt").exists()
        assert (split / "B.fna").read_text() == ">B description\nTTAA\n"

        # Deliberately shuffled: publication must sort representatives/members.
        _file(
            work / "galah_clusters.tsv",
            f"{split / 'B.fna'}\t{split / 'C.fna'}\n"
            f"{split / 'B.fna'}\t{split / 'B.fna'}\n"
            f"{split / 'A.fna'}\t{split / 'A.fna'}\n",
        )
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(galah.subprocess, "run", fake_run)
    _file(tmp_path / "scratch/stale.txt", "old scratch\n")

    galah.run(args)

    assert version_calls == [("galah", ["galah", "--version"])]
    assert len(commands) == 1
    command, kwargs = commands[0]
    assert command[:2] == ["galah", "cluster"]
    assert kwargs == {"cwd": tmp_path / "scratch", "check": True}
    assert command[command.index("--threads") + 1] == "2"
    assert command[command.index("--checkm-tab-table") + 1] == args.quality

    published = tmp_path / "published"
    assert (published / "vOTUs.fasta").read_text() == (
        ">vOTU001\nACGT\n>vOTU002\nTTAA\n"
    )
    assert (published / "old_to_new_ids.tsv").read_text() == (
        "old_id\tnew_id\nA description\tvOTU001\nB description\tvOTU002\n"
    )
    assert (published / "clusters.tsv").read_text() == (
        "representative_id\tmember_id\tvOTU\n"
        "A\tA\tvOTU001\n"
        "B\tB\tvOTU002\n"
        "B\tC\tvOTU002\n"
    )

    summary = json.loads((published / "summary.json").read_text())
    assert summary["tool"] == tool
    assert summary["status"] == "completed"
    assert summary["input_sequence_count"] == 3
    assert summary["votu_count"] == 2
    assert summary["representative_order"] == "sequence_id_python_lexicographic"
    assert summary["parameters"]["votu_suffix"] == ""

    assert not (tmp_path / "scratch").exists()
    assert (tmp_path / "inputs/selected.fasta").exists()
    assert (tmp_path / "inputs/quality.tsv").exists()
    assert not any(path.is_symlink() for path in published.iterdir())
    assert all(str(tmp_path) not in path.read_text() for path in published.iterdir())


def test_empty_run_records_skip_without_clustering(
    galah, tmp_path, monkeypatch, capsys
):
    args = _args(tmp_path, empty=True)
    tool, version_calls = _mock_tool(galah, monkeypatch)

    def unexpected_run(*args, **kwargs):
        pytest.fail("empty input must not invoke Galah clustering")

    monkeypatch.setattr(galah.subprocess, "run", unexpected_run)

    galah.run(args)

    published = tmp_path / "published"
    assert (published / "vOTUs.fasta").read_bytes() == b""
    assert (published / "clusters.tsv").read_text() == (
        "representative_id\tmember_id\tvOTU\n"
    )
    assert (published / "old_to_new_ids.tsv").read_text() == "old_id\tnew_id\n"

    summary = json.loads((published / "summary.json").read_text())
    assert summary["status"] == "skipped_empty"
    assert summary["input_sequence_count"] == 0
    assert summary["votu_count"] == 0
    assert summary["tool"] == tool
    assert version_calls == [("galah", ["galah", "--version"])]
    assert "Galah not executed" in capsys.readouterr().out
    assert not (tmp_path / "scratch").exists()


@pytest.mark.parametrize(
    "field", ["input", "quality", "fasta", "clusters", "mapping", "summary"]
)
def test_paths_inside_disposable_work_are_rejected(galah, tmp_path, monkeypatch, field):
    args = _args(tmp_path)
    marker = _file(tmp_path / "scratch/marker", "preserve\n")
    unsafe = str(tmp_path / "scratch/unsafe")
    setattr(args, field, [unsafe] if field == "input" else unsafe)

    def unexpected_tool(*args, **kwargs):
        pytest.fail("unsafe paths must be rejected before tool execution")

    monkeypatch.setattr(galah, "tool_record", unexpected_tool)

    with pytest.raises(ValueError, match="inside disposable work"):
        galah.run(args)

    assert marker.read_text() == "preserve\n"


@pytest.mark.parametrize(("start", "width"), [(-1, 3), (1, 0)])
def test_invalid_numbering_preserves_scratch(galah, tmp_path, start, width):
    args = _args(tmp_path)
    args.start = start
    args.width = width
    marker = _file(tmp_path / "scratch/marker", "preserve\n")

    with pytest.raises(ValueError, match="invalid vOTU numbering"):
        galah.run(args)

    assert marker.read_text() == "preserve\n"


def test_invalid_upstream_input_does_not_clean_scratch(galah, tmp_path):
    args = _args(tmp_path)
    marker = _file(tmp_path / "scratch/marker", "preserve\n")
    _quality(tmp_path / "inputs/quality.tsv", ["A"])

    with pytest.raises(ValueError, match="quality/FASTA ID mismatch"):
        galah.run(args)

    assert marker.read_text() == "preserve\n"
    assert not (tmp_path / "published").exists()


def test_failed_clustering_preserves_scratch_and_existing_outputs(
    galah, tmp_path, monkeypatch
):
    args = _args(tmp_path)
    _mock_tool(galah, monkeypatch)
    destinations = [
        _file(tmp_path / "published" / name, "existing output\n")
        for name in [
            "vOTUs.fasta",
            "clusters.tsv",
            "old_to_new_ids.tsv",
            "summary.json",
        ]
    ]

    def failing_run(command, **kwargs):
        raise subprocess.CalledProcessError(1, command)

    monkeypatch.setattr(galah.subprocess, "run", failing_run)

    with pytest.raises(subprocess.CalledProcessError):
        galah.run(args)

    assert (tmp_path / "scratch/split/A.fna").exists()
    assert all(path.read_text() == "existing output\n" for path in destinations)
