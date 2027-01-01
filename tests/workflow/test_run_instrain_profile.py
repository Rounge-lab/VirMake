"""Profile orchestration tests without scientific tool execution."""

import importlib.util
import json
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

from virmake import paths


@pytest.fixture
def runner(monkeypatch):
    scripts = paths.scripts_dir()
    monkeypatch.syspath_prepend(str(scripts))
    spec = importlib.util.spec_from_file_location(
        "_test_run_instrain_profile",
        scripts / "run_instrain_profile.py",
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _args(tmp_path):
    bam = tmp_path / "inputs/sample.bam"
    bam.parent.mkdir()
    bam.write_bytes(b"synthetic BAM\n")
    genomes = bam.parent / "reference.fasta"
    genomes.write_text(">vOTU1\nACGT\n", encoding="utf-8")
    return SimpleNamespace(
        workdir=tmp_path / "mapping/work/instrain_profile/VC1",
        destination=tmp_path / "mapping/instrain/profiles/VC1",
        bam=bam,
        genomes=genomes,
        sample="VC1",
        threads=8,
    )


def _mock_execution(monkeypatch, runner, *, missing=False):
    def execute(command, **kwargs):
        assert kwargs == {"check": True}
        assert command[:2] == ["inStrain", "profile"]
        native = Path(command[command.index("-o") + 1])
        assert native.name == "VC1"
        (native / "output").mkdir(parents=True, exist_ok=True)

        for relative, content in (
            ("raw_data/attributes.tsv", "name\tvalue\ntest\tunchanged\n"),
            ("raw_data/_README.txt", "native README\n"),
            ("raw_data/covT.hd5", "synthetic native data\n"),
            ("output/VC1_mapping_info.tsv", "header\nvalue\n"),
            ("log/log.log", "native log\n"),
        ):
            if missing and relative == "output/VC1_mapping_info.tsv":
                continue
            path = native / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(content, encoding="utf-8")
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(runner.subprocess, "run", execute)


def test_success_inventory_inputs_and_cleanup(tmp_path, monkeypatch, runner):
    args = _args(tmp_path)
    original_bam = args.bam.read_bytes()
    original_genomes = args.genomes.read_bytes()
    _mock_execution(monkeypatch, runner)

    runner.run(args)

    assert not args.workdir.exists()
    assert args.bam.read_bytes() == original_bam
    assert args.genomes.read_bytes() == original_genomes
    assert not (args.destination / "provenance.json").exists()
    assert (args.destination / "raw_data/attributes.tsv").read_text() == (
        "name\tvalue\ntest\tunchanged\n"
    )

    inventory = json.loads((args.destination / "inventory.json").read_text())
    actual = sorted(
        path.relative_to(args.destination).as_posix()
        for path in args.destination.rglob("*")
        if path.is_file() and path.name != "inventory.json"
    )
    assert [record["path"] for record in inventory["files"]] == actual
    for record in inventory["files"]:
        assert (
            record["size_bytes"] == (args.destination / record["path"]).stat().st_size
        )


def test_missing_export_preserves_previous_collection(tmp_path, monkeypatch, runner):
    args = _args(tmp_path)
    args.destination.mkdir(parents=True)
    previous = args.destination / "previous.txt"
    previous.write_bytes(b"previous collection\n")
    _mock_execution(monkeypatch, runner, missing=True)

    with pytest.raises(ValueError, match="profile mapping export"):
        runner.run(args)

    assert previous.read_bytes() == b"previous collection\n"
    assert args.workdir.is_dir()


def test_failed_execution_retains_scratch(tmp_path, monkeypatch, runner):
    args = _args(tmp_path)

    def execute(command, **kwargs):
        (args.workdir / "diagnostic.txt").write_text("failed")
        raise subprocess.CalledProcessError(1, command)

    monkeypatch.setattr(runner.subprocess, "run", execute)

    with pytest.raises(subprocess.CalledProcessError):
        runner.run(args)

    assert (args.workdir / "diagnostic.txt").is_file()
    assert not args.destination.exists()


def test_success_replaces_stale_collection(tmp_path, monkeypatch, runner):
    args = _args(tmp_path)
    args.destination.mkdir(parents=True)
    stale = args.destination / "obsolete.txt"
    stale.write_text("old")
    _mock_execution(monkeypatch, runner)

    runner.run(args)

    assert not stale.exists()
    assert (args.destination / "inventory.json").is_file()
