"""Empty FUNCTION contracts and historical collection replacement.

Uses real publication helpers. No scientific tools are executed.
"""

import csv
import importlib.util
import json
from types import SimpleNamespace

import pytest

from virmake import paths
from virmake.workflow.scripts.cohort_state import write_cohort_state


@pytest.fixture
def runners(monkeypatch):
    scripts = paths.scripts_dir()
    monkeypatch.syspath_prepend(str(scripts))

    def load(filename, name):
        spec = importlib.util.spec_from_file_location(name, scripts / filename)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module

    preparation = load("run_dram_preparation.py", "_test_empty_preparation")
    dram = load("run_dram.py", "_test_empty_dram")

    def unexpected_execution(*arguments, **kwargs):
        pytest.fail("Empty FUNCTION pipeline must not execute tools")

    # Forbid both scientific execution and installed-version probes.
    monkeypatch.setattr(preparation.subprocess, "run", unexpected_execution)
    monkeypatch.setattr(preparation, "tool_record", unexpected_execution)
    monkeypatch.setattr(dram, "tool_record", unexpected_execution)

    return preparation, dram


def _preparation_args(tmp_path):
    genomes = tmp_path / "reference.fasta"
    genomes.write_bytes(b"")
    cohort = tmp_path / "cohort_state.json"
    write_cohort_state(genomes, cohort)

    database = tmp_path / "database"
    database.mkdir()

    return SimpleNamespace(
        workdir=tmp_path / "work/preparation",
        genomes=genomes,
        cohort_state=cohort,
        annotations=tmp_path / "prepared/viral_annotations.tab",
        dram_fasta=tmp_path / "prepared/dram.fasta",
        checkv_fasta=tmp_path / "prepared/checkv.fasta",
        execution=tmp_path / "prepared/execution.json",
        database=database,
        threads=2,
        groups="1,2",
        min_length=1000,
        min_score=0.5,
    )


def _dram_args(tmp_path, operation, preparation, annotation=None):
    config = tmp_path / "dram.config"
    config.write_text("test configuration\n", encoding="utf-8")

    return SimpleNamespace(
        operation=operation,
        input=(
            preparation.dram_fasta
            if operation == "annotate"
            else annotation.collection / "annotations.tsv"
        ),
        viral_annotations=preparation.annotations,
        config=config,
        upstream_execution=(
            preparation.execution if operation == "annotate" else annotation.inventory
        ),
        threads=2,
        min_contig_size=1000,
        workdir=tmp_path / f"work/{operation}",
        collection=tmp_path / f"collections/{operation}",
        inventory=tmp_path / f"evidence/{operation}.json",
        native_log=tmp_path / f"logs/{operation}.log",
    )


def _seed_collection(args):
    args.collection.mkdir(parents=True)
    historical = [
        "genes.faa",
        "genes.gff",
        "genbank/old.gbk",
        "product.html",
        "obsolete.tsv",
    ]
    for relative in historical:
        path = args.collection / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"historical scientific output\n")

    args.inventory.parent.mkdir(parents=True, exist_ok=True)
    args.inventory.write_text(
        '{"execution": {"status": "completed"}}\n',
        encoding="utf-8",
    )


def _read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _assert_empty_collection(args, dram):
    expected = set(dram.EMPTY_TABLE_HEADERS[args.operation])

    actual = {
        path.relative_to(args.collection).as_posix()
        for path in args.collection.rglob("*")
        if path.is_file()
    }
    assert actual == expected

    for name, header in dram.EMPTY_TABLE_HEADERS[args.operation].items():
        with (args.collection / name).open(encoding="utf-8", newline="") as handle:
            rows = list(csv.reader(handle, delimiter="\t"))
        assert rows == [list(header)]

    document = _read(args.inventory)
    assert document["operation"] == args.operation
    assert document["execution"]["status"] == "skipped_empty"
    assert document["execution"]["reason"] == "empty_votu_reference"
    assert document["execution"]["command"] is None
    assert document["execution"]["returncode"] is None
    assert document["execution"]["tool"] is None
    assert document["execution"]["upstream"]["status"] == ("skipped_empty")
    assert set(document["tables"]) == expected
    assert all(count == 0 for count in document["tables"].values())
    assert {record["path"] for record in document["files"]} == expected
    assert document["publication"]["log_origin"] == "workflow"

    assert "execution skipped" in args.native_log.read_text(encoding="utf-8")
    assert not args.workdir.exists()


def test_empty_pipeline_replaces_historical_function_outputs(tmp_path, runners):
    preparation, dram = runners
    prep_args = _preparation_args(tmp_path)

    # Seed old operational inputs as well as old completion evidence.
    for path in (
        prep_args.annotations,
        prep_args.dram_fasta,
        prep_args.checkv_fasta,
        prep_args.execution,
    ):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"historical preparation output\n")

    preparation.run(prep_args)

    for path in (
        prep_args.annotations,
        prep_args.dram_fasta,
        prep_args.checkv_fasta,
    ):
        assert path.read_bytes() == b""

    prep_document = _read(prep_args.execution)
    assert prep_document["execution"] == {
        "status": "skipped_empty",
        "reason": "empty_votu_reference",
        "command": None,
        "returncode": None,
        "tool": None,
    }
    assert not prep_args.workdir.exists()

    annotation = _dram_args(tmp_path, "annotate", prep_args)
    _seed_collection(annotation)

    dram.run(annotation)
    _assert_empty_collection(annotation, dram)

    distillation = _dram_args(tmp_path, "distill", prep_args, annotation)
    _seed_collection(distillation)

    dram.run(distillation)
    _assert_empty_collection(distillation, dram)


def test_skip_annotation_rejects_nonempty_operational_input(tmp_path, runners):
    preparation, dram = runners
    prep_args = _preparation_args(tmp_path)
    preparation.run(prep_args)

    annotation = _dram_args(tmp_path, "annotate", prep_args)
    _seed_collection(annotation)
    original = (annotation.collection / "genes.faa").read_bytes()

    # Contradict the explicit upstream skip evidence.
    prep_args.dram_fasta.write_text(">unexpected\nACGT\n", encoding="utf-8")

    with pytest.raises(
        ValueError,
        match="skipped preparation must publish empty operational inputs",
    ):
        dram.run(annotation)

    assert (annotation.collection / "genes.faa").read_bytes() == original

    # This runner invalidates inventory before validating upstream evidence.
    assert not annotation.inventory.exists()
    assert annotation.workdir.is_dir()


def test_skip_publication_failure_does_not_publish_inventory(
    tmp_path, monkeypatch, runners
):
    preparation, dram = runners
    prep_args = _preparation_args(tmp_path)
    preparation.run(prep_args)

    annotation = _dram_args(tmp_path, "annotate", prep_args)
    _seed_collection(annotation)
    original = (annotation.collection / "genes.faa").read_bytes()

    def failed_publication(*arguments, **kwargs):
        raise OSError("injected collection publication failure")

    monkeypatch.setattr(dram, "publish_collection", failed_publication)

    with pytest.raises(OSError, match="injected collection publication failure"):
        dram.run(annotation)

    assert (annotation.collection / "genes.faa").read_bytes() == original
    assert not annotation.inventory.exists()
    assert annotation.workdir.is_dir()
    assert (annotation.workdir / "native/annotations.tsv").is_file()
