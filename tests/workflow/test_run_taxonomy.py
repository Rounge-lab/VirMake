"""TAXONOMY producer tests: mocked vConTACT3, real awk extraction.

These tests validate orchestration and publication, not biological results
or real vConTACT3 execution.
"""

import importlib
import json
import shutil
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

from virmake.workflow.scripts.taxonomy_spec import (
    ASSIGNMENT_COLUMNS,
    taxonomy_artifact_paths,
)


def _symlink(link, target, *, target_is_directory=False):
    """Create a test symlink, skipping only unsupported capabilities."""
    try:
        link.symlink_to(
            target,
            target_is_directory=target_is_directory,
        )
    except NotImplementedError:
        pytest.skip("symlink creation is not supported")
    except OSError as error:
        if getattr(error, "winerror", None) == 1314:
            pytest.skip("Windows symlink creation requires privilege")
        raise


@pytest.fixture
def runner(monkeypatch):
    import virmake.workflow.scripts.taxonomy_spec as contract

    monkeypatch.syspath_prepend(str(Path(contract.__file__).parent))
    return importlib.import_module("virmake.workflow.scripts.run_taxonomy")


def _json(path, document):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(document), encoding="utf-8")
    return path


def _args(root):
    genomes = root / "supplied/vOTUs.fasta"
    genomes.parent.mkdir(parents=True)
    genomes.write_text(">vOTU00001\nACGT\n", encoding="utf-8")

    return SimpleNamespace(
        output=root / "output",
        genomes=genomes,
        database=root / "shared/database",
        database_metadata=_json(
            root / "evidence/database_metadata.json",
            {"database": "vcontact3", "resolved_release": "226"},
        ),
        database_check=_json(
            root / "evidence/database_check.json",
            {
                "database": "vcontact3",
                "integrity_check": {
                    "status": "passed",
                    "method": "size-and-selective-sha256",
                    "sha256_file_count": 2,
                    "size_only_file_count": 1,
                },
                "expectation_assessment": {"status": "unknown"},
            },
        ),
        identification_manifest=_json(
            root / "evidence/identification_manifest.json", {}
        ),
        threads=8,
        prefix="vOTU",
        suffix="",
        producer_version="1.2.3",
    )


def _csv(ids):
    header = ",".join(ASSIGNMENT_COLUMNS) + "\n"
    return header + "".join(
        identifier + "," + ",".join(["unclassified"] * 8) + "\n" for identifier in ids
    )


def _mock_execution(
    monkeypatch,
    runner,
    *,
    ids=("reference", "vOTU00002", "vOTU00001"),
    missing=None,
    fail=False,
):
    real_run = subprocess.run
    calls = []

    def execute(command, **kwargs):
        calls.append(command)
        if command[:2] != ["vcontact3", "run"]:
            return real_run(command, **kwargs)

        native = Path(command[command.index("--output") + 1])
        exports = native / "exports"
        exports.mkdir(parents=True)

        if fail:
            (native / "diagnostic.txt").write_text("failed execution")
            raise subprocess.CalledProcessError(1, command)

        if missing != "final":
            (exports / "final_assignments.csv").write_text(_csv(ids), encoding="utf-8")
        if missing != "metrics":
            (exports / "performance_metrics.csv").write_text(
                ",realm,rank,Compo Score\n0,Adnaviria,realm,3.0\n",
                encoding="utf-8",
            )
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(runner.subprocess, "run", execute)
    monkeypatch.setattr(
        runner,
        "tool_record",
        lambda name, command: {
            "name": name,
            "version": "3.1.0",
            "version_output": "vConTACT3 3.1.0",
        },
    )
    return calls


@pytest.fixture
def require_awk():
    if shutil.which("awk") is None:
        pytest.skip("local awk is required for extraction compatibility tests")


def test_success_publication_provenance_and_cleanup(
    tmp_path, monkeypatch, runner, require_awk
):
    args = _args(tmp_path)
    calls = _mock_execution(monkeypatch, runner)
    original_input = args.genomes.read_bytes()
    original_check = args.database_check.read_bytes()

    runner.run(args)

    assert all((args.output / path).is_file() for path in taxonomy_artifact_paths())
    assert not (args.output / "taxonomy/work/vcontact3/cohort").exists()
    assert args.genomes.read_bytes() == original_input
    assert args.database_check.read_bytes() == original_check

    command = calls[0]
    assert command[command.index("--nucleotide") + 1] == str(args.genomes)
    assert command[command.index("--threads") + 1] == "8"
    assert command[command.index("--db-path") + 1] == str(args.database)
    assert command[command.index("--db-domain") + 1] == "prokaryotes"
    assert command[command.index("--db-version") + 1] == "226"

    # Preserve producer order, not sorted sequence-ID order.
    assert (
        args.output / "taxonomy/vcontact3/vOTU_assignments.csv"
    ).read_text() == _csv(("vOTU00002", "vOTU00001"))

    document = json.loads((args.output / "taxonomy/provenance.json").read_text())
    assert document["execution"]["status"] == "completed"
    assert document["execution"]["tool"]["version"] == "3.1.0"
    assert document["execution"]["tool"]["version_output"] == "vConTACT3 3.1.0"
    assert document["summary"]["final_assignment_rows"] == 3
    assert document["summary"]["votu_assignment_rows"] == 2
    assert document["parameters"]["resolved_release"] == "226"
    assert [a["path"] for a in document["artifacts"]] == taxonomy_artifact_paths()
    assert (
        document["inputs"]["database_check"]["assessment"]["integrity_check"]["method"]
        == "size-and-selective-sha256"
    )


def test_empty_input_publishes_skip_without_tool_execution(
    tmp_path, monkeypatch, runner
):
    args = _args(tmp_path)
    args.genomes.write_bytes(b"")
    calls = _mock_execution(monkeypatch, runner)

    runner.run(args)

    # No external commands were executed.
    assert calls == []

    # The workflow still publishes its declared empty outputs.
    assert all((args.output / path).is_file() for path in taxonomy_artifact_paths())
    assert (
        args.output / "taxonomy/vcontact3/vOTU_assignments.csv"
    ).read_text() == _csv(())

    document = json.loads((args.output / "taxonomy/provenance.json").read_text())
    assert document["execution"]["status"] == "skipped_empty"
    assert document["summary"]["final_assignment_rows"] == 0
    assert document["summary"]["votu_assignment_rows"] == 0


def test_successful_header_only_results(tmp_path, monkeypatch, runner, require_awk):
    args = _args(tmp_path)
    _mock_execution(monkeypatch, runner, ids=())

    runner.run(args)

    assert (
        args.output / "taxonomy/vcontact3/vOTU_assignments.csv"
    ).read_text() == _csv(())
    document = json.loads((args.output / "taxonomy/provenance.json").read_text())
    assert document["execution"]["status"] == "completed"
    assert document["summary"]["final_assignment_rows"] == 0
    assert document["summary"]["votu_assignment_rows"] == 0


@pytest.mark.parametrize("missing", ["final", "metrics"])
def test_missing_native_output_preserves_existing_publication(
    tmp_path, monkeypatch, runner, missing
):
    args = _args(tmp_path)
    destination = args.output / "taxonomy/vcontact3/vOTU_assignments.csv"
    destination.parent.mkdir(parents=True)
    destination.write_bytes(b"existing result\n")
    _mock_execution(monkeypatch, runner, missing=missing)

    with pytest.raises(ValueError, match="missing or empty required CSV"):
        runner.run(args)

    assert destination.read_bytes() == b"existing result\n"
    assert (args.output / "taxonomy/work/vcontact3/cohort").is_dir()


def test_failed_execution_retains_scratch_and_does_not_publish(
    tmp_path, monkeypatch, runner
):
    args = _args(tmp_path)
    _mock_execution(monkeypatch, runner, fail=True)

    with pytest.raises(subprocess.CalledProcessError):
        runner.run(args)

    assert (
        args.output / "taxonomy/work/vcontact3/cohort/native/diagnostic.txt"
    ).is_file()
    assert not (args.output / "taxonomy/provenance.json").exists()


def test_retry_starts_with_clean_owned_scratch(
    tmp_path, monkeypatch, runner, require_awk
):
    args = _args(tmp_path)
    scratch = args.output / "taxonomy/work/vcontact3/cohort"
    scratch.mkdir(parents=True)
    (scratch / "obsolete.txt").write_text("old attempt")
    sibling = scratch.parent / "another-job"
    sibling.mkdir()
    (sibling / "keep.txt").write_text("keep")
    _mock_execution(monkeypatch, runner)

    runner.run(args)

    assert not scratch.exists()
    assert (sibling / "keep.txt").read_text() == "keep"


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"database": "other"}, "metadata identity"),
        ({"resolved_release": "latest"}, "resolved database release"),
        ({"resolved_release": 226}, "resolved database release"),
    ],
)
def test_invalid_database_metadata_refuses_execution(
    tmp_path, monkeypatch, runner, changes, message
):
    args = _args(tmp_path)
    document = json.loads(args.database_metadata.read_text())
    document.update(changes)
    _json(args.database_metadata, document)
    calls = _mock_execution(monkeypatch, runner)

    with pytest.raises(ValueError, match=message):
        runner.run(args)

    assert calls == []


def test_failed_database_validation_refuses_execution(tmp_path, monkeypatch, runner):
    args = _args(tmp_path)
    _json(
        args.database_check,
        {"database": "vcontact3", "integrity_check": {"status": "failed"}},
    )
    calls = _mock_execution(monkeypatch, runner)

    with pytest.raises(ValueError, match="integrity check did not pass"):
        runner.run(args)

    assert calls == []


def test_geometry_rejects_duplicate_destinations(tmp_path, runner):
    destination = tmp_path / "published/result.csv"

    with pytest.raises(ValueError, match="duplicate publication destination"):
        runner.validate_geometry(tmp_path / "work/cohort", [destination, destination])


def test_geometry_rejects_destination_in_scratch(tmp_path, runner):
    scratch = tmp_path / "work/cohort"

    with pytest.raises(ValueError, match="collides with execution scratch"):
        runner.validate_geometry(scratch, [scratch / "result.csv"])


def test_geometry_rejects_destination_symlink(tmp_path, runner):
    source = tmp_path / "source.csv"
    source.write_text("original")
    destination = tmp_path / "result.csv"
    _symlink(destination, source)

    with pytest.raises(ValueError, match="publication over symlink"):
        runner.validate_geometry(tmp_path / "work/cohort", [destination])

    assert source.read_text() == "original"
    assert destination.is_symlink()


def test_geometry_rejects_directory_symlink(tmp_path, runner):
    directory = tmp_path / "real"
    directory.mkdir()
    link = tmp_path / "linked"
    _symlink(link, directory, target_is_directory=True)

    with pytest.raises(ValueError, match="directory symlink"):
        runner.validate_geometry(tmp_path / "work/cohort", [link / "result.csv"])

    assert link.is_symlink()
    assert directory.is_dir()


@pytest.mark.parametrize(
    "text",
    [
        "",
        "Genome,Genome\n",
        "Genome,\n",
        "Genome,realm_prediction\nvOTU00001\n",
    ],
)
def test_invalid_csv_is_rejected(tmp_path, runner, text):
    path = tmp_path / "result.csv"
    path.write_text(text)

    with pytest.raises(ValueError):
        runner.validate_csv(path)


def test_csv_required_columns_are_validated(tmp_path, runner):
    path = tmp_path / "result.csv"
    path.write_text("Genome\nvOTU00001\n")

    with pytest.raises(ValueError, match="missing required columns"):
        runner.validate_csv(path, ASSIGNMENT_COLUMNS)


def test_staging_failure_preserves_all_final_files(
    tmp_path, monkeypatch, runner, require_awk
):
    args = _args(tmp_path)
    for relative in taxonomy_artifact_paths():
        destination = args.output / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_bytes(b"previous publication\n")

    _mock_execution(monkeypatch, runner)
    publisher = importlib.import_module("publish_identification")
    real_copy = publisher.shutil.copyfile
    copies = 0

    def fail_second_copy(source, destination):
        nonlocal copies
        copies += 1
        if copies == 2:
            raise OSError("injected staging failure")
        return real_copy(source, destination)

    monkeypatch.setattr(publisher.shutil, "copyfile", fail_second_copy)

    with pytest.raises(OSError, match="injected staging failure"):
        runner.run(args)

    for relative in taxonomy_artifact_paths():
        destination = args.output / relative
        assert destination.read_bytes() == b"previous publication\n"
        assert list(destination.parent.glob(f".{destination.name}.*")) == []

    assert (args.output / "taxonomy/work/vcontact3/cohort").is_dir()


def test_statistics_taxonomy_parser_accepts_header_only_csv(tmp_path):
    from virmake.workflow.scripts.get_vOTU_stats import process_taxonomy_info

    path = tmp_path / "vOTU_assignments.csv"
    path.write_text(_csv(()), encoding="utf-8")

    result = process_taxonomy_info(path)

    assert result.empty
    assert list(result.columns) == [
        "vOTU",
        *ASSIGNMENT_COLUMNS[1:],
    ]


def test_metrics_accepts_native_unnamed_index(tmp_path, runner):
    path = tmp_path / "performance_metrics.csv"
    path.write_text(
        ",realm,rank,Compo Score\n0,Adnaviria,realm,3.0\n",
        encoding="utf-8",
    )

    assert (
        runner.validate_csv(
            path,
            required_columns=("realm", "rank"),
            allow_unnamed_index=True,
        )
        == 1
    )


def test_default_csv_validation_rejects_unnamed_index(tmp_path, runner):
    path = tmp_path / "assignments.csv"
    path.write_text(",Genome\n0,vOTU00001\n", encoding="utf-8")

    with pytest.raises(ValueError, match="invalid CSV header"):
        runner.validate_csv(path)


@pytest.mark.parametrize(
    "text",
    [
        ",realm,,rank\n0,Adnaviria,x,realm\n",
        ",realm,rank,rank\n0,Adnaviria,realm,realm\n",
    ],
)
def test_metrics_rejects_other_invalid_headers(tmp_path, runner, text):
    path = tmp_path / "performance_metrics.csv"
    path.write_text(text, encoding="utf-8")

    with pytest.raises(ValueError, match="invalid CSV header"):
        runner.validate_csv(path, allow_unnamed_index=True)


def test_metrics_rejects_invalid_row_width(tmp_path, runner):
    path = tmp_path / "performance_metrics.csv"
    path.write_text(
        ",realm,rank\n0,Adnaviria\n",
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match="invalid CSV row width"):
        runner.validate_csv(path, allow_unnamed_index=True)
