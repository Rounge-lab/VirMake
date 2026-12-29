"""Fresh stage-manifest verification and publication.

No coda or scientific tools are executed.
"""

import json
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

from virmake.workflow.scripts import verify_stage


def _manifest(run_id="run-42"):
    return {
        "schema_version": "0.5.0",
        "producer": {
            "name": "virmake",
            "version": "1.2.3",
            "run_id": run_id,
        },
        "dimensions": {},
        "artifacts": [
            {
                "id": "test-artifact",
                "type": "virmake.test.artifact",
                "schema_version": "1.0",
                "path": "test/artifact.json",
                "format": "json",
                "status": "complete",
                "verification": {
                    "format": "json",
                    "status": "ok",
                },
            }
        ],
    }


@pytest.fixture
def args(tmp_path):
    output = tmp_path / "published outputs"
    output.mkdir()

    manifest = output / "mapping_manifest.json"
    manifest.write_bytes(b"previous completion evidence\n")

    spec = output / "mapping_spec.yaml"
    spec.write_text(
        "producer:\n  name: virmake\n  version: 1.2.3\nartifacts: []\n",
        encoding="utf-8",
    )

    return SimpleNamespace(
        manifest=manifest,
        spec=spec,
        run_id="run-42",
    )


def _candidates(args):
    return list(args.manifest.parent.glob(f".{args.manifest.stem}.verification.*.json"))


def _write_candidate(command, document):
    candidate = Path(command[2])
    candidate.write_text(
        json.dumps(document),
        encoding="utf-8",
    )
    return candidate


def _symlink(link, target, *, directory=False):
    try:
        link.symlink_to(
            target,
            target_is_directory=directory,
        )
    except NotImplementedError:
        pytest.skip("symlink creation is unsupported")
    except OSError as error:
        if getattr(error, "winerror", None) == 1314:
            pytest.skip("Windows symlink creation requires privilege")
        raise


def test_success_uses_fresh_sibling_and_publishes(args, monkeypatch):
    calls = []

    def execute(command, **kwargs):
        calls.append(command)
        candidate = Path(command[2])

        assert command[:2] == ["workflow-coda", "verify"]
        assert command[3:] == [
            "--spec",
            str(args.spec.absolute()),
            "--run-id",
            args.run_id,
            "--on-failure",
            "fail",
        ]
        assert kwargs == {"check": True}
        assert candidate.parent == args.manifest.parent.absolute()
        assert not candidate.exists()
        assert not args.manifest.exists()

        _write_candidate(command, _manifest())
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(verify_stage.subprocess, "run", execute)

    verify_stage.run(args)

    assert len(calls) == 1
    assert json.loads(args.manifest.read_text(encoding="utf-8")) == _manifest()
    assert _candidates(args) == []


def test_failed_coda_removes_old_evidence_and_candidate(args, monkeypatch):
    def execute(command, **kwargs):
        document = _manifest()
        document["artifacts"][0]["status"] = "failed"
        _write_candidate(command, document)
        raise subprocess.CalledProcessError(1, command)

    monkeypatch.setattr(verify_stage.subprocess, "run", execute)

    with pytest.raises(subprocess.CalledProcessError):
        verify_stage.run(args)

    assert not args.manifest.exists()
    assert _candidates(args) == []


@pytest.mark.parametrize(
    "damage",
    [
        "wrong-run",
        "wrong-producer",
        "wrong-schema",
        "missing-dimensions",
        "empty-artifacts",
        "partial-artifact",
        "missing-artifact",
        "failed-artifact",
        "failed-verification",
        "missing-verification",
    ],
)
def test_unsuccessful_candidate_is_not_published(args, monkeypatch, damage):
    document = _manifest()
    artifact = document["artifacts"][0]

    if damage == "wrong-run":
        document["producer"]["run_id"] = "another-run"
    elif damage == "wrong-producer":
        document["producer"]["name"] = "another-workflow"
    elif damage == "wrong-schema":
        document["schema_version"] = "0.4.0"
    elif damage == "missing-dimensions":
        del document["dimensions"]
    elif damage == "empty-artifacts":
        document["artifacts"] = []
    elif damage == "partial-artifact":
        artifact["status"] = "partial"
    elif damage == "missing-artifact":
        artifact["status"] = "missing"
    elif damage == "failed-artifact":
        artifact["status"] = "failed"
    elif damage == "failed-verification":
        artifact["verification"]["status"] = "failed"
    else:
        del artifact["verification"]

    def execute(command, **kwargs):
        _write_candidate(command, document)
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(verify_stage.subprocess, "run", execute)

    with pytest.raises(ValueError):
        verify_stage.run(args)

    assert not args.manifest.exists()
    assert _candidates(args) == []


@pytest.mark.parametrize("damage", ["malformed", "missing"])
def test_invalid_candidate_file_is_not_published(args, monkeypatch, damage):
    def execute(command, **kwargs):
        if damage == "malformed":
            Path(command[2]).write_text("{invalid JSON", encoding="utf-8")
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(verify_stage.subprocess, "run", execute)

    with pytest.raises(ValueError):
        verify_stage.run(args)

    assert not args.manifest.exists()
    assert _candidates(args) == []


def test_missing_spec_invalidates_old_evidence(args, monkeypatch):
    args.spec.unlink()

    def unexpected_execution(*arguments, **kwargs):
        pytest.fail("coda must not execute without a spec")

    monkeypatch.setattr(
        verify_stage.subprocess,
        "run",
        unexpected_execution,
    )

    with pytest.raises(ValueError, match="missing verification spec"):
        verify_stage.run(args)

    assert not args.manifest.exists()
    assert _candidates(args) == []


def test_destination_symlink_is_rejected_before_invalidation(
    args, tmp_path, monkeypatch
):
    target = tmp_path / "old_manifest.json"
    target.write_bytes(b"keep old evidence\n")

    args.manifest.unlink()
    _symlink(args.manifest, target)

    def unexpected_execution(*arguments, **kwargs):
        pytest.fail("coda must not execute through an unsafe destination")

    monkeypatch.setattr(
        verify_stage.subprocess,
        "run",
        unexpected_execution,
    )

    with pytest.raises(ValueError, match="publication over symlink"):
        verify_stage.run(args)

    assert args.manifest.is_symlink()
    assert target.read_bytes() == b"keep old evidence\n"
    assert _candidates(args) == []


def test_symlink_ancestor_is_rejected_before_invalidation(args, tmp_path, monkeypatch):
    original = args.manifest.read_bytes()
    link = tmp_path / "linked outputs"
    _symlink(link, args.manifest.parent, directory=True)
    args.manifest = link / args.manifest.name

    def unexpected_execution(*arguments, **kwargs):
        pytest.fail("coda must not execute through a symlink ancestor")

    monkeypatch.setattr(
        verify_stage.subprocess,
        "run",
        unexpected_execution,
    )

    with pytest.raises(ValueError, match="directory symlink"):
        verify_stage.run(args)

    assert args.manifest.read_bytes() == original
    assert _candidates(args) == []


def test_replacement_failure_cleans_candidate(args, monkeypatch):
    def execute(command, **kwargs):
        _write_candidate(command, _manifest())
        return subprocess.CompletedProcess(command, 0)

    def failed_replace(source, destination):
        raise OSError("injected publication failure")

    monkeypatch.setattr(verify_stage.subprocess, "run", execute)
    monkeypatch.setattr(verify_stage.os, "replace", failed_replace)

    with pytest.raises(OSError, match="injected publication failure"):
        verify_stage.run(args)

    assert not args.manifest.exists()
    assert _candidates(args) == []


def test_spec_destination_overlap_preserves_spec(args, monkeypatch):
    args.manifest = args.spec
    original = args.spec.read_bytes()

    def unexpected_execution(*arguments, **kwargs):
        pytest.fail("coda must not execute with overlapping paths")

    monkeypatch.setattr(
        verify_stage.subprocess,
        "run",
        unexpected_execution,
    )

    with pytest.raises(ValueError, match="overlaps verification spec"):
        verify_stage.run(args)

    assert args.spec.read_bytes() == original


@pytest.mark.parametrize("run_id", ["", "   ", None, 42])
def test_invalid_run_id_preserves_old_evidence(args, monkeypatch, run_id):
    original = args.manifest.read_bytes()
    args.run_id = run_id

    def unexpected_execution(*arguments, **kwargs):
        pytest.fail("coda must not execute with an invalid run ID")

    monkeypatch.setattr(
        verify_stage.subprocess,
        "run",
        unexpected_execution,
    )

    with pytest.raises(ValueError, match="run_id must be non-blank"):
        verify_stage.run(args)

    assert args.manifest.read_bytes() == original
    assert _candidates(args) == []
