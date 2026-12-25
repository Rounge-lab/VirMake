"""vConTACT3 database lifecycle, without native tools or downloads."""

import importlib
import json
import os
import subprocess
import sys
from argparse import Namespace

import pytest
import yaml

from virmake import paths


@pytest.fixture
def database(monkeypatch):
    # The adapter uses a sibling import for standalone script execution.
    monkeypatch.syspath_prepend(str(paths.scripts_dir()))

    # Import common first so its global identity is restored after each test.
    common = importlib.import_module("tool_database")
    original_name = common.NAME
    module = importlib.import_module("virmake.workflow.scripts.vcontact3_database")
    common.NAME = original_name
    monkeypatch.setattr(common, "NAME", "vcontact3")

    return module


def _file(path, contents=b"database payload\n"):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(contents)
    return path


def _json(path, document):
    return _file(path, json.dumps(document).encode("utf-8"))


def _expectation(path, files=None):
    return _file(
        path,
        yaml.safe_dump(
            {
                "schema_version": 1,
                "database": "vcontact3",
                "files": files,
            }
        ).encode("utf-8"),
    )


def _args(tmp_path):
    return Namespace(
        root=tmp_path / "shared databases",
        expectation=_expectation(tmp_path / "expectation.yaml"),
        policy="permissive",
        release="latest",
        tool_version="3.1.0",
        metadata=tmp_path / "run/database_setup/vcontact3.json",
        check=tmp_path / "run/database_checks/vcontact3.json",
    )


def _native(data, release="230"):
    """Create the minimal supported native metadata and database families."""
    relative = f"v{release}"

    ordinary = {
        "Genomes Report": f"{relative}/genomes.tsv",
        "gene2genome": f"{relative}/gene2genome.tsv",
        "proteins": f"{relative}/proteins.faa",
        "nucleotides": f"{relative}/nucleotides.fna",
    }

    document = {
        release: {
            "RefSeq": {
                "domains": {
                    "prokaryotes": {
                        **ordinary,
                        "identities": {
                            "100": {
                                "db": f"{relative}/refseq",
                            },
                        },
                    },
                },
            },
            "VOGDB": {
                "mmseqs_db": f"{relative}/vogdb",
                "host_domain": f"{relative}/host_domain.tsv",
                "rank_exclusivity": f"{relative}/rank_exclusivity.tsv",
            },
        },
    }

    for name in [
        *ordinary.values(),
        f"{relative}/host_domain.tsv",
        f"{relative}/rank_exclusivity.tsv",
    ]:
        _file(data / name)

    for name in ["refseq", "vogdb"]:
        prefix = data / relative / name
        _file(prefix)
        _file(prefix.with_name(prefix.name + ".dbtype"), b"\x00" * 4)
        _file(prefix.with_name(prefix.name + ".index"), b"0\t0\t17\n")

    _json(data / f"{release}.json", document)
    return document


def _installed(database, tmp_path):
    args = _args(tmp_path)
    database.prepare(args)
    _, staging = database.installation_paths(args)
    _native(staging / "data")
    database.record(args)
    return args


def _matching_expectation(database, args):
    published, _ = database.installation_paths(args)
    files = database.common.manifest(published / "data")
    _expectation(
        args.expectation,
        {
            name: {
                "size": details["size"],
                "sha256": details["sha256"],
            }
            for name, details in files.items()
        },
    )


def test_prepare_creates_staging_without_publishing(database, tmp_path, capsys):
    args = _args(tmp_path)

    database.prepare(args)

    published, staging = database.installation_paths(args)
    assert capsys.readouterr().out == "build\n"
    assert (staging / "data").is_dir()
    assert not published.exists()


def test_prepare_removes_stale_staging(database, tmp_path, capsys):
    args = _args(tmp_path)
    _, staging = database.installation_paths(args)
    stale = _file(staging / "data/stale.txt")

    database.prepare(args)

    assert capsys.readouterr().out == "build\n"
    assert not stale.exists()
    assert list((staging / "data").iterdir()) == []


def test_prepare_accepts_empty_output_parent(database, tmp_path, capsys):
    args = _args(tmp_path)
    published, staging = database.installation_paths(args)
    published.mkdir(parents=True)

    database.prepare(args)

    assert capsys.readouterr().out == "build\n"
    assert not published.exists()
    assert (staging / "data").is_dir()


def test_prepare_rejects_unknown_installation_without_deleting(database, tmp_path):
    args = _args(tmp_path)
    published, _ = database.installation_paths(args)
    marker = _file(published / "user-owned.txt")

    with pytest.raises(ValueError, match="no completion provenance"):
        database.prepare(args)

    assert marker.read_bytes() == b"database payload\n"


def test_record_publishes_provenance_and_removes_acquisition_artifacts(
    database, tmp_path
):
    args = _args(tmp_path)
    database.prepare(args)
    published, staging = database.installation_paths(args)
    data = staging / "data"
    _native(data)
    _file(data / "v230.tar.xz")
    _file(data / "v230.tar.gz")
    _file(data / "v230/._proteins.faa")

    database.record(args)

    assert published.is_dir()
    assert not staging.exists()
    provenance = json.loads((published / "vcontact3.json").read_text())

    assert provenance["database"] == "vcontact3"
    assert provenance["resolved_release"] == "230"
    assert provenance["requested_release"] == "latest"
    assert provenance["tool_version"] == "3.1.0"
    assert provenance["installation_mode"] == "staging"
    assert provenance["validation"]["native_setup"] == "passed"
    assert provenance["files"] == database.common.manifest(published / "data")
    assert not (published / "data/v230.tar.xz").exists()
    assert not (published / "data/v230.tar.gz").exists()
    assert not list((published / "data").rglob("._*"))


def test_completed_installation_is_reused_without_rewriting(database, tmp_path, capsys):
    args = _installed(database, tmp_path)
    published, staging = database.installation_paths(args)
    provenance = published / "vcontact3.json"
    original = provenance.read_bytes()
    capsys.readouterr()

    database.prepare(args)

    assert capsys.readouterr().out == "reuse\n"
    assert provenance.read_bytes() == original
    assert not staging.exists()


def test_explicit_release_mismatch_preserves_installation(database, tmp_path):
    args = _installed(database, tmp_path)
    published, _ = database.installation_paths(args)
    provenance = published / "vcontact3.json"
    original = provenance.read_bytes()
    args.release = "231"

    with pytest.raises(ValueError, match="Requested vConTACT3 release"):
        database.prepare(args)

    assert provenance.read_bytes() == original


def test_record_refuses_existing_publication(database, tmp_path):
    args = _installed(database, tmp_path)
    published, _ = database.installation_paths(args)
    original = (published / "vcontact3.json").read_bytes()

    with pytest.raises(ValueError, match="existing installation"):
        database.record(args)

    assert (published / "vcontact3.json").read_bytes() == original


@pytest.mark.parametrize(
    "filename",
    ["refseq", "refseq.dbtype", "refseq.index"],
)
def test_missing_mmseqs_family_member_prevents_publication(
    database, tmp_path, filename
):
    args = _args(tmp_path)
    database.prepare(args)
    published, staging = database.installation_paths(args)
    _native(staging / "data")
    (staging / "data/v230" / filename).unlink()

    with pytest.raises(ValueError, match="Missing MMseqs"):
        database.record(args)

    assert not published.exists()
    assert not (staging / "vcontact3.json").exists()


@pytest.mark.parametrize(
    "reference",
    [
        "/outside/proteins.faa",
        "../outside.faa",
        "v230/../outside.faa",
        "v231/proteins.faa",
        "v230\\proteins.faa",
        "",
    ],
)
def test_invalid_native_references_are_rejected(database, tmp_path, reference):
    data = tmp_path / "data"
    document = _native(data)
    document["230"]["RefSeq"]["domains"]["prokaryotes"]["proteins"] = reference
    _json(data / "230.json", document)

    with pytest.raises(ValueError, match="Invalid native database reference"):
        database.common.vcontact3_metadata(data)


@pytest.mark.parametrize("damage", ["missing", "duplicate", "wrong_structure"])
def test_invalid_release_metadata_is_rejected(database, tmp_path, damage):
    data = tmp_path / "data"
    document = _native(data)

    if damage == "missing":
        (data / "230.json").unlink()
    elif damage == "duplicate":
        _json(data / "231.json", document)
    else:
        _json(data / "230.json", {"231": {}})

    with pytest.raises(ValueError):
        database.common.vcontact3_metadata(data)


def test_verify_writes_resolved_metadata_and_integrity_record(database, tmp_path):
    args = _installed(database, tmp_path)
    _matching_expectation(database, args)
    args.policy = "strict"

    database.verify(args)

    metadata = json.loads(args.metadata.read_text())
    assert metadata == {
        "schema_version": 1,
        "database": "vcontact3",
        "resolved_release": "230",
        "native_metadata_relative_path": "230.json",
    }

    check = json.loads(args.check.read_text())
    assert check["requested_release"] == "latest"
    assert check["installation"]["resolved_release"] == "230"
    assert check["installation"]["tool_version"] == "3.1.0"
    assert check["integrity_check"] == {
        "status": "passed",
        "method": "sha256",
    }
    assert check["expectation_assessment"]["status"] == "match"


@pytest.mark.parametrize("damage", ["modified", "missing", "additional"])
def test_integrity_failure_preserves_existing_outputs(database, tmp_path, damage):
    args = _installed(database, tmp_path)
    published, _ = database.installation_paths(args)
    payload = published / "data/v230/proteins.faa"

    if damage == "modified":
        payload.write_bytes(b"changed\n")
    elif damage == "missing":
        payload.unlink()
    else:
        _file(published / "data/additional.txt")

    _file(args.metadata, b"existing metadata\n")
    _file(args.check, b"existing check\n")
    provenance = (published / "vcontact3.json").read_bytes()

    with pytest.raises(ValueError, match="incomplete or modified"):
        database.verify(args)

    assert args.metadata.read_bytes() == b"existing metadata\n"
    assert args.check.read_bytes() == b"existing check\n"
    assert (published / "vcontact3.json").read_bytes() == provenance


@pytest.mark.parametrize("status", ["unknown", "mismatch"])
@pytest.mark.parametrize("policy", ["permissive", "strict"])
def test_expectation_policy(database, tmp_path, status, policy):
    args = _installed(database, tmp_path)

    if status == "mismatch":
        _matching_expectation(database, args)
        expectation = yaml.safe_load(args.expectation.read_text())
        expectation["files"]["230.json"]["size"] += 1
        _expectation(args.expectation, expectation["files"])

    args.policy = policy

    if policy == "strict":
        with pytest.raises(ValueError, match="Strict database validation"):
            database.verify(args)
        assert not args.metadata.exists()
        assert not args.check.exists()
    else:
        database.verify(args)
        check = json.loads(args.check.read_text())
        assert check["expectation_assessment"]["status"] == status


def test_native_metadata_disagreement_with_provenance_is_rejected(database, tmp_path):
    args = _installed(database, tmp_path)
    published, _ = database.installation_paths(args)
    path = published / "vcontact3.json"
    provenance = json.loads(path.read_text())
    provenance["resolved_release"] = "231"
    _json(path, provenance)

    with pytest.raises(ValueError, match="Native metadata disagrees"):
        database.verify(args)

    assert not args.metadata.exists()
    assert not args.check.exists()


def test_cli_runs_without_package_imports_and_handles_spaces(database, tmp_path):
    args = _args(tmp_path)
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)

    result = subprocess.run(
        [
            sys.executable,
            database.__file__,
            "prepare",
            "--root",
            str(args.root),
            "--expectation",
            str(args.expectation),
            "--policy",
            args.policy,
            "--release",
            args.release,
        ],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
        timeout=30,
    )

    assert result.returncode == 0, result.stdout + result.stderr
    assert result.stdout == "build\n"
    assert (args.root / "staging/vcontact3/data").is_dir()


@pytest.mark.parametrize("release", ["", "-1", "230.1", "../230", "２３０"])
def test_cli_rejects_invalid_release_before_creating_installation(
    database, tmp_path, release
):
    args = _args(tmp_path)

    result = subprocess.run(
        [
            sys.executable,
            database.__file__,
            "prepare",
            "--root",
            str(args.root),
            "--expectation",
            str(args.expectation),
            "--release",
            release,
        ],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=30,
    )

    assert result.returncode != 0
    assert "--release must be" in result.stderr
    assert not args.root.exists()
