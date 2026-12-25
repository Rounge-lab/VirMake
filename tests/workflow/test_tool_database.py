"""Shared database manifest and expectation-policy tests."""

import importlib

import pytest

from virmake import paths


@pytest.fixture
def common(monkeypatch):
    monkeypatch.syspath_prepend(str(paths.scripts_dir()))
    module = importlib.import_module("tool_database")

    # Restore the database identity after each test, avoiding leakage into
    # DRAM and vConTACT3 adapter tests.
    monkeypatch.setattr(module, "NAME", "genomad")
    return module


def test_large_file_is_not_hashed(common, tmp_path, monkeypatch):
    data = tmp_path / "data"
    data.mkdir()
    (data / "payload").write_bytes(b"123456")

    monkeypatch.setattr(common, "HASH_MAX_BYTES", 5)

    def unexpected_hash(path):
        pytest.fail(f"Large file was hashed: {path}")

    monkeypatch.setattr(common, "sha256", unexpected_hash)

    assert common.manifest(data) == {
        "payload": {"size": 6},
    }


def test_small_file_is_hashed(common, tmp_path, monkeypatch):
    data = tmp_path / "data"
    data.mkdir()
    payload = data / "payload"
    payload.write_bytes(b"12345")
    monkeypatch.setattr(common, "HASH_MAX_BYTES", 5)

    assert common.manifest(data) == {
        "payload": {
            "size": 5,
            "sha256": common.sha256(payload),
        },
    }


def test_verification_preserves_recorded_hash_method(common, tmp_path, monkeypatch):
    data = tmp_path / "data"
    data.mkdir()
    payload = data / "payload"
    payload.write_bytes(b"original")

    recorded = {
        "payload": {
            "size": payload.stat().st_size,
            "sha256": common.sha256(payload),
        },
    }
    monkeypatch.setattr(common, "HASH_MAX_BYTES", 0)

    assert common.manifest(data, recorded=recorded) == recorded

    payload.write_bytes(b"modified")  # Same size.
    assert common.manifest(data, recorded=recorded) != recorded


def test_size_only_method_is_not_upgraded(common, tmp_path, monkeypatch):
    data = tmp_path / "data"
    data.mkdir()
    payload = data / "payload"
    payload.write_bytes(b"original")
    recorded = {"payload": {"size": 8}}

    monkeypatch.setattr(common, "HASH_MAX_BYTES", 100)

    def unexpected_hash(path):
        pytest.fail(f"Size-only file was hashed: {path}")

    monkeypatch.setattr(common, "sha256", unexpected_hash)

    payload.write_bytes(b"modified")
    assert common.manifest(data, recorded=recorded) == recorded

    payload.write_bytes(b"changed size")
    assert common.manifest(data, recorded=recorded) != recorded


def test_subset_expectation_ignores_unlisted_files(common):
    actual = {
        "portable.tsv": {"size": 10},
        "DRAM.config": {"size": 999},
    }
    expectation = {
        "inventory_scope": "subset",
        "files": {"portable.tsv": {"size": 10}},
    }

    result = common.assess(actual, expectation, "strict")
    assert result["status"] == "match"


def test_complete_expectation_still_rejects_additional_files(common):
    actual = {
        "portable.tsv": {"size": 10},
        "additional": {"size": 1},
    }
    expectation = {
        "files": {"portable.tsv": {"size": 10}},
    }

    with pytest.raises(ValueError, match="Additional file"):
        common.assess(actual, expectation, "strict")


def test_uncalculated_expected_hash_is_not_a_match(common):
    expectation = {
        "inventory_scope": "subset",
        "files": {
            "large": {"sha256": "a" * 64},
        },
    }

    result = common.assess(
        {"large": {"size": 1000}},
        expectation,
        "permissive",
    )

    assert result["status"] == "mismatch"
    assert "was not calculated" in result["issues"][0]
