import copy
import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest
import yaml
from dbmgr.identity import artifact_id
from dbmgr.loading import load_lockfile
from dbmgr.lockfile import validate_lockfile

SCRIPT = Path(__file__).resolve().parents[2] / "devtools" / "generate_database_lock.py"
MODULE_SPEC = importlib.util.spec_from_file_location("database_lock_generator", SCRIPT)
assert MODULE_SPEC is not None
assert MODULE_SPEC.loader is not None
generator = importlib.util.module_from_spec(MODULE_SPEC)
MODULE_SPEC.loader.exec_module(generator)


@pytest.fixture
def definitions():
    source = {
        "schema_version": 1,
        "kind": "source",
        "name": "fixture-source",
        "release": "fixture-1",
        "files": [
            {
                "path": "downloads/volume.fna.gz",
                "sha256": "a" * 64,
                "checksum_origin": "local",
            }
        ],
        "outputs": {
            "tool_path": {"path": "downloads", "type": "directory"},
            "required": [{"path": "downloads/volume.fna.gz", "type": "file"}],
        },
        "acquisition": {
            "files": [
                {
                    "path": "downloads/volume.fna.gz",
                    "urls": ["https://example.org/volume.fna.gz"],
                }
            ]
        },
    }
    derived = {
        "schema_version": 1,
        "kind": "index",
        "name": "fixture-fasta",
        "release": "fixture-1",
        "inputs": [{"name": "source", "artifact": "fixture-source"}],
        "builder": {
            "name": "fixture-builder",
            "version": "1",
            "parameters": {
                "volume_order": ["downloads/volume.fna.gz"],
                "output": "viral_refseq.fna",
            },
        },
        "outputs": {
            "tool_path": {"path": "viral_refseq.fna", "type": "file"},
            "required": [{"path": "viral_refseq.fna", "type": "file"}],
        },
    }
    return [source, derived]


def test_build_validates_preserves_order_and_does_not_mutate(definitions):
    originals = copy.deepcopy(definitions)
    lock = generator.build_lock(
        list(reversed(definitions)),
        {"reference": ["fixture-fasta", "fixture-source"]},
    )
    validate_lockfile(lock)
    assert definitions == originals

    derived_id, source_id = lock["artifacts"]
    assert lock["requirements"]["reference"]["acceptable"] == [
        derived_id,
        source_id,
    ]
    source = lock["artifacts"][source_id]
    derived = lock["artifacts"][derived_id]
    assert "acquisition" not in source["specification"]
    assert source["acquisition"] == definitions[0]["acquisition"]
    assert derived["specification"]["inputs"] == [
        {"name": "source", "artifact_id": source_id}
    ]
    for identity, entry in lock["artifacts"].items():
        assert artifact_id(entry["specification"]) == identity


def test_urls_do_not_change_identity_but_checksums_do(definitions):
    requirements = {"reference": ["fixture-fasta"]}
    original = generator.build_lock(definitions, requirements)

    changed = copy.deepcopy(definitions)
    changed[0]["acquisition"]["files"][0]["urls"] = [
        "https://example.org/another-mirror.fna.gz"
    ]
    mirror = generator.build_lock(changed, requirements)
    assert list(mirror["artifacts"]) == list(original["artifacts"])
    assert mirror != original

    changed[0]["files"][0]["sha256"] = "b" * 64
    checksum = generator.build_lock(changed, requirements)
    assert set(checksum["artifacts"]).isdisjoint(original["artifacts"])


@pytest.mark.parametrize(
    "case, message",
    [
        ("duplicate", "duplicate artifact name"),
        ("missing_input", "unknown artifact name"),
        ("cycle", "dependency cycle"),
        ("constraints", "nonempty constraints"),
        ("invalid", "sha256"),
        ("missing_requirement", "unknown artifact name"),
        ("duplicate_candidate", "duplicates a previous"),
    ],
)
def test_invalid_generation_fails(definitions, case, message):
    requirements = {"reference": ["fixture-fasta"]}
    if case == "duplicate":
        definitions.append(copy.deepcopy(definitions[0]))
    elif case == "missing_input":
        definitions[1]["inputs"][0]["artifact"] = "missing"
    elif case == "cycle":
        definitions[1]["inputs"][0]["artifact"] = "fixture-fasta"
    elif case == "constraints":
        definitions[1]["constraints"] = {"unsupported": True}
    elif case == "invalid":
        definitions[0]["files"][0]["sha256"] = "placeholder"
    elif case == "missing_requirement":
        requirements["reference"] = ["missing"]
    elif case == "duplicate_candidate":
        requirements["reference"].append("fixture-fasta")

    with pytest.raises(ValueError, match=message):
        generator.build_lock(definitions, requirements)


def test_empty_constraints_are_omitted(definitions):
    definitions[1]["constraints"] = {}
    lock = generator.build_lock(definitions, {"reference": ["fixture-fasta"]})
    assert all(
        "constraints" not in entry["specification"]
        for entry in lock["artifacts"].values()
    )


def _invoke(paths, destination):
    command = [sys.executable, str(SCRIPT)]
    for path in paths:
        command.extend(["--definition", str(path)])
    command.extend(
        [
            "--requirement",
            "reference=fixture-fasta",
            "--output",
            str(destination),
        ]
    )
    return subprocess.run(command, capture_output=True, text=True, check=False)


def test_cli_writes_valid_rerunnable_lock(definitions, tmp_path):
    paths = []
    for index, definition in enumerate(definitions):
        path = tmp_path / f"definition {index}.yaml"
        path.write_text(yaml.safe_dump(definition), encoding="utf-8")
        paths.append(path)
    destination = tmp_path / "output with spaces" / "databases.lock.yaml"

    for _ in range(2):
        result = _invoke(paths, destination)
        assert result.returncode == 0, result.stderr
        assert load_lockfile(destination) == generator.build_lock(
            definitions, {"reference": ["fixture-fasta"]}
        )
        assert list(destination.parent.iterdir()) == [destination]


@pytest.mark.parametrize("extension", ["yaml", "json"])
def test_duplicate_keys_preserve_existing_destination(tmp_path, extension):
    definition = tmp_path / f"duplicate.{extension}"
    content = (
        "kind: source\nkind: index\n"
        if extension == "yaml"
        else '{"kind": "source", "kind": "index"}'
    )
    definition.write_text(content, encoding="utf-8")
    destination = tmp_path / "databases.lock.yaml"
    destination.write_bytes(b"existing reviewed lock\n")

    result = _invoke([definition], destination)
    assert result.returncode != 0
    assert "duplicate mapping key" in result.stderr
    assert destination.read_bytes() == b"existing reviewed lock\n"


def test_invalid_lock_does_not_replace_destination(tmp_path):
    destination = tmp_path / "databases.lock.yaml"
    destination.write_bytes(b"existing reviewed lock\n")
    with pytest.raises(ValueError):
        generator.write_lock(destination, {"schema_version": 1})
    assert destination.read_bytes() == b"existing reviewed lock\n"
