"""IDENTIFICATION provenance from explicit producer evidence."""

import json

import pytest

from virmake.workflow.scripts.identification_provenance import (
    build_identification_provenance,
    read_document,
    write_identification_provenance,
)
from virmake.workflow.scripts.identification_spec import (
    identification_artifacts,
)


def _write(path, document):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(document), encoding="utf-8")
    return path


def _tool(name, version="1.2.3"):
    return {
        "name": name,
        "version": version,
        "version_output": f"{name} {version}",
    }


def _update(path, **changes):
    document = json.loads(path.read_text(encoding="utf-8"))
    document.update(changes)
    _write(path, document)


def _inputs(
    root,
    *,
    identifier="genomad",
    sample_ids=("B", "A"),
    statuses=("completed", "skipped_empty"),
    galah_status="completed",
):
    output = root / "output"
    evidence = root / "evidence"

    summary_files = (
        {
            sample_id: ["virus_summary.tsv", "virus_proteins.faa"]
            for sample_id in sample_ids
        }
        if identifier == "genomad"
        else None
    )
    artifacts = identification_artifacts(
        sample_ids,
        identifier,
        genomad_summary_files=summary_files,
    )
    for artifact in artifacts:
        if artifact.role == "provenance":
            continue
        path = output / artifact.path
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"")

    identifier_records = {}
    checkv_records = {}
    inventories = {}

    for sample_id, status in zip(sample_ids, statuses, strict=True):
        identifier_records[sample_id] = _write(
            evidence / f"{sample_id}.identifier.json",
            _tool(identifier),
        )
        checkv_records[sample_id] = _write(
            evidence / f"{sample_id}.checkv.json",
            {
                "schema_version": "1.0",
                "status": status,
                "tool": _tool("checkv", "1.0.3"),
            },
        )
        if identifier == "genomad":
            inventories[sample_id] = _write(
                evidence / f"{sample_id}.inventory.json",
                {
                    "schema_version": "1.0",
                    "summary_files": summary_files[sample_id],
                },
            )

    empty = galah_status == "skipped_empty"
    galah_summary = _write(
        output / "identification/galah/summary.json",
        {
            "status": galah_status,
            "tool": _tool("galah"),
            "input_sequence_count": 0 if empty else 8,
            "votu_count": 0 if empty else 4,
        },
    )

    database_checks = {
        name: _write(
            evidence / f"{name}.database.json",
            {
                "database": name,
                "integrity_check": {"status": "passed"},
                "version_assessment": {"status": "unknown"},
            },
        )
        for name in (identifier, "checkv")
    }
    upstream_manifests = {
        name: _write(evidence / f"{name}.manifest.json", {})
        for name in ("assembly", "qc")
    }

    return {
        "sample_ids": sample_ids,
        "identifier": identifier,
        "producer_version": " 1.2.3 ",
        "output_dir": output,
        "identifier_records": identifier_records,
        "checkv_records": checkv_records,
        "galah_summary": galah_summary,
        "database_checks": database_checks,
        "upstream_manifests": upstream_manifests,
        "parameters": {"minimum_length": 1000},
        "genomad_inventories": inventories if identifier == "genomad" else None,
    }


@pytest.mark.parametrize("identifier", ["genomad", "virsorter2"])
def test_cohort_evidence_inventory_and_summary(tmp_path, identifier):
    kwargs = _inputs(tmp_path, identifier=identifier)
    document = build_identification_provenance(**kwargs)

    assert document["schema_version"] == "1.0"
    assert document["producer"] == {
        "name": "virmake",
        "version": "1.2.3",
    }
    assert document["inputs"]["sample_ids"] == ["B", "A"]
    assert document["parameters"] == {"minimum_length": 1000}
    assert [sample["sample_id"] for sample in document["samples"]] == ["B", "A"]
    assert document["summary"] == {
        "sample_count": 2,
        "identifier": identifier,
        "checkv_completed_count": 1,
        "checkv_skipped_empty_count": 1,
        "selected_sequence_count": 8,
        "votu_count": 4,
        "dereplication_status": "completed",
    }

    for sample in document["samples"]:
        assert sample["identifier"] == {
            "status": "completed",
            "tool": _tool(identifier),
        }
        assert sample["checkv"]["tool"] == _tool("checkv", "1.0.3")
        assert ("genomad_publication" in sample) == (identifier == "genomad")

    assert document["dereplication"] == read_document(kwargs["galah_summary"])
    assert document["inputs"]["upstream_manifests"] == {
        name: str(path) for name, path in kwargs["upstream_manifests"].items()
    }

    for name, path in kwargs["database_checks"].items():
        assert document["inputs"]["database_checks"][name] == {
            "record": str(path),
            "assessment": read_document(path),
        }

    assert {artifact["path"] for artifact in document["artifacts"]} >= {
        "identification/viral_contigs/B.fasta",
        "identification/predicted_viruses/A.fasta",
        "identification/galah/vOTUs.fasta",
        "identification/provenance.json",
    }

    # Provenance declares itself but must not require its own prior output.
    assert not (kwargs["output_dir"] / "identification/provenance.json").exists()


def test_genomad_publication_evidence_is_preserved(tmp_path):
    kwargs = _inputs(tmp_path)
    document = build_identification_provenance(**kwargs)

    for sample in document["samples"]:
        path = kwargs["genomad_inventories"][sample["sample_id"]]
        assert sample["genomad_publication"] == {
            "record": str(path),
            "publication": read_document(path),
        }


def test_empty_cohort_preserves_zero_counts(tmp_path):
    kwargs = _inputs(
        tmp_path,
        statuses=("skipped_empty", "skipped_empty"),
        galah_status="skipped_empty",
    )
    summary = build_identification_provenance(**kwargs)["summary"]

    assert summary["checkv_completed_count"] == 0
    assert summary["checkv_skipped_empty_count"] == 2
    assert summary["selected_sequence_count"] == 0
    assert summary["votu_count"] == 0
    assert summary["dereplication_status"] == "skipped_empty"


def test_assembly_only_upstream_reference_is_allowed(tmp_path):
    kwargs = _inputs(tmp_path)
    del kwargs["upstream_manifests"]["qc"]

    document = build_identification_provenance(**kwargs)

    assert set(document["inputs"]["upstream_manifests"]) == {"assembly"}


def test_missing_retained_file_is_rejected(tmp_path):
    kwargs = _inputs(tmp_path)
    path = kwargs["output_dir"] / "identification/viral_contigs/B.fasta"
    path.unlink()

    with pytest.raises(ValueError, match="missing retained artifact"):
        build_identification_provenance(**kwargs)


@pytest.mark.parametrize("record_key", ["identifier_records", "checkv_records"])
def test_record_sample_mismatch_is_rejected(tmp_path, record_key):
    kwargs = _inputs(tmp_path)
    del kwargs[record_key]["A"]

    with pytest.raises(ValueError, match="record sample mismatch"):
        build_identification_provenance(**kwargs)


@pytest.mark.parametrize("version", ["", " ", None, 123])
def test_invalid_producer_version_is_rejected(tmp_path, version):
    kwargs = _inputs(tmp_path)
    kwargs["producer_version"] = version

    with pytest.raises(ValueError, match="producer_version"):
        build_identification_provenance(**kwargs)


def test_parameters_must_be_a_dictionary(tmp_path):
    kwargs = _inputs(tmp_path)
    kwargs["parameters"] = []

    with pytest.raises(ValueError, match="parameters must be a dictionary"):
        build_identification_provenance(**kwargs)


@pytest.mark.parametrize(
    ("record", "message"),
    [
        (
            {"name": "other", "version": "1", "version_output": "other 1"},
            "unexpected tool name",
        ),
        (
            {"name": "genomad", "version_output": "genomad 1"},
            "missing or invalid version",
        ),
        (
            {"name": "genomad", "version": "1", "version_output": " "},
            "missing or invalid version_output",
        ),
    ],
)
def test_invalid_identifier_tool_evidence_is_rejected(tmp_path, record, message):
    kwargs = _inputs(tmp_path)
    _write(kwargs["identifier_records"]["B"], record)

    with pytest.raises(ValueError, match=message):
        build_identification_provenance(**kwargs)


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"schema_version": "2.0"}, "unsupported execution schema"),
        ({"status": "skipped"}, "invalid execution status"),
        ({"tool": None}, "missing tool record"),
        ({"tool": _tool("other")}, "unexpected tool name"),
    ],
)
def test_invalid_checkv_execution_evidence_is_rejected(tmp_path, changes, message):
    kwargs = _inputs(tmp_path)
    _update(kwargs["checkv_records"]["B"], **changes)

    with pytest.raises(ValueError, match=message):
        build_identification_provenance(**kwargs)


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"status": "unknown"}, "invalid execution status"),
        ({"tool": None}, "missing tool record"),
        ({"tool": _tool("other")}, "unexpected tool name"),
        ({"input_sequence_count": -1}, "non-negative integer"),
        ({"input_sequence_count": True}, "non-negative integer"),
        ({"votu_count": 1.5}, "non-negative integer"),
        ({"votu_count": "4"}, "non-negative integer"),
        ({"votu_count": 9}, "exceeds input sequence count"),
        ({"votu_count": 0}, "completed record has zero"),
        (
            {"input_sequence_count": 0, "votu_count": 0},
            "completed record has zero",
        ),
        ({"status": "skipped_empty"}, "skipped_empty record has nonzero"),
    ],
)
def test_invalid_galah_evidence_is_rejected(tmp_path, changes, message):
    kwargs = _inputs(tmp_path)
    _update(kwargs["galah_summary"], **changes)

    with pytest.raises(ValueError, match=message):
        build_identification_provenance(**kwargs)


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"schema_version": "2.0"}, "unsupported inventory schema"),
        ({"summary_files": "virus_summary.tsv"}, "invalid summary_files"),
        ({"summary_files": []}, "lacks virus_summary.tsv"),
    ],
)
def test_invalid_genomad_inventory_is_rejected(tmp_path, changes, message):
    kwargs = _inputs(tmp_path)
    _update(kwargs["genomad_inventories"]["B"], **changes)

    with pytest.raises(ValueError, match=message):
        build_identification_provenance(**kwargs)


def test_missing_genomad_inventory_mapping_is_rejected(tmp_path):
    kwargs = _inputs(tmp_path)
    kwargs["genomad_inventories"] = None

    with pytest.raises(ValueError, match="geNomad inventory sample mismatch"):
        build_identification_provenance(**kwargs)


def test_virsorter2_rejects_genomad_inventories(tmp_path):
    kwargs = _inputs(tmp_path, identifier="virsorter2")
    kwargs["genomad_inventories"] = {}

    with pytest.raises(ValueError, match="supplied for another identifier"):
        build_identification_provenance(**kwargs)


def test_database_check_set_must_match_identifier(tmp_path):
    kwargs = _inputs(tmp_path)
    del kwargs["database_checks"]["checkv"]

    with pytest.raises(ValueError, match="database-check set mismatch"):
        build_identification_provenance(**kwargs)


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"database": "other"}, "unexpected database identity"),
        ({"integrity_check": {"status": "failed"}}, "did not pass"),
        ({"integrity_check": {}}, "did not pass"),
    ],
)
def test_invalid_database_evidence_is_rejected(tmp_path, changes, message):
    kwargs = _inputs(tmp_path)
    _update(kwargs["database_checks"]["checkv"], **changes)

    with pytest.raises(ValueError, match=message):
        build_identification_provenance(**kwargs)


@pytest.mark.parametrize("assessment", ["unknown", "mismatch"])
def test_permissive_database_assessments_are_preserved(tmp_path, assessment):
    kwargs = _inputs(tmp_path)
    path = kwargs["database_checks"]["checkv"]
    _update(path, version_assessment={"status": assessment})

    document = build_identification_provenance(**kwargs)

    assert (
        (
            document["inputs"]["database_checks"]["checkv"]["assessment"][
                "version_assessment"
            ]["status"]
        )
        == assessment
    )


def test_assembly_manifest_is_required(tmp_path):
    kwargs = _inputs(tmp_path)
    del kwargs["upstream_manifests"]["assembly"]

    with pytest.raises(ValueError, match="assembly manifest reference"):
        build_identification_provenance(**kwargs)


def test_unexpected_upstream_manifest_is_rejected(tmp_path):
    kwargs = _inputs(tmp_path)
    kwargs["upstream_manifests"]["other"] = kwargs["upstream_manifests"]["qc"]

    with pytest.raises(ValueError, match="unexpected upstream manifest name"):
        build_identification_provenance(**kwargs)


@pytest.mark.parametrize("document", [[], None, "text", 42])
def test_non_object_documents_are_rejected(tmp_path, document):
    path = _write(tmp_path / "record.json", document)

    with pytest.raises(ValueError, match="expected a JSON object"):
        read_document(path)


def test_writer_persists_document(tmp_path):
    kwargs = _inputs(tmp_path)
    destination = kwargs["output_dir"] / "identification/provenance.json"
    expected = build_identification_provenance(**kwargs)

    write_identification_provenance(destination, **kwargs)

    # JSON arrays round-trip as lists, including tuple-valued artifact fields.
    assert read_document(destination) == json.loads(json.dumps(expected))


def test_failed_build_preserves_existing_destination(tmp_path):
    kwargs = _inputs(tmp_path)
    destination = kwargs["output_dir"] / "identification/provenance.json"
    original = b"existing provenance\n"
    destination.write_bytes(original)
    _update(kwargs["galah_summary"], tool=None)

    with pytest.raises(ValueError, match="missing tool record"):
        write_identification_provenance(destination, **kwargs)

    assert destination.read_bytes() == original
