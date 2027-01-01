"""TAXONOMY retained inventory and coda declarations."""

import pytest

from virmake.workflow.scripts import taxonomy_spec as contract


def test_inventory_and_specification_agree():
    paths = contract.taxonomy_artifact_paths()
    spec = contract.build_taxonomy_spec("1.2.3")

    assert paths == [
        "taxonomy/vcontact3/exports/final_assignments.csv",
        "taxonomy/vcontact3/vOTU_assignments.csv",
        "taxonomy/vcontact3/exports/performance_metrics.csv",
        "taxonomy/provenance.json",
    ]
    assert [artifact["file"] for artifact in spec["artifacts"]] == paths
    assert len(paths) == len(set(paths))

    assert spec["producer"] == {"name": "virmake", "version": "1.2.3"}
    assert len({a["id"] for a in spec["artifacts"]}) == len(paths)
    assert len({a["type"] for a in spec["artifacts"]}) == len(paths)
    assert all(a["module_id"] == "taxonomy" for a in spec["artifacts"])
    assert all(a["schema_version"] == "1.0" for a in spec["artifacts"])
    assert all("for_each" not in a for a in spec["artifacts"])


def test_csv_contract_accepts_header_only_results():
    artifacts = contract.build_taxonomy_spec("1.0")["artifacts"]

    for artifact in artifacts[:3]:
        assert artifact["format"] == "core.tabular"
        assert artifact["criteria"]["sep"] == ","
        assert artifact["criteria"]["header"] is True
        assert artifact["criteria"]["min_rows"] == 0

    for artifact in artifacts[:2]:
        assert artifact["criteria"]["columns"] == list(contract.ASSIGNMENT_COLUMNS)

    assert artifacts[2]["criteria"]["columns"] == ["realm", "rank"]


def test_provenance_has_stable_semantic_identity():
    artifact = contract.build_taxonomy_spec("1.0")["artifacts"][-1]

    assert artifact["id"] == "taxonomy-provenance"
    assert artifact["type"] == "virmake.taxonomy.provenance"
    assert artifact["format"] == "json"
    assert artifact["criteria"]["keys"] == [
        "schema_version",
        "producer",
        "inputs",
        "execution",
        "parameters",
        "artifacts",
        "summary",
    ]


@pytest.mark.parametrize("version", ["", " ", None, 123])
def test_invalid_producer_version(version):
    with pytest.raises(ValueError, match="producer_version"):
        contract.build_taxonomy_spec(version)


@pytest.mark.parametrize(
    ("extra", "message"),
    [
        (
            (
                "different-role",
                "taxonomy/vcontact3/vOTU_assignments.csv",
                "json",
                (),
            ),
            "duplicate taxonomy artifact path",
        ),
        (
            ("votu-assignments", "taxonomy/other.csv", "core.tabular", ()),
            "duplicate taxonomy artifact identity",
        ),
    ],
)
def test_duplicate_inventory_entries_are_rejected(monkeypatch, extra, message):
    monkeypatch.setattr(
        contract,
        "TAXONOMY_ARTIFACTS",
        (*contract.TAXONOMY_ARTIFACTS, extra),
    )

    with pytest.raises(ValueError, match=message):
        contract.taxonomy_artifact_paths()
