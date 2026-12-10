from virmake.workflow.scripts.assembly_spec import (
    SUMMARY_TABLES,
    assembly_artifact_paths,
    build_assembly_spec,
)


def test_enabled_contract():
    spec = build_assembly_spec(["VC1", "VC2"], "1.0", True)

    assert len(SUMMARY_TABLES) == 17
    assert len(spec["artifacts"]) == 19
    assert [a["file"] for a in spec["artifacts"]] == (assembly_artifact_paths(True))
    assert len({a["id"] for a in spec["artifacts"]}) == 19
    assert len({a["type"] for a in spec["artifacts"]}) == 19

    for artifact in spec["artifacts"][1:]:
        assert artifact["format"] == "core.tabular"
        assert artifact["criteria"]["columns"] == ["VC1", "VC2"]
        assert artifact["criteria"]["min_rows"] == 1


def test_disabled_contract():
    spec = build_assembly_spec(["external"], "1.0", False)

    assert len(spec["artifacts"]) == 1
    assert spec["artifacts"][0]["format"] == "json"
    assert assembly_artifact_paths(False) == ["assembly/provenance.json"]
