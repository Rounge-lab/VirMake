from virmake.workflow.scripts.assembly_spec import (
    SUMMARY_TABLES,
    assembly_artifact_paths,
    build_assembly_spec,
)


def test_enabled_contract():
    spec = build_assembly_spec(["VC1", "VC2"], "1.0", True)
    artifacts = spec["artifacts"]

    assert len(SUMMARY_TABLES) == 17
    assert len(artifacts) == 19
    assert [a["file"] for a in artifacts] == assembly_artifact_paths(True)
    assert len({a["id"] for a in artifacts}) == 19
    assert len({a["type"] for a in artifacts}) == 19

    report = artifacts[1]
    assert report["id"] == "metaquast-report"
    assert report["type"] == "virmake.assembly.metaquast-report"
    assert report["format"] == "bio.quast_report"
    assert report["criteria"] == {
        "required_metrics": ["# contigs", "Total length"],
    }

    # Explicit expectations protect the supported metric identities and
    # their stable positions in the retained artifact contract.
    supported = {
        "Genome_fraction.tsv": (2, "genome_fraction"),
        "NGA50.tsv": (7, "nga50"),
        "num_misassemblies.tsv": (10, "misassemblies"),
        "num_mismatches_per_100_kbp.tsv": (11, "mismatches_per_100_kbp"),
    }

    for index, (filename, artifact) in enumerate(
        zip(SUMMARY_TABLES, artifacts[2:], strict=True),
        start=1,
    ):
        identity = f"metaquast-summary-{index:02d}"
        assert artifact["id"] == identity
        assert artifact["type"] == f"virmake.assembly.{identity}"

        if filename in supported:
            expected_index, metric = supported[filename]
            assert index == expected_index
            assert artifact["format"] == "bio.quast_summary"
            assert artifact["criteria"] == {"metric": metric}
        else:
            assert artifact["format"] == "core.tabular"
            assert artifact["criteria"] == {
                "sep": "\t",
                "header": True,
                "columns": ["VC1", "VC2"],
                "min_rows": 1,
            }

    assert all(a["module_id"] == "assembly" for a in artifacts)
    assert all(a["schema_version"] == "1.0" for a in artifacts)


def test_disabled_contract():
    spec = build_assembly_spec(["external"], "1.0", False)

    assert len(spec["artifacts"]) == 1
    assert spec["artifacts"][0]["format"] == "json"
    assert assembly_artifact_paths(False) == ["assembly/provenance.json"]
