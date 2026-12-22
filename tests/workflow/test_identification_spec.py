"""IDENTIFICATION inventory and family declarations, without external tools."""

import pytest

from virmake.workflow.scripts.identification_spec import (
    Artifact,
    build_identification_spec,
    identification_artifact_paths,
    identification_artifacts,
)


def _genomad(sample_ids=("VC1", "VC2"), *, summary_files=None):
    if summary_files is None:
        summary_files = {
            sample_id: [
                "plasmid_genes.tsv",
                "plasmid_summary.tsv",
                "virus_genes.tsv",
                "virus_summary.tsv",
            ]
            for sample_id in sample_ids
        }

    return identification_artifacts(
        sample_ids,
        "genomad",
        genomad_summary_files=summary_files,
    )


def _families(spec):
    return [artifact for artifact in spec["artifacts"] if "for_each" in artifact]


def test_genomad_family_contract():
    spec = build_identification_spec(_genomad(), "1.2.3")
    families = _families(spec)

    assert spec["producer"] == {
        "name": "virmake",
        "version": "1.2.3",
    }
    assert [artifact["file"] for artifact in families] == [
        "identification/checkv/{sample}_quality_summary.tsv",
        "identification/predictions/{sample}/gathered_quality_tables.tsv",
        ("identification/predictions/{sample}/representative_virus_predictions.tsv"),
        "identification/genomad/{sample}/summary/plasmid_genes.tsv",
        "identification/genomad/{sample}/summary/plasmid_summary.tsv",
        "identification/genomad/{sample}/summary/virus_genes.tsv",
        "identification/genomad/{sample}/summary/virus_summary.tsv",
    ]
    assert [artifact["id"] for artifact in families] == [
        "checkv-quality-{sample}",
        "identification-prediction-quality-{sample}",
        "identification-prediction-selection-{sample}",
        "genomad-plasmid-genes-{sample}",
        "genomad-plasmid-summary-{sample}",
        "genomad-virus-genes-{sample}",
        "genomad-virus-summary-{sample}",
    ]
    assert [artifact["type"] for artifact in families] == [
        "virmake.identification.checkv-quality-{sample}",
        "virmake.identification.prediction-quality-{sample}",
        "virmake.identification.prediction-selection-{sample}",
        "virmake.identification.genomad-plasmid-genes-{sample}",
        "virmake.identification.genomad-plasmid-summary-{sample}",
        "virmake.identification.genomad-virus-genes-{sample}",
        "virmake.identification.genomad-virus-summary-{sample}",
    ]
    assert all(
        artifact["for_each"]
        == {
            "dimension": "sample",
            "values": ["VC1", "VC2"],
        }
        for artifact in families
    )
    assert all(artifact["sanitize"] is True for artifact in families)
    assert all(artifact["module_id"] == "identification" for artifact in families)
    assert all(artifact["schema_version"] == "1.0" for artifact in families)

    assert families[0]["format"] == "bio.checkv_quality_summary"
    assert "criteria" not in families[0]
    assert all(artifact["format"] == "core.tabular" for artifact in families[1:])


def test_prediction_table_criteria():
    families = _families(build_identification_spec(_genomad(), "1.0"))

    assert families[1]["criteria"] == {
        "sep": "\t",
        "header": True,
        "min_rows": 0,
        "columns": [
            "virus_id",
            "vir_id_name",
            "contig_id",
            "vir_id_tool",
            "length",
            "start",
            "end",
            "checkv_quality",
            "completeness",
        ],
    }
    assert families[2]["criteria"] == {
        "sep": "\t",
        "header": True,
        "min_rows": 0,
        "columns": [
            "virus_id",
            "representative",
            "predicted_virus",
            "representative_prediction_tool",
            "prediction_tool",
        ],
    }
    assert all(
        artifact["criteria"]
        == {
            "sep": "\t",
            "header": True,
            "min_rows": 0,
        }
        for artifact in families[3:]
    )


def test_family_membership_preserves_sample_order():
    families = _families(build_identification_spec(_genomad(("B", "A", "C")), "1.0"))

    assert all(
        artifact["for_each"]["values"] == ["B", "A", "C"] for artifact in families
    )


def test_case_distinct_samples_are_preserved_for_coda():
    artifacts = identification_artifacts(["A", "a"], "virsorter2")
    families = _families(build_identification_spec(artifacts, "1.0"))

    assert all(
        artifact["for_each"]
        == {
            "dimension": "sample",
            "values": ["A", "a"],
        }
        for artifact in families
    )
    assert all(artifact["sanitize"] is True for artifact in families)

    paths = identification_artifact_paths(["A", "a"], "virsorter2")
    assert "identification/viral_contigs/A.fasta" in paths
    assert "identification/viral_contigs/a.fasta" in paths


def test_optional_genomad_files_declare_only_retaining_samples():
    artifacts = _genomad(
        ("B", "A", "C"),
        summary_files={
            "B": ["virus_summary.tsv", "plasmid_summary.tsv"],
            "A": ["virus_summary.tsv"],
            "C": ["virus_summary.tsv", "plasmid_summary.tsv"],
        },
    )
    families = {
        artifact["id"]: artifact
        for artifact in _families(build_identification_spec(artifacts, "1.0"))
    }

    assert families["genomad-plasmid-summary-{sample}"]["for_each"] == {
        "dimension": "sample",
        "values": ["B", "C"],
    }
    assert families["genomad-virus-summary-{sample}"]["for_each"] == {
        "dimension": "sample",
        "values": ["B", "A", "C"],
    }


def test_nested_genomad_table_has_readable_family():
    artifacts = _genomad(
        ("A",),
        summary_files={
            "A": ["virus_summary.tsv", "nested/virus_genes.tsv"],
        },
    )
    families = {
        artifact["id"]: artifact
        for artifact in _families(build_identification_spec(artifacts, "1.0"))
    }

    artifact = families["genomad-nested-virus-genes-{sample}"]
    assert artifact["file"] == (
        "identification/genomad/{sample}/summary/nested/virus_genes.tsv"
    )
    assert artifact["type"] == (
        "virmake.identification.genomad-nested-virus-genes-{sample}"
    )


def test_virsorter2_family_contract():
    artifacts = identification_artifacts(["B", "A"], "virsorter2")
    families = _families(build_identification_spec(artifacts, "1.0"))

    assert len(families) == 4
    assert families[-1] == {
        "for_each": {
            "dimension": "sample",
            "values": ["B", "A"],
        },
        "sanitize": True,
        "file": "identification/virsorter2/{sample}-final-viral-score.tsv",
        "id": "virsorter2-scores-{sample}",
        "type": "virmake.identification.virsorter2-scores-{sample}",
        "format": "core.tabular",
        "module_id": "identification",
        "schema_version": "1.0",
        "criteria": {
            "sep": "\t",
            "header": True,
            "min_rows": 0,
        },
    }
    assert not any("genomad" in artifact["file"] for artifact in families)


@pytest.mark.parametrize("identifier", ["genomad", "virsorter2"])
def test_cohort_declarations(identifier):
    inventory = (
        _genomad()
        if identifier == "genomad"
        else identification_artifacts(["VC1", "VC2"], identifier)
    )
    spec = build_identification_spec(inventory, "1.0")
    singletons = [
        artifact for artifact in spec["artifacts"] if "for_each" not in artifact
    ]

    assert [artifact["id"] for artifact in singletons] == [
        "galah-clusters",
        "galah-votu-id-mapping",
        "galah-cohort-prediction-quality",
        "galah-dereplication-summary",
        "identification-provenance",
    ]
    assert [artifact["type"] for artifact in singletons] == [
        "virmake.dereplication.galah.clusters",
        "virmake.dereplication.galah.votu-id-mapping",
        "virmake.dereplication.galah.cohort-prediction-quality",
        "virmake.dereplication.galah.dereplication-summary",
        "virmake.identification.provenance",
    ]
    assert all(artifact["module_id"] == "dereplication" for artifact in singletons[:-1])
    assert singletons[-1] == {
        "file": "identification/provenance.json",
        "id": "identification-provenance",
        "type": "virmake.identification.provenance",
        "format": "json",
        "module_id": "identification",
        "schema_version": "1.0",
        "criteria": {
            "keys": [
                "schema_version",
                "producer",
                "inputs",
                "parameters",
                "artifacts",
                "summary",
            ],
        },
    }
    assert spec["artifacts"][-1] == singletons[-1]
    assert all(artifact["schema_version"] == "1.0" for artifact in singletons)


def test_opaque_files_and_fastas_remain_dependencies():
    summary_files = {
        "A": [
            "virus_summary.tsv",
            "plasmid.fna",
            "virus_proteins.faa",
            "summary.json",
        ],
    }
    inventory = _genomad(("A",), summary_files=summary_files)
    spec = build_identification_spec(inventory, "1.0")
    paths = identification_artifact_paths(
        ["A"],
        "genomad",
        genomad_summary_files=summary_files,
    )

    assert paths == [artifact.path for artifact in inventory]
    assert {
        "identification/viral_contigs/A.fasta",
        "identification/predicted_viruses/A.fasta",
        "identification/genomad/A/summary/plasmid.fna",
        "identification/genomad/A/summary/virus_proteins.faa",
        "identification/genomad/A/summary/summary.json",
        "identification/galah/vOTUs.fasta",
    } <= set(paths)

    declared_files = [artifact["file"] for artifact in spec["artifacts"]]
    assert not any(path.endswith((".fasta", ".fna", ".faa")) for path in declared_files)
    assert "identification/genomad/{sample}/summary/summary.json" not in declared_files


def test_blank_producer_version_is_rejected():
    with pytest.raises(ValueError, match="producer_version"):
        build_identification_spec(_genomad(), " ")


@pytest.mark.parametrize("sample_ids", [[], ["A", "A"]])
def test_invalid_sample_membership_is_rejected(sample_ids):
    with pytest.raises(ValueError):
        identification_artifacts(sample_ids, "virsorter2")


@pytest.mark.parametrize("sample_id", ["", ".", "..", "A/B", "A\\B", "A\nB"])
def test_invalid_sample_ids_are_rejected(sample_id):
    with pytest.raises(ValueError, match="invalid sample_id"):
        identification_artifacts([sample_id], "virsorter2")


@pytest.mark.parametrize(
    "files",
    [
        [],
        ["plasmid_summary.tsv"],
        ["virus_summary.tsv", "virus_summary.tsv"],
        ["virus_summary.tsv", "../outside.tsv"],
        ["virus_summary.tsv", "/outside.tsv"],
        ["virus_summary.tsv", "nested\\table.tsv"],
        ["virus_summary.tsv", "virus.fna"],
        ["virus_summary.tsv", ".snakemake_timestamp"],
    ],
)
def test_invalid_genomad_summary_inventory_is_rejected(files):
    with pytest.raises(ValueError):
        _genomad(("A",), summary_files={"A": files})


def test_genomad_inventory_requires_matching_samples():
    with pytest.raises(ValueError, match="sample mismatch"):
        _genomad(("A",), summary_files={"B": ["virus_summary.tsv"]})


def test_genomad_requires_explicit_inventory():
    with pytest.raises(ValueError, match="explicit summary inventory"):
        identification_artifacts(["A"], "genomad")


def test_virsorter2_rejects_genomad_inventory():
    with pytest.raises(ValueError, match="supplied for VirSorter2"):
        identification_artifacts(
            ["A"],
            "virsorter2",
            genomad_summary_files={"A": ["virus_summary.tsv"]},
        )


def test_duplicate_retained_paths_are_rejected():
    artifacts = [
        Artifact("first", "identification/shared.tsv", "tabular", "A"),
        Artifact("second", "identification/shared.tsv", "tabular", "A"),
    ]

    with pytest.raises(ValueError, match="duplicate retained artifact path"):
        build_identification_spec(artifacts, "1.0")


def test_duplicate_retained_identities_are_rejected():
    artifacts = [
        Artifact("prediction-quality", "identification/first.tsv", "tabular", "A"),
        Artifact("prediction-quality", "identification/second.tsv", "tabular", "A"),
    ]

    with pytest.raises(ValueError, match="duplicate retained artifact identity"):
        build_identification_spec(artifacts, "1.0")


def test_genomad_family_name_collisions_are_rejected():
    artifacts = _genomad(
        ("A",),
        summary_files={
            "A": [
                "virus_summary.tsv",
                "nested/virus_genes.tsv",
                "nested-virus_genes.tsv",
            ],
        },
    )

    with pytest.raises(ValueError, match="family name collision"):
        build_identification_spec(artifacts, "1.0")


def test_inconsistent_family_contract_is_rejected():
    artifacts = [
        Artifact(
            "prediction-quality",
            "identification/predictions/A/gathered_quality_tables.tsv",
            "tabular",
            "A",
            ("virus_id",),
        ),
        Artifact(
            "prediction-quality",
            "identification/predictions/B/gathered_quality_tables.tsv",
            "tabular",
            "B",
            ("virus_id", "length"),
        ),
    ]

    with pytest.raises(ValueError, match="inconsistent verification contract"):
        build_identification_spec(artifacts, "1.0")


def test_inventory_template_mismatch_is_rejected():
    artifacts = [
        Artifact(
            "prediction-quality",
            "identification/unexpected.tsv",
            "tabular",
            "A",
        ),
    ]

    with pytest.raises(ValueError, match="inventory/template mismatch"):
        build_identification_spec(artifacts, "1.0")
