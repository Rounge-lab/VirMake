"""Static retained TAXONOMY contract; paths relative to output root."""

ASSIGNMENT_COLUMNS = (
    "Genome",
    "realm_prediction",
    "kingdom_prediction",
    "phylum_prediction",
    "class_prediction",
    "order_prediction",
    "family_prediction",
    "subfamily_prediction",
    "genus_prediction",
)

# Publish scientific outputs under the owning stage; preserve native CSV
# serialization and stable semantic artifact identities.
TAXONOMY_ARTIFACTS = (
    (
        "final-assignments",
        "taxonomy/vcontact3/exports/final_assignments.csv",
        "core.tabular",
        ASSIGNMENT_COLUMNS,
    ),
    (
        "votu-assignments",
        "taxonomy/vcontact3/vOTU_assignments.csv",
        "core.tabular",
        ASSIGNMENT_COLUMNS,
    ),
    (
        "performance-metrics",
        "taxonomy/vcontact3/exports/performance_metrics.csv",
        "core.tabular",
        ("realm", "rank"),
    ),
    (
        "provenance",
        "taxonomy/provenance.json",
        "json",
        (),
    ),
)


def taxonomy_artifact_paths():
    paths = [artifact[1] for artifact in TAXONOMY_ARTIFACTS]
    identities = [artifact[0] for artifact in TAXONOMY_ARTIFACTS]
    if len(paths) != len(set(paths)):
        raise ValueError("duplicate taxonomy artifact path")
    if len(identities) != len(set(identities)):
        raise ValueError("duplicate taxonomy artifact identity")
    return paths


def build_taxonomy_spec(producer_version):
    if not isinstance(producer_version, str) or not producer_version.strip():
        raise ValueError("producer_version must be non-blank")

    taxonomy_artifact_paths()
    artifacts = []
    for role, path, artifact_format, columns in TAXONOMY_ARTIFACTS:
        criteria = (
            {
                "keys": [
                    "schema_version",
                    "producer",
                    "inputs",
                    "execution",
                    "parameters",
                    "artifacts",
                    "summary",
                ]
            }
            if artifact_format == "json"
            else {"sep": ",", "header": True, "min_rows": 0}
        )
        if columns:
            criteria["columns"] = list(columns)
        artifacts.append(
            {
                "file": path,
                "id": "taxonomy-" + role,
                "type": "virmake.taxonomy." + role,
                "format": artifact_format,
                "module_id": "taxonomy",
                "schema_version": "1.0",
                "criteria": criteria,
            }
        )
    return {
        "producer": {"name": "virmake", "version": producer_version},
        "artifacts": artifacts,
    }
