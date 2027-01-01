"""Retained STATS paths and workflow-coda verification declarations.

Producer execution evidence is temporary and consolidated into provenance;
it is not part of the retained artifact contract.
"""

STATS_TABLES = (
    ("votu-stats", "statistics/vOTU_stats.tsv", "vOTU"),
    ("sample-stats", "statistics/sample_stats.tsv", "sample_id"),
)
PROVENANCE_PATH = "statistics/provenance.json"


def stats_artifact_paths():
    return [
        *(path for _, path, _ in STATS_TABLES),
        PROVENANCE_PATH,
    ]


def build_stats_spec(producer_version):
    if not isinstance(producer_version, str) or not producer_version.strip():
        raise ValueError("producer_version must be non-blank")

    artifacts = []
    for identity, path, key in STATS_TABLES:
        artifacts.append(
            {
                "file": path,
                "id": "stats-" + identity,
                "type": "virmake.stats." + identity,
                "format": "core.tabular",
                "module_id": "stats",
                "schema_version": "1.0",
                "criteria": {
                    "sep": "\t",
                    "header": True,
                    "columns": [key],
                    "min_rows": 0,
                },
            }
        )

    artifacts.append(
        {
            "file": PROVENANCE_PATH,
            "id": "stats-provenance",
            "type": "virmake.stats.provenance",
            "format": "json",
            "module_id": "stats",
            "schema_version": "1.0",
            "criteria": {
                "keys": [
                    "schema_version",
                    "producer",
                    "inputs",
                    "parameters",
                    "artifacts",
                    "summary",
                    "scope",
                    "executions",
                ],
            },
        }
    )
    return {
        "producer": {
            "name": "virmake",
            "version": producer_version.strip(),
        },
        "artifacts": artifacts,
    }
