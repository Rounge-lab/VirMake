"""Consolidate declared DRAM producer and database evidence."""

from pathlib import Path

from .assembly_provenance import write_json
from .function_spec import (
    COLLECTIONS,
    INVENTORIES,
    function_artifacts,
    read_function_inventory,
)
from .identification_provenance import read_document


def write_function_provenance(
    destination,
    *,
    output_dir,
    producer_version,
    database_check,
    dram_config,
    viral_sequences,
    viral_annotations,
    parameters,
):
    if not isinstance(producer_version, str) or not producer_version.strip():
        raise ValueError("producer_version must be non-blank")

    output_dir = Path(output_dir)
    inventories = {
        operation: read_function_inventory(output_dir, operation)
        for operation in COLLECTIONS
    }
    database = read_document(database_check)
    if (
        database.get("database") != "dram"
        or database.get("integrity_check", {}).get("status") != "passed"
    ):
        raise ValueError("DRAM database integrity check did not pass")

    for path in (dram_config, viral_sequences, viral_annotations):
        if not Path(path).is_file():
            raise ValueError(f"missing declared FUNCTION input: {path}")

    artifacts = function_artifacts(output_dir)
    document = {
        "schema_version": "1.0",
        "producer": {
            "name": "virmake",
            "version": producer_version.strip(),
        },
        "inputs": {
            "viral_sequences": str(viral_sequences),
            "viral_annotations": str(viral_annotations),
            "dram_config": str(dram_config),
            "database_check": {
                "record": str(database_check),
                "assessment": database,
            },
        },
        "parameters": dict(parameters),
        "executions": {
            operation: {
                "record": str(output_dir / INVENTORIES[operation]),
                "execution": inventory["execution"],
                "publication": inventory["publication"],
                "native_log": inventory["native_log"],
            }
            for operation, inventory in inventories.items()
        },
        "artifacts": artifacts,
        "summary": {
            "annotation_rows": inventories["annotate"]["tables"]["annotations.tsv"],
            "amg_summary_rows": inventories["distill"]["tables"]["amg_summary.tsv"],
            "viral_genome_rows": inventories["distill"]["tables"]["vMAG_stats.tsv"],
            "scientific_file_count": sum(
                len(inventory["files"])
                for inventory in inventories.values()
            ),
            "dram_versions": sorted({
                inventory["execution"]["tool"]["version"]
                for inventory in inventories.values()
            }),
        },
        "scope": {
            "limitations": [
                "Inventory checks validate declared filenames and sizes, "
                "not file hashes or complete scientific integrity.",
                "Opaque scientific files remain verification DAG dependencies.",
                "Database assessment preserves permissive mismatch evidence.",
                "Native logs are operational evidence outside the "
                "scientific artifact manifest.",
                "Empty FASTA and header-only annotation inputs are unsupported.",
                "Zero-AMG header-only distillation results are supported.",
                "KEGG database selection is unchanged; native warnings "
                "remain in the retained operational logs.",
            ],
        },
    }
    write_json(destination, document)
