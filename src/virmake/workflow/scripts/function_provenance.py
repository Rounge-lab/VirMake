"""Consolidate declared DRAM producer and database evidence."""

from pathlib import Path

from .assembly_provenance import write_json
from .cohort_state import read_cohort_state
from .function_spec import (
    COLLECTIONS,
    COHORT_PATH,
    INVENTORIES,
    PREPARATION_PATH,
    function_artifacts,
    read_function_inventory,
)
from .identification_provenance import read_document, validate_tool


def require_path_identity(recorded, expected, context):
    if (
        not isinstance(recorded, str)
        or not recorded
        or Path(recorded).resolve() != Path(expected).resolve()
    ):
        raise ValueError(f"{context}: path identity mismatch")


def validate_function_chain(
    output_dir,
    inventories,
    viral_sequences,
    viral_annotations,
):
    output_dir = Path(output_dir)
    preparation_path = output_dir / PREPARATION_PATH
    cohort_path = output_dir / COHORT_PATH

    preparation = read_document(preparation_path)
    cohort = read_cohort_state(cohort_path)

    if (
        preparation.get("schema_version") != "1.0"
        or preparation.get("operation") != "prepare"
    ):
        raise ValueError("invalid preparation evidence identity")

    inputs = preparation.get("inputs")
    outputs = preparation.get("outputs")
    execution = preparation.get("execution")
    if not all(
        isinstance(value, dict)
        for value in (inputs, outputs, execution)
    ):
        raise ValueError("incomplete preparation evidence")

    require_path_identity(
        inputs.get("cohort_state"),
        cohort_path,
        "preparation cohort",
    )
    require_path_identity(
        inputs.get("genomes"),
        cohort["inputs"]["genomes"],
        "preparation reference",
    )

    if (
        type(inputs.get("genome_count")) is not int
        or inputs["genome_count"] != cohort["genome_count"]
    ):
        raise ValueError("preparation genome count mismatch")

    require_path_identity(
        outputs.get("dram_fasta"),
        viral_sequences,
        "prepared DRAM FASTA",
    )
    require_path_identity(
        outputs.get("viral_annotations"),
        viral_annotations,
        "prepared viral annotations",
    )

    expected_status = (
        "skipped_empty" if cohort["state"] == "empty" else "completed"
    )
    if execution.get("status") != expected_status:
        raise ValueError("preparation status disagrees with Galah cohort")

    if expected_status == "skipped_empty":
        if (
            execution.get("reason") != "empty_votu_reference"
            or execution.get("command") is not None
            or execution.get("returncode") is not None
            or execution.get("tool") is not None
        ):
            raise ValueError("invalid skipped preparation evidence")
    else:
        if (
            type(execution.get("returncode")) is not int
            or execution["returncode"] != 0
        ):
            raise ValueError("preparation did not succeed")

        validate_tool(
            execution.get("tool"),
            "virsorter2",
            str(preparation_path),
        )

        command = execution.get("command")
        if (
            not isinstance(command, list)
            or len(command) < 2
            or command[:2] != ["virsorter", "run"]
            or any(
                not isinstance(value, str) or not value
                for value in command
            )
        ):
            raise ValueError("invalid preparation command evidence")

    upstream_paths = {
        "annotate": preparation_path,
        "distill": output_dir / INVENTORIES["annotate"],
    }

    for operation, inventory in inventories.items():
        run = inventory["execution"]
        if run.get("status") != expected_status:
            raise ValueError(
                f"{operation}: execution status disagrees with cohort"
            )

        upstream = run.get("upstream")
        if not isinstance(upstream, dict):
            raise ValueError(f"{operation}: missing upstream evidence")

        require_path_identity(
            upstream.get("record"),
            upstream_paths[operation],
            f"{operation} upstream",
        )
        if upstream.get("status") != expected_status:
            raise ValueError(
                f"{operation}: upstream execution status mismatch"
            )

    return {
        "cohort": {
            "record": str(cohort_path),
            "assessment": cohort,
        },
        "preparation": {
            "record": str(preparation_path),
            "assessment": preparation,
        },
    }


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

    chain = validate_function_chain(
        output_dir,
        inventories,
        viral_sequences,
        viral_annotations,
    )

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
            "cohort": chain["cohort"],
            "preparation": chain["preparation"],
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
            "execution_statuses": {
                operation: inventory["execution"]["status"]
                for operation, inventory in inventories.items()
            },
            "dram_versions": sorted({
                inventory["execution"]["tool"]["version"]
                for inventory in inventories.values()
                if inventory["execution"]["status"] == "completed"
            }),
        },
        "scope": {
            "limitations": [
                "Inventories describe producer claims; workflow-coda "
                "verifies retained artifacts and records their checksums.",
                "Opaque scientific files use bytes verification, "
                "not scientific-format validation.",
                "Database assessment preserves permissive mismatch evidence.",
                "Native logs are operational evidence outside the "
                "scientific artifact manifest.",
                "Skipped execution requires explicit upstream empty-cohort "
                "evidence; header-only results alone do not establish a skip.",
                "Zero-AMG header-only distillation results are supported.",
                "KEGG database selection is unchanged; native warnings "
                "remain in the retained operational logs.",
            ],
        },
    }
    write_json(destination, document)
