"""Consolidate STATS declarations and retained table evidence."""

import csv
from pathlib import Path

from .assembly_provenance import write_json
from .stats_spec import STATS_TABLES, stats_artifact_paths
from .identification_provenance import read_document


def read_stats_execution(path, expected_producer, expected_output, summary):
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"missing regular STATS execution evidence: {path}")

    document = read_document(path)
    if (
        document.get("schema_version") != "1.0"
        or document.get("status") != "completed"
        or document.get("producer") != expected_producer
    ):
        raise ValueError(f"{path}: invalid STATS execution evidence")

    runtime = document.get("runtime")
    if not isinstance(runtime, dict):
        raise ValueError(f"{path}: missing observed runtime")
    for name in ("python", "pandas"):
        value = runtime.get(name)
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"{path}: missing observed {name} version")

    output = document.get("output")
    if (
        not isinstance(output, dict)
        or output.get("path") != str(Path(expected_output).absolute())
        or type(output.get("row_count")) is not int
        or output["row_count"] != summary["row_count"]
        or output.get("columns") != summary["columns"]
    ):
        raise ValueError(f"{path}: evidence/table mismatch")

    return {"record": str(path), "evidence": document}


def table_summary(path, key):
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"missing regular statistics artifact: {path}")

    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames
        if (
            not columns
            or any(not column for column in columns)
            or len(columns) != len(set(columns))
            or key not in columns
        ):
            raise ValueError(f"{path}: invalid statistics header")

        identities = []
        seen = set()
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{path}:{reader.line_num}: invalid row width")
            identity = row[key]
            if not identity or identity in seen:
                raise ValueError(
                    f"{path}:{reader.line_num}: empty or duplicate {key}"
                )
            seen.add(identity)
            identities.append(identity)

    return {
        "row_count": len(identities),
        "columns": columns,
        "identities": identities,
    }


def build_stats_provenance(
    *,
    producer_version,
    output_dir,
    sample_ids,
    mapping_sample_ids,
    inclusion,
    declared_inputs,
    execution_records,
):
    if not isinstance(producer_version, str) or not producer_version.strip():
        raise ValueError("producer_version must be non-blank")

    sample_ids = list(sample_ids)
    mapping_sample_ids = list(mapping_sample_ids)
    if not sample_ids or len(sample_ids) != len(set(sample_ids)):
        raise ValueError("STATS requires unique declared samples")
    if (
        len(mapping_sample_ids) != len(set(mapping_sample_ids))
        or not set(mapping_sample_ids).issubset(sample_ids)
    ):
        raise ValueError("invalid mapping participant declarations")

    if set(inclusion) != {"mapping", "metaquast", "dramv"}:
        raise ValueError("unexpected STATS inclusion settings")
    if any(type(value) is not bool for value in inclusion.values()):
        raise ValueError("STATS inclusion settings must be boolean")
    if not inclusion["mapping"] and mapping_sample_ids:
        raise ValueError("mapping participants supplied when mapping is disabled")

    inputs = {}
    for name, paths in declared_inputs.items():
        paths = list(paths)
        for path in paths:
            if not Path(path).is_file():
                raise ValueError(f"missing declared STATS input: {path}")
        inputs[name] = [str(path) for path in paths]

    output_dir = Path(output_dir)
    tables = {
        identity: table_summary(output_dir / path, key)
        for identity, path, key in STATS_TABLES
    }
    if set(tables["sample-stats"]["identities"]) != set(sample_ids):
        raise ValueError("sample statistics membership differs from declarations")

    if set(execution_records) != {"votu-stats", "sample-stats"}:
        raise ValueError("STATS execution record set mismatch")

    executions = {}
    for identity, relative, _ in STATS_TABLES:
        producer = (
            "get_vOTU_stats.py"
            if identity == "votu-stats"
            else "get_sample_stats.py"
        )
        executions[identity] = read_stats_execution(
            execution_records[identity],
            producer,
            output_dir / relative,
            tables[identity],
        )

    return {
        "schema_version": "1.0",
        "producer": {
            "name": "virmake",
            "version": producer_version.strip(),
        },
        "inputs": {
            "sample_ids": sample_ids,
            "mapping_sample_ids": mapping_sample_ids,
            "files": inputs,
        },
        "parameters": {
            "inclusion": dict(inclusion),
            "provirus": {
                "positive": (
                    "CheckV provirus == Yes OR "
                    "identification assignment == true"
                ),
                "missing_assignment": (
                    "no positive identification evidence"
                ),
                "unknown_nonempty_assignment": "error",
            },
        },
        "executions": executions,
        "artifacts": [
            {"path": path}
            for path in stats_artifact_paths()
        ],
        "summary": {
            "sample_count": len(sample_ids),
            "mapping_sample_count": len(mapping_sample_ids),
            "tables": tables,
        },
        "scope": {
            "limitations": [
                "Declared input paths and retained results are recorded; "
                "upstream manifests are not reverified.",
            ],
        },
    }


def write_stats_provenance(destination, **kwargs):
    write_json(destination, build_stats_provenance(**kwargs))
