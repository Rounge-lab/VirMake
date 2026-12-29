"""Inventory-backed retained FUNCTION contract and coda declarations."""

import hashlib
from pathlib import Path, PurePosixPath

from .identification_provenance import read_document, validate_tool


COLLECTIONS = {
    "annotate": "DRAMv/annotations",
    "distill": "DRAMv/distilled",
}
INVENTORIES = {
    "annotate": "function/annotations_inventory.json",
    "distill": "function/distilled_inventory.json",
}
PROVENANCE_PATH = "function/provenance.json"

REQUIRED_FILES = {
    "annotate": {"annotations.tsv", "genes.faa", "genes.gff"},
    "distill": {"amg_summary.tsv", "vMAG_stats.tsv", "product.html"},
}

REPORT_COLUMNS = {
    "DRAMv/distilled/vMAG_stats.tsv": [
        "Gene count",
        "Strand switches",
        "potential AMG count",
        "Transposase present",
        "Possible Non-Viral Contig",
    ],
}


def relative_filename(value):
    if not isinstance(value, str) or not value:
        raise ValueError("invalid FUNCTION inventory filename")
    path = PurePosixPath(value)
    if (
        path.is_absolute()
        or ".." in path.parts
        or "\\" in value
        or path.as_posix() != value
        or value == "."
        or path.name == ".snakemake_timestamp"
    ):
        raise ValueError(f"unsafe FUNCTION inventory filename: {value!r}")
    return value


def require_regular(path):
    for ancestor in path.parents:
        if ancestor.is_symlink():
            raise ValueError(f"directory symlink is unsupported: {ancestor}")
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"missing regular FUNCTION artifact: {path}")


def read_function_inventory(output_dir, operation):
    output_dir = Path(output_dir)
    inventory_path = output_dir / INVENTORIES[operation]
    require_regular(inventory_path)
    document = read_document(inventory_path)

    if (
        document.get("schema_version") != "1.0"
        or document.get("operation") != operation
        or document.get("collection")
        != str((output_dir / COLLECTIONS[operation]).absolute())
    ):
        raise ValueError(f"{inventory_path}: invalid inventory identity")

    execution = document.get("execution")
    if not isinstance(execution, dict):
        raise ValueError(f"{inventory_path}: missing execution evidence")
    if (
        execution.get("status") != "completed"
        or type(execution.get("returncode")) is not int
        or execution["returncode"] != 0
    ):
        raise ValueError(f"{inventory_path}: unsuccessful execution")

    validate_tool(execution.get("tool"), "dram", str(inventory_path))
    command = execution.get("command")
    if (
        not isinstance(command, list)
        or len(command) < 2
        or command[:2] != ["DRAM-v.py", operation]
        or any(not isinstance(value, str) or not value for value in command)
    ):
        raise ValueError(f"{inventory_path}: invalid command evidence")

    files = document.get("files")
    if not isinstance(files, list) or not files:
        raise ValueError(f"{inventory_path}: missing file inventory")

    names = []
    for record in files:
        if not isinstance(record, dict):
            raise ValueError(f"{inventory_path}: invalid file record")
        name = relative_filename(record.get("path"))
        size = record.get("size_bytes")
        if type(size) is not int or size < 0:
            raise ValueError(f"{inventory_path}: invalid file size")
        names.append(name)

    if len(names) != len(set(names)):
        raise ValueError(f"{inventory_path}: duplicate file inventory")
    if not REQUIRED_FILES[operation].issubset(names):
        raise ValueError(f"{inventory_path}: missing required scientific output")
    if operation == "annotate" and not any(
        PurePosixPath(name).parts[0] == "genbank"
        and PurePosixPath(name).suffix == ".gbk"
        for name in names
    ):
        raise ValueError(f"{inventory_path}: missing GenBank output")

    return document


def function_artifacts(output_dir):
    artifacts = []
    for operation, root in COLLECTIONS.items():
        inventory = read_function_inventory(output_dir, operation)
        for record in inventory["files"]:
            path = root + "/" + record["path"]
            artifacts.append({
                "path": path,
                "kind": (
                    "tabular"
                    if PurePosixPath(path).suffix == ".tsv"
                    else "opaque"
                ),
            })
        artifacts.append({
            "path": INVENTORIES[operation],
            "kind": "inventory",
        })
    artifacts.append({"path": PROVENANCE_PATH, "kind": "provenance"})
    return artifacts


def build_function_spec(artifacts, producer_version):
    if not isinstance(producer_version, str) or not producer_version.strip():
        raise ValueError("producer_version must be non-blank")
    paths = [artifact["path"] for artifact in artifacts]
    if not paths or len(paths) != len(set(paths)):
        raise ValueError("missing or duplicate FUNCTION artifact paths")

    declarations = []
    for artifact in artifacts:
        kind = artifact["kind"]
        if kind == "opaque":
            artifact_format = "bytes"
            criteria = None
        elif kind == "tabular":
            artifact_format = "core.tabular"
            criteria = {"sep": "\t", "header": True, "min_rows": 0}
        if kind == "tabular" and path in REPORT_COLUMNS:
            criteria["columns"] = REPORT_COLUMNS[path]
        elif kind == "inventory":
            artifact_format = "json"
            criteria = {
                "keys": [
                    "schema_version", "operation", "collection",
                    "files", "tables", "execution", "publication",
                ],
            }
        elif kind == "provenance":
            artifact_format = "json"
            criteria = {
                "keys": [
                    "schema_version", "producer", "inputs",
                    "parameters", "executions", "artifacts",
                    "summary", "scope",
                ],
            }
        else:
            raise ValueError(f"unsupported FUNCTION artifact kind: {kind}")

        identity = (
            "function-provenance"
            if kind == "provenance"
            else "function-" + hashlib.sha256(path.encode("utf-8")).hexdigest()
        )
        declarations.append({
            "file": path,
            "id": identity,
            "type": (
                "virmake.function.provenance"
                if kind == "provenance"
                else "virmake.function." + identity
            ),
            "format": artifact_format,
            "module_id": "function",
            "schema_version": "1.0",
            "criteria": criteria,
        })

    return {
        "producer": {"name": "virmake", "version": producer_version.strip()},
        "artifacts": declarations,
    }
