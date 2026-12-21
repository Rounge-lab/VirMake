"""Build IDENTIFICATION provenance from declared producer evidence.

No directory discovery, inferred tool versions, or inferred execution skips.
"""

import json
from dataclasses import asdict
from pathlib import Path

from .assembly_provenance import write_json
from .identification_spec import identification_artifacts


def read_document(path):
    path = Path(path)
    document = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(document, dict):
        raise ValueError(f"{path}: expected a JSON object")
    return document


def validate_tool(document, expected_name, context):
    if not isinstance(document, dict):
        raise ValueError(f"{context}: missing tool record")
    if document.get("name") != expected_name:
        raise ValueError(f"{context}: unexpected tool name")
    for key in ("version", "version_output"):
        value = document.get(key)
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"{context}: missing or invalid {key}")
    return document


def validate_status(document, context):
    status = document.get("status")
    if status not in {"completed", "skipped_empty"}:
        raise ValueError(f"{context}: invalid execution status")
    return status


def count(value, context):
    if type(value) is not int or value < 0:
        raise ValueError(f"{context}: expected a non-negative integer")
    return value


def build_identification_provenance(
    *,
    sample_ids,
    identifier,
    producer_version,
    output_dir,
    identifier_records,
    checkv_records,
    galah_summary,
    database_checks,
    upstream_manifests,
    parameters,
    genomad_inventories=None,
):
    """Build provenance using explicitly supplied record paths.

    Sample record arguments are mappings from sample ID to producer output.
    Database and upstream arguments map semantic names to declared paths.
    """
    output_dir = Path(output_dir)
    sample_ids = tuple(sample_ids)

    if not isinstance(producer_version, str) or not producer_version.strip():
        raise ValueError("producer_version must be non-blank")
    if set(identifier_records) != set(sample_ids):
        raise ValueError("identifier record sample mismatch")
    if set(checkv_records) != set(sample_ids):
        raise ValueError("CheckV record sample mismatch")
    if not isinstance(parameters, dict):
        raise ValueError("parameters must be a dictionary")

    summary_files = None
    inventories = {}

    if identifier == "genomad":
        if (
            genomad_inventories is None
            or set(genomad_inventories) != set(sample_ids)
        ):
            raise ValueError("geNomad inventory sample mismatch")
        summary_files = {}
        for sample_id in sample_ids:
            path = genomad_inventories[sample_id]
            document = read_document(path)
            if document.get("schema_version") != "1.0":
                raise ValueError(f"{path}: unsupported inventory schema")
            files = document.get("summary_files")
            if not isinstance(files, list):
                raise ValueError(f"{path}: invalid summary_files")
            summary_files[sample_id] = files
            inventories[sample_id] = {
                "record": str(path),
                "publication": document,
            }
    elif genomad_inventories is not None:
        raise ValueError("geNomad inventories supplied for another identifier")

    # This validates identifier, sample IDs, filenames, and artifact identities.
    artifacts = identification_artifacts(
        sample_ids,
        identifier,
        genomad_summary_files=summary_files,
    )

    # Provenance belongs to the final inventory, but cannot consume itself.
    for artifact in artifacts:
        if artifact.role == "provenance":
            continue
        path = output_dir / artifact.path
        if not path.is_file():
            raise ValueError(f"missing retained artifact: {path}")

    samples = []
    for sample_id in sample_ids:
        identifier_path = identifier_records[sample_id]
        identifier_tool = validate_tool(
            read_document(identifier_path),
            identifier,
            str(identifier_path),
        )

        checkv_path = checkv_records[sample_id]
        checkv_document = read_document(checkv_path)
        if checkv_document.get("schema_version") != "1.0":
            raise ValueError(f"{checkv_path}: unsupported execution schema")
        checkv_status = validate_status(checkv_document, str(checkv_path))
        checkv_tool = validate_tool(
            checkv_document.get("tool"),
            "checkv",
            str(checkv_path),
        )

        sample = {
            "sample_id": sample_id,
            "identifier": {
                "status": "completed",
                "tool": identifier_tool,
            },
            "checkv": {
                "status": checkv_status,
                "tool": checkv_tool,
            },
        }
        if identifier == "genomad":
            sample["genomad_publication"] = inventories[sample_id]
        samples.append(sample)

    galah = read_document(galah_summary)
    galah_status = validate_status(galah, str(galah_summary))
    validate_tool(galah.get("tool"), "galah", str(galah_summary))
    input_count = count(
        galah.get("input_sequence_count"),
        "Galah input_sequence_count",
    )
    votu_count = count(galah.get("votu_count"), "Galah votu_count")

    if votu_count > input_count:
        raise ValueError("Galah vOTU count exceeds input sequence count")
    if galah_status == "skipped_empty":
        if input_count != 0 or votu_count != 0:
            raise ValueError("Galah skipped_empty record has nonzero counts")
    elif input_count == 0 or votu_count == 0:
        raise ValueError("Galah completed record has zero input or vOTU count")

    expected_databases = {identifier, "checkv"}
    if set(database_checks) != expected_databases:
        raise ValueError("identification database-check set mismatch")

    databases = {}
    for name, path in database_checks.items():
        document = read_document(path)
        if document.get("database") != name:
            raise ValueError(f"{path}: unexpected database identity")
        if document.get("integrity_check", {}).get("status") != "passed":
            raise ValueError(f"{path}: database integrity check did not pass")
        databases[name] = {
            "record": str(path),
            # Preserve permissive mismatch/unknown assessments as evidence.
            "assessment": document,
        }

    if "assembly" not in upstream_manifests:
        raise ValueError("assembly manifest reference is required")
    if set(upstream_manifests) - {"assembly", "qc"}:
        raise ValueError("unexpected upstream manifest name")
    for path in upstream_manifests.values():
        read_document(path)

    return {
        "schema_version": "1.0",
        "producer": {
            "name": "virmake",
            "version": producer_version.strip(),
        },
        "inputs": {
            "sample_ids": list(sample_ids),
            "upstream_manifests": {
                name: str(path)
                for name, path in upstream_manifests.items()
            },
            "database_checks": databases,
        },
        "parameters": parameters,
        "samples": samples,
        "dereplication": galah,
        "artifacts": [asdict(artifact) for artifact in artifacts],
        "summary": {
            "sample_count": len(sample_ids),
            "identifier": identifier,
            "checkv_completed_count": sum(
                sample["checkv"]["status"] == "completed"
                for sample in samples
            ),
            "checkv_skipped_empty_count": sum(
                sample["checkv"]["status"] == "skipped_empty"
                for sample in samples
            ),
            "selected_sequence_count": input_count,
            "votu_count": votu_count,
            "dereplication_status": galah_status,
        },
    }


def write_identification_provenance(destination, **kwargs):
    write_json(
        destination,
        build_identification_provenance(**kwargs),
    )
