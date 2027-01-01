"""FUNCTION retained-artifact contract and workflow-coda declarations.

The FUNCTION producer records current retained artifacts in its consolidated
provenance document. Auxiliary scientific files remain retained dependencies
but are not individually content-verified.
"""

import re
from pathlib import Path, PurePosixPath

if __package__:
    from .identification_provenance import read_document
else:
    from identification_provenance import read_document


PROVENANCE_PATH = "function/provenance.json"

COLLECTIONS = {
    "annotate": "function/DRAMv/annotations",
    "genbank": "function/DRAMv/genbank",
    "distill": "function/DRAMv/distilled",
}

REPORTS = {
    "function/DRAMv/annotations/annotations.tsv": {
        "id": "function-annotations",
        "type": "virmake.function.annotations",
        "columns": [
            "fasta",
            "scaffold",
            "gene_position",
            "start_position",
            "end_position",
            "auxiliary_score",
            "amg_flags",
        ],
    },
    "function/DRAMv/distilled/amg_summary.tsv": {
        "id": "function-amg-summary",
        "type": "virmake.function.function-amg-summary",
        "columns": [
            "gene",
            "gene_id",
            "scaffold",
            "auxiliary_score",
            "amg_flags",
            "potential_amg",
        ],
    },
    "function/DRAMv/distilled/vMAG_stats.tsv": {
        "id": "function-vmag-stats",
        "type": "virmake.function.function-vmag-stats",
        "columns": [
            "Gene count",
            "Strand switches",
            "potential AMG count",
            "Transposase present",
            "Possible Non-Viral Contig",
        ],
    },
}

PROVENANCE_KEYS = [
    "schema_version",
    "producer",
    "inputs",
    "parameters",
    "executions",
    "artifacts",
    "summary",
    "scope",
]


def relative_filename(value):
    """Validate a canonical, output-relative artifact path."""
    if not isinstance(value, str) or not value:
        raise ValueError("invalid FUNCTION artifact filename")

    path = PurePosixPath(value)
    if (
        path.is_absolute()
        or ".." in path.parts
        or "\\" in value
        or path.as_posix() != value
        or value == "."
        or path.name == ".snakemake_timestamp"
    ):
        raise ValueError(f"unsafe FUNCTION artifact filename: {value!r}")

    return value


def require_regular(path):
    path = Path(path)
    for ancestor in path.parents:
        if ancestor.is_symlink():
            raise ValueError(
                f"directory symlink is unsupported: {ancestor}"
            )
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"missing regular FUNCTION artifact: {path}")


def validate_function_artifacts(artifacts):
    """Validate producer-written retained declarations without disk discovery."""
    if not isinstance(artifacts, list) or not artifacts:
        raise ValueError("missing FUNCTION artifact declarations")

    validated = []
    paths = set()
    votus = set()

    for artifact in artifacts:
        if not isinstance(artifact, dict):
            raise ValueError("invalid FUNCTION artifact declaration")

        path = relative_filename(artifact.get("path"))
        if path in paths:
            raise ValueError(f"duplicate FUNCTION artifact: {path}")
        paths.add(path)

        verified = artifact.get("content_verified")
        if type(verified) is not bool:
            raise ValueError(
                f"{path}: content_verified must be boolean"
            )

        record = dict(artifact)

        if path in REPORTS:
            if not verified or artifact.get("kind") != "tabular":
                raise ValueError(f"{path}: invalid report declaration")

        elif path == PROVENANCE_PATH:
            if not verified or artifact.get("kind") != "provenance":
                raise ValueError(f"{path}: invalid provenance declaration")

        elif PurePosixPath(path).parent.as_posix() == COLLECTIONS["genbank"]:
            votu = artifact.get("votu")
            if (
                not isinstance(votu, str)
                or re.fullmatch(r"[A-Za-z0-9_-]+", votu) is None
                or votu in {".", ".."}
                or path != f'{COLLECTIONS["genbank"]}/{votu}.gbk'
                or artifact.get("kind") != "genbank"
                or not verified
            ):
                raise ValueError(f"{path}: invalid GenBank declaration")
            if votu in votus:
                raise ValueError(f"duplicate FUNCTION vOTU: {votu}")
            votus.add(votu)

        else:
            allowed = any(
                path.startswith(root + "/")
                for root in (
                    COLLECTIONS["annotate"],
                    COLLECTIONS["distill"],
                )
            )
            if (
                not allowed
                or verified
                or artifact.get("kind") != "auxiliary"
                or PurePosixPath(path).name == "product.html"
                or path.startswith(COLLECTIONS["annotate"] + "/genbank/")
            ):
                raise ValueError(
                    f"{path}: unsupported auxiliary declaration"
                )

        validated.append(record)

    required = {*REPORTS, PROVENANCE_PATH}
    if not required.issubset(paths):
        raise ValueError(
            f"missing required FUNCTION artifacts: "
            f"{sorted(required - paths)}"
        )

    return sorted(validated, key=lambda artifact: artifact["path"])


def function_artifacts(output_dir):
    """Read the completed producer's explicit retained-artifact contract."""
    provenance = Path(output_dir) / PROVENANCE_PATH
    require_regular(provenance)
    document = read_document(provenance)

    if (
        document.get("schema_version") != "1.0"
        or any(key not in document for key in PROVENANCE_KEYS)
    ):
        raise ValueError(f"{provenance}: invalid FUNCTION provenance")

    return validate_function_artifacts(document.get("artifacts"))


def build_function_spec(artifacts, producer_version):
    if not isinstance(producer_version, str) or not producer_version.strip():
        raise ValueError("producer_version must be non-blank")

    artifacts = validate_function_artifacts(artifacts)
    declarations = []

    for path, report in REPORTS.items():
        declarations.append({
            "file": path,
            "id": report["id"],
            "type": report["type"],
            "format": "core.tabular",
            "module_id": "function",
            "schema_version": "1.0",
            "criteria": {
                "sep": "\t",
                "header": True,
                "min_rows": 0,
                "columns": list(report["columns"]),
            },
        })

    votus = sorted(
        artifact["votu"]
        for artifact in artifacts
        if artifact["kind"] == "genbank"
    )
    if votus:
        declarations.append({
            "for_each": {
                "dimension": "votu",
                "values": votus,
            },
            "sanitize": True,
            "file": COLLECTIONS["genbank"] + "/{votu}.gbk",
            "id": "function-genbank-{votu}",
            "type": "virmake.function.genbank-{votu}",
            "format": "bio.genbank",
            "module_id": "function",
            "schema_version": "1.0",
        })

    declarations.append({
        "file": PROVENANCE_PATH,
        "id": "function-provenance",
        "type": "virmake.function.provenance",
        "format": "json",
        "module_id": "function",
        "schema_version": "1.0",
        "criteria": {"keys": list(PROVENANCE_KEYS)},
    })

    return {
        "producer": {
            "name": "virmake",
            "version": producer_version.strip(),
        },
        "artifacts": declarations,
    }
