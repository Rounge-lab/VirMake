"""Retained IDENTIFICATION artifact inventory.

Paths are relative to the configured output root.

This module defines the publication and dependency contract. Coda
specification generation will consume these records rather than define a
second inventory.
"""
from __future__ import annotations

import hashlib
import json

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import PurePosixPath


IDENTIFIERS = frozenset({"genomad", "virsorter2"})


@dataclass(frozen=True)
class Artifact:
    """One retained file with a stable role and optional sample identity."""

    role: str
    path: str
    kind: str
    sample_id: str | None = None
    required_columns: tuple[str, ...] = ()

    @property
    def identity(self) -> tuple[str, str | None]:
        """Unambiguous identity before coda-specific ID serialization."""
        return self.role, self.sample_id

    @property
    def artifact_type(self) -> str:
        """Return a static semantic type, separate from artifact identity."""
        role = (
            "genomad-summary"
            if self.role.startswith("genomad-summary/")
            else self.role
        )
        return f"virmake.identification.{role}"


def artifact_id(artifact: Artifact) -> str:
    """Stable ID independent of inventory order and optional file additions."""
    identity = json.dumps(
        artifact.identity,
        ensure_ascii=False,
        separators=(",", ":"),
    )
    digest = hashlib.sha256(identity.encode("utf-8")).hexdigest()
    return f"identification-{digest}"


def sample_artifacts(sample_id: str, identifier: str) -> list[Artifact]:
    """Declare sample outputs shared by both identification tools."""
    if identifier not in IDENTIFIERS:
        raise ValueError(f"unsupported identifier: {identifier!r}")

    root = "identification"
    predictions = f"{root}/predictions/{sample_id}"
    artifacts = [
        Artifact(
            "identifier-contigs",
            f"{root}/viral_contigs/{sample_id}.fasta",
            "fasta",
            sample_id,
        ),
        Artifact(
            "checkv-quality",
            f"{root}/checkv/{sample_id}_quality_summary.tsv",
            "checkv-quality",
            sample_id,
        ),
        Artifact(
            "prediction-quality",
            f"{predictions}/gathered_quality_tables.tsv",
            "tabular",
            sample_id,
            (
                "virus_id",
                "vir_id_name",
                "contig_id",
                "vir_id_tool",
                "length",
                "start",
                "end",
                "checkv_quality",
                "completeness",
            ),
        ),
        Artifact(
            "prediction-selection",
            f"{predictions}/representative_virus_predictions.tsv",
            "tabular",
            sample_id,
            (
                "virus_id",
                "representative",
                "predicted_virus",
                "representative_prediction_tool",
                "prediction_tool",
            ),
        ),
        Artifact(
            "filtered-contigs",
            f"{root}/predicted_viruses/{sample_id}.fasta",
            "fasta",
            sample_id,
        ),
    ]

    if identifier == "virsorter2":
        artifacts.append(
            Artifact(
                "virsorter2-scores",
                f"{root}/virsorter2/{sample_id}-final-viral-score.tsv",
                "virsorter2-scores",
                sample_id,
            )
        )

    return artifacts


def cohort_artifacts() -> list[Artifact]:
    """Declare dereplication results and consolidated provenance."""
    root = "identification/galah"
    return [
        Artifact(
            "votus",
            f"{root}/vOTUs.fasta",
            "fasta",
        ),
        Artifact(
            "clusters",
            f"{root}/clusters.tsv",
            "tabular",
            required_columns=("representative_id", "member_id", "vOTU"),
        ),
        Artifact(
            "votu-id-mapping",
            f"{root}/old_to_new_ids.tsv",
            "tabular",
            required_columns=("old_id", "new_id"),
        ),
        Artifact(
            "cohort-prediction-quality",
            f"{root}/prediction_quality.tsv",
            "tabular",
            required_columns=("virus_id", "length", "checkv_quality"),
        ),
        Artifact(
            "dereplication-summary",
            f"{root}/summary.json",
            "json",
        ),
        Artifact(
            "provenance",
            "identification/provenance.json",
            "json",
        ),
    ]


def _summary_files(files: Sequence[str]) -> tuple[str, ...]:
    """Validate an explicit inventory of normalized summary filenames."""
    if isinstance(files, (str, bytes)):
        raise ValueError("summary inventory must be a sequence of filenames")

    normalized = []
    for name in files:
        if not isinstance(name, str) or not name:
            raise ValueError("invalid geNomad summary filename")
        path = PurePosixPath(name)
        if (
            path.is_absolute()
            or ".." in path.parts
            or "\\" in name
            or path.as_posix() != name
            or name == "."
        ):
            raise ValueError(f"invalid geNomad summary filename: {name!r}")
        if name == "virus.fna":
            raise ValueError(
                "virus.fna is retained at the canonical identifier-contigs "
                "path, not inside the geNomad summary inventory"
            )
        if path.name == ".snakemake_timestamp":
            raise ValueError(
                "Snakemake bookkeeping is not a retained summary artifact"
            )
        normalized.append(name)

    if len(normalized) != len(set(normalized)):
        raise ValueError("duplicate geNomad summary filename")
    if "virus_summary.tsv" not in normalized:
        raise ValueError("geNomad summary inventory lacks virus_summary.tsv")
    return tuple(sorted(normalized))


def identification_artifacts(
    sample_ids: Sequence[str],
    identifier: str,
    *,
    genomad_summary_files: Mapping[str, Sequence[str]] | None = None,
) -> list[Artifact]:
    """Native input-derived prefixes are normalized by publication; for
    example, <input>_virus_summary.tsv becomes virus_summary.tsv.
    The native virus FASTA is relocated to the canonical identifier-contigs
    path and is excluded from the summary-file inventory."""
    if identifier not in IDENTIFIERS:
        raise ValueError(f"unsupported identifier: {identifier!r}")
    if not sample_ids:
        raise ValueError("IDENTIFICATION requires at least one sample")
    if len(sample_ids) != len(set(sample_ids)):
        raise ValueError("duplicate sample_id")

    for sample_id in sample_ids:
        if (
            not isinstance(sample_id, str)
            or not sample_id
            or sample_id in {".", ".."}
            or "/" in sample_id
            or "\\" in sample_id
            or any(ord(character) < 32 for character in sample_id)
        ):
            raise ValueError(f"invalid sample_id: {sample_id!r}")

    if identifier == "genomad":
        if genomad_summary_files is None:
            raise ValueError("geNomad requires an explicit summary inventory")
        if set(genomad_summary_files) != set(sample_ids):
            raise ValueError("geNomad summary inventory sample mismatch")
    elif genomad_summary_files is not None:
        raise ValueError("geNomad summary inventory supplied for VirSorter2")

    artifacts = []
    for sample_id in sample_ids:
        artifacts.extend(sample_artifacts(sample_id, identifier))
        if identifier == "genomad":
            filenames = _summary_files(genomad_summary_files[sample_id])
            for filename in filenames:
                # Include the complete relative filename in the role so
                # nested files cannot collide with one another.
                role = f"genomad-summary/{filename}"
                artifacts.append(
                    Artifact(
                        role,
                        (
                            f"identification/genomad/{sample_id}"
                            f"/summary/{filename}"
                        ),
                        (
                            "genomad-virus-summary"
                            if filename == "virus_summary.tsv"
                            else "genomad-summary-file"
                        ),
                        sample_id,
                    )
                )

    artifacts.extend(cohort_artifacts())
    if len({artifact.path for artifact in artifacts}) != len(artifacts):
        raise ValueError("duplicate retained artifact path")
    if len({artifact.identity for artifact in artifacts}) != len(artifacts):
        raise ValueError("duplicate retained artifact identity")
    return artifacts


def identification_artifact_paths(
    sample_ids: Sequence[str],
    identifier: str,
    *,
    genomad_summary_files: Mapping[str, Sequence[str]] | None = None,
) -> list[str]:
    """Return dependency paths from the same retained-artifact inventory."""
    return [
        artifact.path
        for artifact in identification_artifacts(
            sample_ids,
            identifier,
            genomad_summary_files=genomad_summary_files,
        )
    ]


def post_galah_artifacts(
    *,
    dram_inputs: bool = False,
    votu_checkv: bool = False,
) -> list[Artifact]:
    """Declare optional post-Galah results.

    The vOTU CheckV pass requires the VirSorter2 preparation outputs.
    """
    artifacts = []

    if dram_inputs or votu_checkv:
        root = "identification/virsorter2_for_dram"
        artifacts.extend(
            [
                Artifact(
                    "dram-viral-annotations",
                    f"{root}/viral-affi-contigs-for-dramv.tab",
                    "tabular",
                ),
                Artifact(
                    "dram-viral-contigs",
                    f"{root}/final-viral-combined-for-dramv.fa",
                    "fasta",
                ),
            ]
        )

    if votu_checkv:
        artifacts.append(
            Artifact(
                "votu-checkv-quality",
                "identification/checkv/vOTU_quality_summary.tsv",
                "checkv-quality",
            )
        )

    return artifacts


def build_identification_spec(
    artifacts: Sequence[Artifact],
    producer_version: str,
) -> dict:
    """Build coda declarations from the retained artifact inventory.

    FASTAs and miscellaneous opaque summary files remain DAG dependencies
    but are not content-verified by coda.
    """
    if not producer_version.strip():
        raise ValueError("producer_version must be non-blank")

    if len({artifact.path for artifact in artifacts}) != len(artifacts):
        raise ValueError("duplicate retained artifact path")
    if len({artifact.identity for artifact in artifacts}) != len(artifacts):
        raise ValueError("duplicate retained artifact identity")

    declarations = []

    for artifact in artifacts:
        criteria = None

        if artifact.kind == "fasta":
            continue

        if artifact.kind == "checkv-quality":
            artifact_format = "bio.checkv_quality_summary"
            # The dedicated verifier accepts header-only reports by default.

        elif artifact.kind == "json":
            artifact_format = "json"
            if artifact.role == "provenance":
                criteria = {
                    "keys": [
                        "schema_version",
                        "producer",
                        "inputs",
                        "parameters",
                        "artifacts",
                        "summary",
                    ],
                }

        elif artifact.kind in {
            "tabular",
            "virsorter2-scores",
            "genomad-virus-summary",
        }:
            artifact_format = "core.tabular"
            criteria = {
                "sep": "\t",
                "header": True,
                "min_rows": 0,
            }
            if artifact.required_columns:
                criteria["columns"] = list(artifact.required_columns)

        elif artifact.kind == "genomad-summary-file":
            if PurePosixPath(artifact.path).suffix != ".tsv":
                # Retain non-table summary files without guessing their format.
                continue
            artifact_format = "core.tabular"
            criteria = {
                "sep": "\t",
                "header": True,
                "min_rows": 0,
            }

        else:
            raise ValueError(
                f"unsupported identification artifact kind: {artifact.kind!r}"
            )

        declaration = {
            "file": artifact.path,
            "id": artifact_id(artifact),
            "type": artifact.artifact_type,
            "format": artifact_format,
            "module_id": "identification",
            "schema_version": "1.0",
        }
        if criteria is not None:
            declaration["criteria"] = criteria
        declarations.append(declaration)

    return {
        "producer": {
            "name": "virmake",
            "version": producer_version,
        },
        "artifacts": declarations,
    }
