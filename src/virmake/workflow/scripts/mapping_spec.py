"""Coda declarations for core mapping aggregates and taxonomy profiles.

Flagstat and pileup outputs are additional nonempty-reference DAG dependencies,
but are not declared as coda-verified artifacts by this specification.
"""

from .mapping_abundance import RANKS

PILEUP_FILES = (
    "postfilter_base_coverage.txt.gz",
    "postfilter_coverage_histogram.txt",
    "postfilter_coverage_stats.txt",
    "postfilter_coverage_binned.txt",
)


def _sample_ids(sample_ids):
    sample_ids = list(sample_ids)
    if not sample_ids:
        raise ValueError("MAPPING requires at least one read-bearing sample")

    for sample_id in sample_ids:
        if (
            not isinstance(sample_id, str)
            or not sample_id.strip()
            or sample_id in {".", ".."}
            or "/" in sample_id
            or "\\" in sample_id
            or any(ord(character) < 32 for character in sample_id)
        ):
            raise ValueError(f"invalid mapping sample: {sample_id!r}")

    if len(sample_ids) != len(set(sample_ids)):
        raise ValueError("duplicate mapping sample")
    return sample_ids


def mapping_artifact_paths(sample_ids, *, empty_reference=False):
    sample_ids = _sample_ids(sample_ids)
    paths = [
        "mapping/covstats.tsv",
        "mapping/mapped_reads_table.tsv",
        "mapping/rel_abundance_table.tsv",
        *(
            f"mapping/abundance/{sample}.taxonomy.tsv"
            for sample in sample_ids
        ),
    ]

    if not empty_reference:
        paths.extend(
            f"mapping/flagstat/{sample}_flagstat.txt"
            for sample in sample_ids
        )
        paths.extend(
            f"mapping/pileup/{sample}/{filename}"
            for sample in sample_ids
            for filename in PILEUP_FILES
        )

    return [*paths, "mapping/provenance.json"]


def build_mapping_spec(sample_ids, producer_version):
    sample_ids = _sample_ids(sample_ids)
    if (
        not isinstance(producer_version, str)
        or not producer_version.strip()
    ):
        raise ValueError("producer_version must be non-blank")

    artifacts = []
    for name in ("covstats", "mapped_reads_table", "rel_abundance_table"):
        artifacts.append(
            {
                "file": f"mapping/{name}.tsv",
                "id": "mapping-" + name.replace("_", "-"),
                "type": "virmake.mapping." + name.replace("_", "-"),
                "format": "core.tabular",
                "module_id": "mapping",
                "schema_version": "1.0",
                "criteria": {
                    "sep": "\t",
                    "header": True,
                    "min_rows": 0,
                },
            }
        )

    artifacts.append(
        {
            "file": "mapping/provenance.json",
            "id": "mapping-provenance",
            "type": "virmake.mapping.provenance",
            "format": "json",
            "module_id": "mapping",
            "schema_version": "1.0",
            "criteria": {
                "keys": [
                    "schema_version",
                    "producer",
                    "inputs",
                    "parameters",
                    "samples",
                    "index",
                    "coverage_combination",
                    "artifacts",
                    "summary",
                    "scope",
                ],
            },
        }
    )
    artifacts.append(
        {
            "for_each": {"dimension": "sample", "values": sample_ids},
            "sanitize": True,
            "file": "mapping/abundance/{sample}.taxonomy.tsv",
            "id": "mapping-taxonomy-abundance-{sample}",
            "type": "virmake.mapping.taxonomy-abundance-{sample}",
            "format": "bio.taxonomy_abundance",
            "module_id": "mapping",
            "schema_version": "1.0",
            "criteria": {"min_rows": 0, "required_ranks": list(RANKS)},
        }
    )
    return {
        "producer": {"name": "virmake", "version": producer_version},
        "artifacts": artifacts,
    }
