"""Consolidate core MAPPING provenance from declared producer evidence.

No tool execution, directory discovery, or inferred execution skips.
Optional inStrain results are outside this core provenance contract.
"""

from pathlib import Path

from .assembly_provenance import write_json
from .cohort_state import read_cohort_state
from .identification_provenance import read_document, validate_tool
from .mapping_spec import mapping_artifact_paths


PROVENANCE_PATH = "mapping/provenance.json"


def read_tool(path, expected_name):
    return validate_tool(
        read_document(path),
        expected_name,
        str(path),
    )


def build_empty_mapping_provenance(
    *,
    sample_ids,
    producer_version,
    cohort_state,
    cohort,
    coverage_record,
    upstream_manifests,
    artifact_paths,
):
    coverage = read_document(coverage_record)

    if (
        coverage.get("schema_version") != "1.0"
        or coverage.get("status") != "skipped_empty"
        or coverage.get("reason") != "empty_votu_reference"
    ):
        raise ValueError("expected explicit empty-reference coverage evidence")

    inputs = coverage.get("inputs")
    if (
        not isinstance(inputs, dict)
        or inputs.get("sample_ids") != sample_ids
        or inputs.get("covstats") != []
        or inputs.get("binned_coverage") != []
        or inputs.get("genome_count") != 0
        or not isinstance(inputs.get("cohort_state"), str)
        or Path(inputs["cohort_state"]).absolute()
        != Path(cohort_state).absolute()
    ):
        raise ValueError("empty coverage input evidence mismatch")

    return {
        "schema_version": "1.0",
        "producer": {
            "name": "virmake",
            "version": producer_version.strip(),
        },
        "inputs": {
            "sample_ids": sample_ids,
            "cohort_state": {
                "record": str(cohort_state),
                "assessment": cohort,
            },
            "upstream_manifests": {
                name: str(path)
                for name, path in upstream_manifests.items()
            },
        },
        "parameters": {
            "coverage": coverage["parameters"],
            "calculation": coverage["calculation"],
        },
        "samples": [
            {
                "sample_id": sample,
                "read_mapping": {"status": "skipped_empty"},
                "flagstat": {"status": "skipped_empty"},
                "pileup": {"status": "skipped_empty"},
            }
            for sample in sample_ids
        ],
        "index": {
            "execution": {
                "status": "skipped_empty",
                "reason": "empty_votu_reference",
            },
            "inventory": {
                "index_extension": None,
                "files": [],
            },
        },
        "coverage_combination": {
            "record": str(coverage_record),
            "evidence": coverage,
        },
        "artifacts": [{"path": path} for path in artifact_paths],
        "summary": {
            "sample_count": len(sample_ids),
            "genome_count": 0,
            "index_extension": None,
            "index_file_count": 0,
            "coverage_status": "skipped_empty",
        },
        "scope": {
            "module": "core mapping",
            "optional_instrain_included": False,
            "limitations": [
                "Read totals and mapped-read percentages are unavailable; "
                "mapping and flagstat were not executed.",
                "Upstream manifests are referenced, not reverified.",
            ],
        },
    }


def require_record_samples(records, sample_ids, context):
    if set(records) != set(sample_ids):
        raise ValueError(f"{context}: record sample mismatch")


def validate_index(execution_path, inventory_path):
    execution = read_document(execution_path)
    inventory = read_document(inventory_path)

    if execution.get("schema_version") != "1.0":
        raise ValueError("unsupported index execution schema")
    if inventory.get("schema_version") != "1.0":
        raise ValueError("unsupported index inventory schema")

    run = execution.get("execution")
    if not isinstance(run, dict):
        raise ValueError("missing index execution record")
    if run.get("status") != "completed":
        raise ValueError("index execution must be completed")
    if type(run.get("returncode")) is not int or run["returncode"] != 0:
        raise ValueError("index execution did not succeed")

    validate_tool(
        run.get("tool"),
        "bowtie2-build",
        str(execution_path),
    )

    command = run.get("command")
    if (
        not isinstance(command, list)
        or not command
        or any(not isinstance(value, str) or not value for value in command)
        or command[0] != "bowtie2-build"
    ):
        raise ValueError("invalid index execution command")

    extension = inventory.get("index_extension")
    if extension not in {".bt2", ".bt2l"}:
        raise ValueError("invalid index extension")
    if inventory.get("index_prefix") != "mapping_index":
        raise ValueError("unexpected index prefix")

    expected_names = [
        f"mapping_index.{part}{extension}"
        for part in ("1", "2", "3", "4", "rev.1", "rev.2")
    ]
    files = inventory.get("files")
    if (
        not isinstance(files, list)
        or len(files) != len(expected_names)
        or any(not isinstance(record, dict) for record in files)
        or [record.get("path") for record in files] != expected_names
    ):
        raise ValueError("invalid index file inventory")

    root = Path(inventory_path).parent
    for record in files:
        size = record.get("size_bytes")
        if type(size) is not int or size <= 0:
            raise ValueError("invalid index file size")

        path = root / record["path"]
        if path.is_symlink() or not path.is_file():
            raise ValueError(f"missing regular index artifact: {path}")
        if path.stat().st_size != size:
            raise ValueError(f"index artifact size mismatch: {path}")

    return {
        "execution_record": str(execution_path),
        "execution": execution,
        "inventory_record": str(inventory_path),
        "inventory": inventory,
    }


def validate_coverage(path, sample_ids):
    document = read_document(path)
    if document.get("schema_version") != "1.0":
        raise ValueError("unsupported coverage evidence schema")
    if document.get("status") != "completed":
        raise ValueError("coverage execution must be completed")

    inputs = document.get("inputs")
    if not isinstance(inputs, dict):
        raise ValueError("missing coverage inputs")
    if inputs.get("sample_ids") != list(sample_ids):
        raise ValueError("coverage evidence sample order mismatch")

    for key in ("covstats", "binned_coverage"):
        values = inputs.get(key)
        if (
            not isinstance(values, list)
            or len(values) != len(sample_ids)
            or any(
                not isinstance(value, str) or not value.strip()
                for value in values
            )
        ):
            raise ValueError(f"invalid coverage input inventory: {key}")

    tools = document.get("tools")
    if not isinstance(tools, dict):
        raise ValueError("missing coverage tools")
    validate_tool(tools.get("R"), "R", str(path))

    packages = tools.get("packages")
    required = {"tidyverse", "dplyr", "readr", "tidyr", "jsonlite"}
    if not isinstance(packages, dict) or not required.issubset(packages):
        raise ValueError("missing coverage package versions")
    for name, version in packages.items():
        if not isinstance(version, str) or not version.strip():
            raise ValueError(f"invalid coverage package version: {name}")

    parameters = document.get("parameters")
    if not isinstance(parameters, dict):
        raise ValueError("missing coverage parameters")
    threshold = parameters.get("min_coverage")
    if (
        type(threshold) not in {int, float}
        or not 0 <= threshold <= 100
    ):
        raise ValueError("invalid coverage breadth threshold")

    calculation = document.get("calculation")
    if not isinstance(calculation, dict):
        raise ValueError("missing coverage calculation policy")

    expected_policy = {
        "breadth_filter": "Covered_percent >= min_coverage",
        "mapped_reads": "Plus_reads + Minus_reads after breadth filtering",
        "binned_statistic": "median(Cov) per sample_id/vOTU",
        "denominator": (
            "sum_of_breadth_filtered_median_binned_coverage"
            "_over_votu_reference"
        ),
        "denominator_na_rm": False,
        "rounding_digits": 5,
        "missing_bins": "preserved as unavailable by left join",
        "zero_denominator": "unavailable; not replaced with zero",
    }
    if (
        calculation != expected_policy
        or type(calculation.get("denominator_na_rm")) is not bool
        or type(calculation.get("rounding_digits")) is not int
    ):
        raise ValueError("unexpected coverage calculation policy")

    return document


def build_mapping_provenance(
    *,
    sample_ids,
    producer_version,
    output_dir,
    bowtie2_records,
    mapping_samtools_records,
    flagstat_records,
    pileup_records,
    index_execution,
    index_inventory,
    coverage_record,
    upstream_manifests,
    cohort_state,
):
    sample_ids = list(sample_ids)
    output_dir = Path(output_dir)

    # The inventory helper validates sample IDs, duplicates, and participation.
    cohort = read_cohort_state(cohort_state)
    empty = cohort["state"] == "empty"
    artifact_paths = mapping_artifact_paths(
        sample_ids, empty_reference=empty
    )

    if (
        not isinstance(producer_version, str)
        or not producer_version.strip()
    ):
        raise ValueError("producer_version must be non-blank")

    if empty:
        for records in (
            bowtie2_records,
            mapping_samtools_records,
            flagstat_records,
            pileup_records,
        ):
            if records:
                raise ValueError(
                    "tool execution records supplied for empty reference"
                )

        if index_execution is not None or index_inventory is not None:
            raise ValueError("index records supplied for empty reference")

        if set(upstream_manifests) != {"identification", "taxonomy"}:
            raise ValueError("mapping upstream manifest set mismatch")

        for path in upstream_manifests.values():
            read_document(path)

        for relative in artifact_paths:
            if relative == PROVENANCE_PATH:
                continue
            path = output_dir / relative
            if not path.is_file():
                raise ValueError(
                    f"missing retained mapping artifact: {path}"
                )

        return build_empty_mapping_provenance(
            sample_ids=sample_ids,
            producer_version=producer_version,
            cohort_state=cohort_state,
            cohort=cohort,
            coverage_record=coverage_record,
            upstream_manifests=upstream_manifests,
            artifact_paths=artifact_paths,
        )

    for records, context in (
        (bowtie2_records, "Bowtie2"),
        (mapping_samtools_records, "mapping SAMtools"),
        (flagstat_records, "flagstat"),
        (pileup_records, "pileup"),
    ):
        require_record_samples(records, sample_ids, context)

    if set(upstream_manifests) != {"identification", "taxonomy"}:
        raise ValueError("mapping upstream manifest set mismatch")
    for path in upstream_manifests.values():
        read_document(path)

    # Include provenance in its own final inventory, but never consume it.
    for relative in artifact_paths:
        if relative == PROVENANCE_PATH:
            continue
        path = output_dir / relative
        if not path.is_file():
            raise ValueError(f"missing retained mapping artifact: {path}")

    samples = []
    for sample_id in sample_ids:
        samples.append(
            {
                "sample_id": sample_id,
                "read_mapping": {
                    "bowtie2": {
                        "record": str(bowtie2_records[sample_id]),
                        "tool": read_tool(
                            bowtie2_records[sample_id], "bowtie2"
                        ),
                    },
                    "samtools": {
                        "record": str(mapping_samtools_records[sample_id]),
                        "tool": read_tool(
                            mapping_samtools_records[sample_id], "samtools"
                        ),
                    },
                },
                "flagstat": {
                    "record": str(flagstat_records[sample_id]),
                    "tool": read_tool(flagstat_records[sample_id], "samtools"),
                },
                "pileup": {
                    "record": str(pileup_records[sample_id]),
                    "tool": read_tool(pileup_records[sample_id], "bbtools"),
                },
            }
        )

    index = validate_index(index_execution, index_inventory)
    coverage = validate_coverage(coverage_record, sample_ids)

    return {
        "schema_version": "1.0",
        "producer": {
            "name": "virmake",
            "version": producer_version.strip(),
        },
        "inputs": {
            "sample_ids": sample_ids,
            "upstream_manifests": {
                name: str(path)
                for name, path in upstream_manifests.items()
            },
        },
        "parameters": {
            "coverage": coverage["parameters"],
            "calculation": coverage["calculation"],
        },
        "samples": samples,
        "index": index,
        "coverage_combination": {
            "record": str(coverage_record),
            "evidence": coverage,
        },
        "artifacts": [{"path": path} for path in artifact_paths],
        "summary": {
            "sample_count": len(sample_ids),
            "index_extension": index["inventory"]["index_extension"],
            "index_file_count": len(index["inventory"]["files"]),
            "coverage_status": coverage["status"],
        },
        "scope": {
            "module": "core mapping",
            "optional_instrain_included": False,
            "limitations": [
                "Sample producer records establish observed tool versions, "
                "not complete command or execution audits.",
                "Upstream manifests are referenced, not reverified.",
                "Index inventory validates filenames and sizes, "
                "not binary integrity.",
            ],
        },
    }


def write_mapping_provenance(destination, **kwargs):
    # Build fully before replacing an existing published document.
    write_json(destination, build_mapping_provenance(**kwargs))
