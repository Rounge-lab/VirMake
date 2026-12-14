"""Extract cohort QC provenance from retained fastp and FastQC artifacts."""

import json
from pathlib import Path

from .assembly_provenance import write_json


def _count(value, context):
    """Require a non-negative integer without accepting booleans."""
    if type(value) is not int or value < 0:
        raise ValueError(f"{context}: expected a non-negative integer")
    return value


def _version(value, context):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{context}: missing or invalid tool version")
    return value.strip()


def _optional_count(document, section, key, context):
    values = document.get(section)
    if values is None:
        return None
    if not isinstance(values, dict):
        raise ValueError(f"{context}: invalid {section}")
    value = values.get(key)
    return None if value is None else _count(value, f"{context}: {key}")


def _complete_sum(values):
    """Do not present an incomplete cohort measurement as a total."""
    if not values or any(value is None for value in values):
        return None
    return sum(values)


def _percent(numerator, denominator):
    if numerator is None or denominator is None or denominator == 0:
        return None
    return 100.0 * numerator / denominator


def read_fastp(path):
    path = Path(path)
    document = json.loads(path.read_text(encoding="utf-8"))
    summary = document["summary"]
    before = summary["before_filtering"]
    after = summary["after_filtering"]

    result = {
        "version": _version(summary["fastp_version"], str(path)),
        "input_reads": _count(before["total_reads"], f"{path}: input reads"),
        "retained_reads": _count(after["total_reads"], f"{path}: retained reads"),
        "input_bases": _count(before["total_bases"], f"{path}: input bases"),
        "retained_bases": _count(after["total_bases"], f"{path}: retained bases"),
        "q30_bases": (
            None
            if after.get("q30_bases") is None
            else _count(after["q30_bases"], f"{path}: Q30 bases")
        ),
        "adapter_trimmed_reads": _optional_count(
            document, "adapter_cutting", "adapter_trimmed_reads", str(path)
        ),
        "adapter_trimmed_bases": _optional_count(
            document, "adapter_cutting", "adapter_trimmed_bases", str(path)
        ),
    }

    if result["retained_reads"] > result["input_reads"]:
        raise ValueError(f"{path}: retained reads exceed input reads")
    if result["retained_bases"] > result["input_bases"]:
        raise ValueError(f"{path}: retained bases exceed input bases")
    if (
        result["q30_bases"] is not None
        and result["q30_bases"] > result["retained_bases"]
    ):
        raise ValueError(f"{path}: Q30 bases exceed retained bases")

    return result


def read_fastqc(path):
    """Read only the version header and Basic Statistics sequence count."""
    path = Path(path)
    version = None
    total = None
    in_basic_statistics = False

    for line in path.read_text(encoding="utf-8").splitlines():
        fields = line.split("\t")

        if fields[0] == "##FastQC":
            if version is not None or len(fields) != 2:
                raise ValueError(f"{path}: invalid or duplicate FastQC header")
            version = _version(fields[1], str(path))

        elif fields[0].startswith(">>"):
            in_basic_statistics = fields[0] == ">>Basic Statistics"

        elif in_basic_statistics and fields[0] == "Total Sequences":
            if total is not None or len(fields) != 2:
                raise ValueError(f"{path}: invalid or duplicate Total Sequences")
            value = fields[1]
            if not value.isascii() or not value.isdecimal():
                raise ValueError(f"{path}: invalid Total Sequences")
            total = int(value)

    if version is None:
        raise ValueError(f"{path}: missing FastQC version")
    if total is None:
        raise ValueError(f"{path}: missing Basic Statistics Total Sequences")

    return {"version": version, "total_sequences": total}


def build_qc_provenance(samples, output_dir):
    """Aggregate the same QC participants used by the workflow."""
    output_dir = Path(output_dir)
    participants = [sample for sample in samples if sample.has_reads]

    if not participants:
        raise ValueError("QC requires at least one read-bearing sample")
    if len({sample.sample_id for sample in samples}) != len(samples):
        raise ValueError("duplicate sample_id")
    if any(sample.read_type != "short" for sample in participants):
        raise ValueError("long-read QC is not supported")

    inventory = {
        "raw_read_files": 0,
        "supplied_qc_read_files": 0,
        "paired_samples": 0,
        "single_samples": 0,
        "raw_paired_samples": 0,
        "raw_single_samples": 0,
        "supplied_qc_paired_samples": 0,
        "supplied_qc_single_samples": 0,
    }

    fastp_results = []
    fastqc_versions = set()
    sequences = {"fastp_outputs": 0, "supplied_qc": 0}

    for sample in participants:
        paired = sample.is_paired
        layout = "paired" if paired else "single"
        stage = "raw" if sample.requires_trimming else "supplied_qc"
        mate_count = 2 if paired else 1

        inventory[f"{layout}_samples"] += 1
        inventory[f"{stage}_{layout}_samples"] += 1
        inventory[f"{stage}_read_files"] += mate_count

        if sample.requires_trimming:
            fastp_results.append(
                read_fastp(output_dir / "qc" / "fastp" / f"{sample.sample_id}.json")
            )

        sequence_group = (
            "fastp_outputs" if sample.requires_trimming else "supplied_qc"
        )
        for mate in range(1, mate_count + 1):
            result = read_fastqc(
                output_dir
                / "qc"
                / "fastqc"
                / f"{sample.sample_id}_{mate}_fastqc_data.txt"
            )
            fastqc_versions.add(result["version"])
            sequences[sequence_group] += result["total_sequences"]

    summary = {
        f"fastp_{key}": _complete_sum([r[key] for r in fastp_results])
        for key in (
            "input_reads",
            "retained_reads",
            "input_bases",
            "retained_bases",
        )
    }
    summary.update(
        {
            key: _complete_sum([r[key] for r in fastp_results])
            for key in ("adapter_trimmed_reads", "adapter_trimmed_bases")
        }
    )
    summary["read_retention_percent"] = _percent(
        summary["fastp_retained_reads"], summary["fastp_input_reads"]
    )
    summary["post_fastp_q30_percent"] = _percent(
        _complete_sum([r["q30_bases"] for r in fastp_results]),
        summary["fastp_retained_bases"],
    )
    summary.update(
        {
            "fastqc_evaluated_sequences": sum(sequences.values()),
            "fastqc_sequences_from_fastp_outputs": sequences["fastp_outputs"],
            "fastqc_sequences_from_supplied_qc": sequences["supplied_qc"],
        }
    )

    return {
        "schema_version": "1.0",
        "tools": {
            "fastp_executed": bool(fastp_results),
            "fastp_versions": sorted({r["version"] for r in fastp_results}),
            "fastqc_versions": sorted(fastqc_versions),
        },
        "inputs": inventory,
        "summary": summary,
    }


def write_qc_provenance(destination, samples, output_dir):
    write_json(destination, build_qc_provenance(samples, output_dir))
