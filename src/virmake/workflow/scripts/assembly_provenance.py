"""Capture tool and reference provenance inside producer environments."""

import argparse
import hashlib
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path


def write_json(destination, document):
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=destination.parent,
            prefix=f".{destination.name}.",
            delete=False,
        ) as handle:
            temporary = Path(handle.name)
            json.dump(document, handle, indent=2, ensure_ascii=False)
            handle.write("\n")
        os.replace(temporary, destination)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def provenance_summary(assemblies, metaquast):
    groups = {}
    supplied = []

    for assembly in assemblies:
        if assembly["source"] == "supplied":
            supplied.append(assembly["sample_id"])
            continue

        tool = assembly["assembler"]
        key = (tool["name"], tool["version"])
        groups.setdefault(key, []).append(assembly["sample_id"])

    enabled = metaquast["enabled"]

    summary = {
        "generated_count": sum(len(ids) for ids in groups.values()),
        "supplied_count": len(supplied),
        "assembler_groups": "; ".join(
            f"{name} {version}: {', '.join(ids)}"
            for (name, version), ids in groups.items()
        ) or "None",
        "supplied_samples": ", ".join(supplied) or "None",
        "metaquast_status": "Executed" if enabled else "Not executed",
        "metaquast_version": "Not applicable",
        "reference_name": "Not applicable",
        "reference_database_version": "Not applicable",
        "reference_sha256": "Not applicable",
        "minimum_contig_length": "Not applicable",
    }

    if enabled:
        reference = metaquast["reference"]
        summary.update(
            {
                "metaquast_version": metaquast["tool"]["version"],
                "reference_name": reference["name"],
                "reference_database_version": (
                    reference["database_version"]
                ),
                "reference_sha256": reference["sha256"],
                "minimum_contig_length": (
                    f'{metaquast["parameters"]["min_contig"]} bp'
                ),
            }
        )

    return summary


def tool_record(name, command):
    result = subprocess.run(
        command,
        capture_output=True,
        text=True,
        check=True,
        timeout=60,
    )
    output = "\n".join(
        part.strip()
        for part in (result.stdout, result.stderr)
        if part.strip()
    )
    match = re.search(
        r"(?<![0-9.])\d+\.\d+(?:\.\d+)*(?:[-+][A-Za-z0-9._-]+)?",
        output,
    )
    if match is None:
        raise ValueError(
            f"cannot identify {name} version from: {output!r}"
        )
    return {
        "name": name,
        "version": match.group(0),
        "version_output": output,
    }


def reference_record(fasta, database_version):
    digest = hashlib.sha256()
    with Path(fasta).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)

    return {
        "name": "refseq-viral-fasta",
        # This is the pipeline-owned build identifier, not an inferred upstream release.
        "database_version": database_version,
        "sha256": digest.hexdigest(),
    }


def assembly_evaluation_summary(report, expected_sample_ids):
    """Extract cohort statistics from the retained main MetaQUAST report."""
    unavailable = {
        "evaluated_assembly_count": None,
        "evaluated_contig_count": None,
        "evaluated_total_length_bp": None,
        "largest_evaluated_contig_bp": None,
    }
    if report is None:
        return unavailable

    path = Path(report)
    lines = path.read_text(encoding="utf-8").splitlines()
    while lines and not lines[-1].strip():
        lines.pop()

    if not lines:
        raise ValueError(f"{path}: empty MetaQUAST report")

    header = lines[0].split("\t")
    if header[0] != "Assembly" or len(header) < 2:
        raise ValueError(f"{path}: invalid Assembly header")

    labels = header[1:]
    if (
        any(not label.strip() for label in labels)
        or len(labels) != len(set(labels))
    ):
        raise ValueError(f"{path}: invalid or duplicate assembly labels")

    expected = tuple(expected_sample_ids)
    if len(expected) != len(set(expected)) or set(labels) != set(expected):
        raise ValueError(f"{path}: unexpected evaluated assembly membership")

    selected = {}
    wanted = {"# contigs", "Total length", "Largest contig"}
    seen = set()

    for line in lines[1:]:
        fields = line.split("\t")
        if len(fields) != len(header):
            raise ValueError(f"{path}: invalid report row width")

        label = fields[0].strip()
        if not label or label in seen:
            raise ValueError(f"{path}: empty or duplicate metric label")
        seen.add(label)

        if label not in wanted:
            continue

        values = []
        for text in fields[1:]:
            text = text.strip()
            if text == "-":
                values.append(None)
            elif text.isascii() and text.isdecimal():
                values.append(int(text))
            else:
                raise ValueError(f"{path}: invalid {label} value {text!r}")
        selected[label] = values

    def aggregate(label, operation):
        values = selected.get(label)
        if values is None or any(value is None for value in values):
            return None
        return operation(values)

    return {
        "evaluated_assembly_count": len(labels),
        "evaluated_contig_count": aggregate("# contigs", sum),
        "evaluated_total_length_bp": aggregate("Total length", sum),
        "largest_evaluated_contig_bp": aggregate("Largest contig", max),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="operation", required=True)

    tool = subparsers.add_parser("tool")
    tool.add_argument("--name", required=True)
    tool.add_argument("--output", required=True)
    tool.add_argument("command", nargs=argparse.REMAINDER)

    reference = subparsers.add_parser("reference")
    reference.add_argument("--fasta", required=True)
    reference.add_argument("--database-version", required=True)
    reference.add_argument("--output", required=True)

    args = parser.parse_args()
    if args.operation == "tool":
        command = args.command
        if command and command[0] == "--":
            command = command[1:]
        if not command:
            parser.error("tool requires a version command after --")
        document = tool_record(args.name, command)
    else:
        document = reference_record(args.fasta, args.database_version)

    write_json(args.output, document)


if __name__ == "__main__":
    main()
