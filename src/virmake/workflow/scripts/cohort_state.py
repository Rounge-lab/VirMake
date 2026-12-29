"""Describe the selected Galah cohort for downstream scheduling.

This is input interpretation, not retained-artifact verification.
workflow-coda remains responsible for retained artifact verification.
"""

import argparse
import json
from pathlib import Path

if __package__:
    from .assembly_provenance import write_json
else:
    from assembly_provenance import write_json


def count_fasta_records(path):
    """Count FASTA records, rejecting malformed or sequence-empty records."""
    count = 0
    current_has_sequence = False
    seen = set()

    with Path(path).open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            text = line.strip()
            if not text:
                continue

            if text.startswith(">"):
                if count and not current_has_sequence:
                    raise ValueError(
                        f"{path}:{line_number}: previous record has no sequence"
                    )

                fields = text[1:].split()
                if not fields:
                    raise ValueError(
                        f"{path}:{line_number}: empty FASTA identifier"
                    )

                identifier = fields[0]
                if identifier in seen:
                    raise ValueError(
                        f"{path}:{line_number}: duplicate FASTA identifier"
                    )

                seen.add(identifier)
                count += 1
                current_has_sequence = False
            else:
                if count == 0:
                    raise ValueError(
                        f"{path}:{line_number}: sequence before FASTA header"
                    )
                current_has_sequence = True

    if count and not current_has_sequence:
        raise ValueError(f"{path}: final record has no sequence")

    return count


def read_cohort_state(path):
    """Read the scheduling contract without inspecting retained results."""
    document = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(document, dict):
        raise ValueError(f"{path}: expected cohort-state object")

    count = document.get("genome_count")
    if (
        document.get("schema_version") != "1.0"
        or type(count) is not int
        or count < 0
        or document.get("state") != ("empty" if count == 0 else "nonempty")
    ):
        raise ValueError(f"{path}: invalid cohort-state contract")

    inputs = document.get("inputs")
    if (
        not isinstance(inputs, dict)
        or not isinstance(inputs.get("genomes"), str)
        or not inputs["genomes"]
    ):
        raise ValueError(f"{path}: missing reference identity")

    return document


def write_cohort_state(genomes, destination):
    genomes = Path(genomes).absolute()
    destination = Path(destination).absolute()

    if not genomes.is_file():
        raise ValueError(f"missing Galah reference: {genomes}")

    for ancestor in destination.parents:
        if ancestor.is_symlink():
            raise ValueError(
                f"directory symlink is unsupported: {ancestor}"
            )
        if ancestor.exists() and not ancestor.is_dir():
            raise ValueError(f"expected directory: {ancestor}")

    if destination.is_symlink():
        raise ValueError(f"publication over symlink: {destination}")
    if destination.exists() and not destination.is_file():
        raise ValueError(f"expected publication file: {destination}")

    source = genomes.resolve()
    target = destination.resolve()
    if (
        source == target
        or source in target.parents
        or target in source.parents
    ):
        raise ValueError("cohort-state destination overlaps reference input")

    count = count_fasta_records(genomes)

    write_json(destination, {
        "schema_version": "1.0",
        "inputs": {"genomes": str(genomes)},
        "genome_count": count,
        "state": "empty" if count == 0 else "nonempty",
        "policy": {
            "empty": "no FASTA records",
            "malformed_reference": "error",
            "missing_reference": "error",
        },
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genomes", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    write_cohort_state(args.genomes, args.output)


if __name__ == "__main__":
    main()
