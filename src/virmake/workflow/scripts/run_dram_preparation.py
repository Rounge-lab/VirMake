"""Prepare DRAM inputs from an explicitly declared Galah cohort.

Empty cohorts publish empty operational inputs, not fabricated native results.
Failed execution/publication scratch is retained.
"""

import argparse
import shutil
import subprocess
from pathlib import Path

from assembly_provenance import tool_record, write_json
from cohort_state import count_fasta_records, read_cohort_state
from publish_identification import publish_virsorter_for_dram
from publish_mapping import prepare, validate_geometry


def run(args):
    workdir = args.workdir.absolute()
    genomes = args.genomes.absolute()
    cohort_path = args.cohort_state.absolute()
    evidence = args.execution.absolute()

    destinations = [
        args.annotations.absolute(),
        args.dram_fasta.absolute(),
        args.checkv_fasta.absolute(),
        evidence,
    ]

    cohort = read_cohort_state(cohort_path)
    if Path(cohort["inputs"]["genomes"]).resolve() != genomes.resolve():
        raise ValueError("cohort-state reference identity mismatch")

    if not genomes.is_file():
        raise ValueError(f"missing Galah reference: {genomes}")

    # Reconcile the declared state with this attempt's actual input.
    genome_count = count_fasta_records(genomes)
    if genome_count != cohort["genome_count"]:
        raise ValueError("Galah reference disagrees with cohort-state evidence")

    if args.threads < 1:
        raise ValueError("threads must be positive")

    # Validates cleanup/publication geometry before deleting owned scratch.
    prepare(
        workdir,
        destinations,
        protected_inputs=[genomes, cohort_path, args.database.absolute()],
    )

    # Prior completion evidence must not survive a failed new attempt.
    evidence.unlink(missing_ok=True)

    command = [
        "virsorter", "run",
        "-w", str(workdir),
        "-j", str(args.threads),
        "--include-groups", args.groups,
        "--seqname-suffix-off",
        "--viral-gene-enrich-off",
        "--prep-for-dramv",
        "--min-length", str(args.min_length),
        "--min-score", str(args.min_score),
        "--keep-original-seq", "all",
        "--db-dir", str(args.database.absolute()),
        "-i", str(genomes),
    ]

    if cohort["state"] == "empty":
        print("Empty Galah cohort; VirSorter preparation skipped.", flush=True)

        source_annotations = (
            workdir / "for-dramv/viral-affi-contigs-for-dramv.tab"
        )
        source_dram_fasta = (
            workdir / "for-dramv/final-viral-combined-for-dramv.fa"
        )
        source_checkv_fasta = workdir / "final-viral-combined.fa"

        source_annotations.parent.mkdir(parents=True)
        for path in (
            source_annotations,
            source_dram_fasta,
            source_checkv_fasta,
        ):
            path.write_bytes(b"")

        # Empty .tab is an operational placeholder. DRAM must not parse it.
        from publish_identification import publish_files

        validate_geometry(workdir, destinations)
        publish_files([
            (source_annotations, destinations[0]),
            (source_dram_fasta, destinations[1]),
            (source_checkv_fasta, destinations[2]),
        ])

        execution = {
            "status": "skipped_empty",
            "reason": "empty_votu_reference",
            "command": None,
            "returncode": None,
            "tool": None,
        }

    else:
        result = subprocess.run(command, check=False)
        result.check_returncode()

        tool = tool_record("virsorter2", ["virsorter", "--version"])

        # A nonempty reference producing empty preparation inputs is not
        # silently reclassified as an empty Galah cohort.
        for path in (
            workdir / "for-dramv/final-viral-combined-for-dramv.fa",
            workdir / "final-viral-combined.fa",
        ):
            if not path.is_file() or count_fasta_records(path) == 0:
                raise ValueError(
                    f"nonempty cohort produced empty preparation FASTA: {path}"
                )

        validate_geometry(workdir, destinations)
        publish_virsorter_for_dram(
            workdir,
            destinations[0],
            destinations[1],
            destinations[2],
        )

        execution = {
            "status": "completed",
            "reason": None,
            "command": command,
            "returncode": 0,
            "tool": tool,
        }

    # Completion evidence is published only after all operational inputs.
    write_json(evidence, {
        "schema_version": "1.0",
        "operation": "prepare",
        "inputs": {
            "genomes": str(genomes),
            "cohort_state": str(cohort_path),
            "genome_count": genome_count,
        },
        "outputs": {
            "viral_annotations": str(destinations[0]),
            "dram_fasta": str(destinations[1]),
            "checkv_fasta": str(destinations[2]),
        },
        "execution": execution,
        "publication": {
            "transaction_scope": "atomic per file, not across the output set",
            "annotations_origin": (
                "workflow-owned empty operational placeholder"
                if cohort["state"] == "empty"
                else "native VirSorter preparation output"
            ),
        },
    })

    # Failures retain scratch because cleanup occurs only after success.
    shutil.rmtree(workdir)


def main():
    parser = argparse.ArgumentParser(description=__doc__)

    for name in (
        "workdir",
        "genomes",
        "cohort-state",
        "annotations",
        "dram-fasta",
        "checkv-fasta",
        "execution",
        "database",
    ):
        parser.add_argument("--" + name, type=Path, required=True)

    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--groups", required=True)
    parser.add_argument("--min-length", type=int, required=True)
    parser.add_argument("--min-score", type=float, required=True)

    run(parser.parse_args())


if __name__ == "__main__":
    main()
