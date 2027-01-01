"""Run FUNCTION as one cohort job and publish consolidated provenance.

No execution receipts or separate inventories are published.
Failures retain job-owned scratch. Cleanup occurs only after all publication
succeeds. Publication is atomic per collection/file, not across the output set.
"""

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

from assembly_provenance import tool_record, write_json
from cohort_state import read_cohort_state
from function_genbank import annotation_summary, split_genbank
from function_provenance import (
    build_function_provenance,
    distillation_summary,
    gff_tool_evidence,
    require_path_identity,
)
from function_spec import COLLECTIONS, PROVENANCE_PATH
from publish_identification import publish_files
from run_dram import (
    EMPTY_TABLE_HEADERS,
    NATIVE_LOG,
    REQUIRED_COLUMNS,
    publish_collection,
    source_files,
    utc_now,
    validate_paths,
    validate_table,
)


def read_document(path):
    document = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(document, dict):
        raise ValueError(f"{path}: expected JSON object")
    return document


def observed_dram():
    """Observe the installed package in the actual producer environment."""
    return tool_record(
        "dram",
        [
            sys.executable,
            "-c",
            """
import json
import sys
from pathlib import Path

records = []
for path in (Path(sys.prefix) / "conda-meta").glob("*.json"):
    record = json.loads(path.read_text(encoding="utf-8"))
    if str(record.get("name", "")).lower() == "dram":
        records.append(record)

if len(records) != 1:
    raise SystemExit("Expected exactly one installed dram Conda record")

record = records[0]
version = record.get("version")
if not isinstance(version, str) or not version.strip():
    raise SystemExit("Installed dram record has no valid version")

print(f"DRAM {version} (conda build {record.get('build')})")
""",
        ],
    )


def skipped(reason):
    return {
        "status": "skipped_empty",
        "reason": reason,
        "command": None,
        "returncode": None,
        "tool": None,
    }


def write_empty_tables(operation, destination):
    """Write only deliberately skipped, schema-defined empty tables."""
    import csv

    destination.mkdir(parents=True)
    for name, header in EMPTY_TABLE_HEADERS[operation].items():
        with (destination / name).open(
            "w", encoding="utf-8", newline=""
        ) as handle:
            writer = csv.writer(
                handle, delimiter="\t", lineterminator="\n"
            )
            writer.writerow(header)


def execute(operation, command, tool):
    started_at = utc_now()
    result = subprocess.run(command, check=False)
    if result.returncode != 0:
        raise RuntimeError(
            f"DRAM {operation} failed with return code "
            f"{result.returncode}"
        )

    return {
        "status": "completed",
        "returncode": result.returncode,
        "command": command,
        "tool": dict(tool),
        "started_at": started_at,
        "completed_at": utc_now(),
    }


def required_file(path):
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f"missing or empty required output: {path}")


def validate_native_tables(operation, directory):
    names = (
        ["annotations.tsv"]
        if operation == "annotate"
        else ["amg_summary.tsv", "vMAG_stats.tsv"]
    )
    counts = {}
    for name in names:
        path = directory / name
        required_file(path)
        counts[name] = validate_table(
            path,
            REQUIRED_COLUMNS[name],
            indexed=name in {"annotations.tsv", "vMAG_stats.tsv"},
        )
    return counts


def selected_scientific_files(directory, *, annotation=False):
    """Select this attempt's outputs, excluding relocated and unwanted files."""
    files = source_files(directory)
    selected = []
    for path in files:
        relative = path.relative_to(directory)
        if path.name in {
            "annotate.log",
            "distill.log",
            "product.html",
            ".snakemake_timestamp",
        }:
            continue
        if annotation and relative.parts[0] == "genbank":
            # The native GenBank collection is relocated by record into
            # canonical per-vOTU files; do not retain duplicate native files.
            continue
        selected.append(path)
    return selected


def artifact_records(operation, directory, files):
    root = COLLECTIONS[operation]
    records = []
    for path in files:
        relative = path.relative_to(directory).as_posix()
        canonical = f"{root}/{relative}"
        is_report = relative in {
            "annotations.tsv",
            "amg_summary.tsv",
            "vMAG_stats.tsv",
        }
        record = {
            "path": canonical,
            "kind": "tabular" if is_report else "auxiliary",
            "content_verified": is_report,
        }
        if operation == "genbank":
            record.update({
                "kind": "genbank",
                "content_verified": True,
                "votu": path.stem,
            })
        records.append(record)
    return records


def run(args):
    output_dir = args.output_dir.absolute()
    workdir = args.workdir.absolute()
    provenance_path = output_dir / PROVENANCE_PATH

    destinations = {
        operation: output_dir / relative
        for operation, relative in COLLECTIONS.items()
    }
    logs = {
        "annotate": args.annotation_log.absolute(),
        "distill": args.distillation_log.absolute(),
    }
    inputs = [
        args.input.absolute(),
        args.viral_annotations.absolute(),
        args.reference.absolute(),
        args.cohort_state.absolute(),
        args.preparation.absolute(),
        args.database_check.absolute(),
        args.config.absolute(),
    ]

    # Reuse existing geometry checks, treating provenance as the final JSON
    # publication destination. No inventory is created.
    for destination in destinations.values():
        for log in logs.values():
            validate_paths(
                workdir,
                destination,
                provenance_path,
                log,
                inputs,
            )

    resolved = [
        path.resolve()
        for path in [*destinations.values(), *logs.values()]
    ]
    for index, first in enumerate(resolved):
        for second in resolved[index + 1:]:
            if (
                first == second
                or first in second.parents
                or second in first.parents
            ):
                raise ValueError("FUNCTION publication destinations overlap")

    if args.threads < 1 or args.min_contig_size < 0:
        raise ValueError("invalid annotation threads or minimum contig size")

    cohort = read_cohort_state(args.cohort_state)
    preparation = read_document(args.preparation)
    database = read_document(args.database_check)

    require_path_identity(
        cohort["inputs"]["genomes"],
        args.reference,
        "FUNCTION reference",
    )
    if (
        preparation.get("schema_version") != "1.0"
        or preparation.get("operation") != "prepare"
    ):
        raise ValueError("invalid preparation evidence")

    prepared_inputs = preparation.get("inputs", {})
    prepared_outputs = preparation.get("outputs", {})
    prepared_execution = preparation.get("execution", {})

    require_path_identity(
        prepared_inputs.get("genomes"),
        args.reference,
        "preparation reference",
    )
    require_path_identity(
        prepared_inputs.get("cohort_state"),
        args.cohort_state,
        "preparation cohort",
    )
    require_path_identity(
        prepared_outputs.get("dram_fasta"),
        args.input,
        "prepared FASTA",
    )
    require_path_identity(
        prepared_outputs.get("viral_annotations"),
        args.viral_annotations,
        "prepared viral annotations",
    )
    if prepared_inputs.get("genome_count") != cohort["genome_count"]:
        raise ValueError("preparation/cohort genome count mismatch")

    if (
        database.get("database") != "dram"
        or database.get("integrity_check", {}).get("status") != "passed"
    ):
        raise ValueError("DRAM database integrity check did not pass")

    # Invalidate previous completion provenance before a new attempt.
    provenance_path.unlink(missing_ok=True)
    if workdir.exists():
        shutil.rmtree(workdir)
    workdir.mkdir(parents=True)

    annotations = workdir / "native/annotations"
    distilled = workdir / "native/distilled"
    split_directory = workdir / "staging/genbank"
    workflow_logs = workdir / "logs"
    workflow_logs.mkdir()
    executions = {}
    log_sources = {}

    if cohort["state"] == "empty":
        if (
            prepared_execution.get("status") != "skipped_empty"
            or prepared_execution.get("reason") != "empty_votu_reference"
            or any(
                prepared_execution.get(key) is not None
                for key in ("command", "returncode", "tool")
            )
            or args.input.stat().st_size != 0
            or args.viral_annotations.stat().st_size != 0
        ):
            raise ValueError("invalid empty-reference preparation")

        write_empty_tables("annotate", annotations)
        write_empty_tables("distill", distilled)
        executions = {
            operation: skipped("empty_votu_reference")
            for operation in ("annotate", "distill")
        }
    else:
        if (
            prepared_execution.get("status") != "completed"
            or type(prepared_execution.get("returncode")) is not int
            or prepared_execution["returncode"] != 0
        ):
            raise ValueError("preparation did not complete successfully")
        if args.input.stat().st_size == 0:
            raise ValueError("nonempty cohort produced empty prepared FASTA")

        tool = observed_dram()
        annotations.parent.mkdir(parents=True)

        command = [
            "DRAM-v.py", "annotate",
            "-i", str(args.input.absolute()),
            "-v", str(args.viral_annotations.absolute()),
            "--output_dir", str(annotations),
            "--threads", str(args.threads),
            "--min_contig_size", str(args.min_contig_size),
            "--config_loc", str(args.config.absolute()),
        ]
        executions["annotate"] = execute("annotate", command, tool)

        annotation_counts = validate_native_tables(
            "annotate", annotations
        )
        annotation_rows = annotation_counts["annotations.tsv"]

        if annotation_rows:
            for name in ("genes.faa", "genes.gff"):
                required_file(annotations / name)

            command = [
                "DRAM-v.py", "distill",
                "-i", str(annotations / "annotations.tsv"),
                "--output_dir", str(distilled),
                "--config_loc", str(args.config.absolute()),
            ]
            executions["distill"] = execute("distill", command, tool)
        else:
            # This is a deliberate downstream empty-result skip following
            # successful annotation, not a failed-run fallback.
            write_empty_tables("distill", distilled)
            executions["distill"] = skipped("no_annotated_genes")

    for operation, directory in (
        ("annotate", annotations),
        ("distill", distilled),
    ):
        validate_native_tables(operation, directory)
        if executions[operation]["status"] == "completed":
            source = directory / NATIVE_LOG[operation]
            required_file(source)
        else:
            source = workflow_logs / NATIVE_LOG[operation]
            source.write_text(
                f"DRAM {operation} skipped: "
                f"{executions[operation]['reason']}.\n",
                encoding="utf-8",
            )
        log_sources[operation] = source

    native_genbank = [
        path for path in source_files(annotations)
        if path.relative_to(annotations).parts[0] == "genbank"
        and path.suffix == ".gbk"
    ]

    genbank_result = split_genbank(
        native_genbank,
        reference_fasta=args.reference,
        prepared_fasta=args.input,
        destination=split_directory,
    )
    table_result = annotation_summary(
        annotations / "annotations.tsv",
        distilled / "amg_summary.tsv",
        annotated_votu_ids=(
            genbank_result["summary"]["annotated_votu_ids"]
        ),
    )
    distilled_result = distillation_summary(
        distilled / "vMAG_stats.tsv",
        annotated_votu_ids=(
            genbank_result["summary"]["annotated_votu_ids"]
        ),
    )

    # Never interpret a successful nonempty annotation table without
    # corresponding GenBank records as a valid empty annotation result.
    if (
        table_result["annotation_table_gene_count"]
        and not genbank_result["summary"]["annotated_record_count"]
    ):
        raise ValueError("annotated genes lack native GenBank records")

    selected = {
        "annotate": selected_scientific_files(
            annotations, annotation=True
        ),
        "distill": selected_scientific_files(distilled),
        "genbank": source_files(split_directory),
    }
    sources = {
        "annotate": annotations,
        "distill": distilled,
        "genbank": split_directory,
    }

    artifacts = []
    for operation in ("annotate", "genbank", "distill"):
        artifacts.extend(artifact_records(
            operation, sources[operation], selected[operation]
        ))
    artifacts.append({
        "path": PROVENANCE_PATH,
        "kind": "provenance",
        "content_verified": True,
    })

    gene_callers = (
        gff_tool_evidence(annotations / "genes.gff")
        if (annotations / "genes.gff").is_file()
        else []
    )
    for operation in executions:
        executions[operation]["log"] = str(logs[operation])
        executions[operation]["log_origin"] = (
            "native"
            if executions[operation]["status"] == "completed"
            else "workflow"
        )

    # Complete all semantic validation before replacing scientific outputs.
    document = build_function_provenance(
        producer_version=args.producer_version,
        output_dir=output_dir,
        database_check=database,
        dram_config=args.config,
        viral_sequences=args.input,
        viral_annotations=args.viral_annotations,
        reference_fasta=args.reference,
        cohort_state=args.cohort_state,
        cohort=cohort,
        preparation=preparation,
        parameters={
            "annotation": {
                "threads": args.threads,
                "min_contig_size": args.min_contig_size,
            },
            "distillation": {"command": "DRAM-v.py distill"},
        },
        executions=executions,
        artifacts=artifacts,
        genbank_result=genbank_result,
        table_result=table_result,
        distilled_result=distilled_result,
        gene_callers=gene_callers,
    )

    for operation in ("annotate", "genbank", "distill"):
        publish_collection(
            sources[operation],
            destinations[operation],
            selected[operation],
        )

    publish_files(
        [
            (log_sources[operation], logs[operation])
            for operation in ("annotate", "distill")
        ],
        required_nonempty=list(log_sources.values()),
    )

    # Provenance is the final producer output, not a separate sentinel.
    write_json(provenance_path, document)
    shutil.rmtree(workdir)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in (
        "output-dir",
        "workdir",
        "input",
        "viral-annotations",
        "reference",
        "cohort-state",
        "preparation",
        "database-check",
        "config",
        "annotation-log",
        "distillation-log",
    ):
        parser.add_argument("--" + name, type=Path, required=True)

    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--min-contig-size", type=int, required=True)
    parser.add_argument("--producer-version", required=True)

    args = parser.parse_args()
    try:
        run(args)
    except (
        OSError,
        ValueError,
        RuntimeError,
        subprocess.SubprocessError,
    ) as error:
        parser.exit(1, f"ERROR: {error}\n")


if __name__ == "__main__":
    main()
