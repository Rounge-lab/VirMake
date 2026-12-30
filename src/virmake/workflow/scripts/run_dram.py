"""Run DRAM in owned scratch and publish scientific collections.

Collection publication uses staged directory replacement with backup/rollback.
Collection, operational log, and inventory publication are not one transaction.
Failed attempts retain execution scratch and do not publish completion evidence.
File symlinks are materialized; directory symlinks are rejected.
"""

import argparse
import csv
import os
import json
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

from assembly_provenance import tool_record, write_json
from publish_identification import publish_files
from publish_mapping import check_ancestors, validate_protected_inputs


REQUIRED_FILES = {
    "annotate": (
        "annotations.tsv",
        "genes.faa",
        "genes.gff",
    ),
    "distill": (
        "amg_summary.tsv",
        "vMAG_stats.tsv",
        "product.html",
    ),
}

REQUIRED_COLUMNS = {
    "annotations.tsv": (
        "fasta",
        "scaffold",
        "gene_position",
        "start_position",
        "end_position",
        "auxiliary_score",
        "amg_flags",
    ),
    "amg_summary.tsv": (
        "gene",
        "gene_id",
        "scaffold",
        "auxiliary_score",
        "amg_flags",
        "potential_amg",
    ),
    "vMAG_stats.tsv": (
        "Gene count",
        "Strand switches",
        "potential AMG count",
        "Transposase present",
        "Possible Non-Viral Contig",
    ),
}

NATIVE_LOG = {
    "annotate": "annotate.log",
    "distill": "distill.log",
}

EMPTY_TABLE_HEADERS = {
    "annotate": {
        "annotations.tsv": (
            "",
            "fasta",
            "scaffold",
            "gene_position",
            "start_position",
            "end_position",
            "strandedness",
            "rank",
            "ko_id",
            "kegg_hit",
            "viral_id",
            "viral_hit",
            "viral_RBH",
            "viral_identity",
            "viral_bitScore",
            "viral_eVal",
            "pfam_hits",
            "vogdb_id",
            "vogdb_hits",
            "vogdb_categories",
            "heme_regulatory_motif_count",
            "virsorter_category",
            "auxiliary_score",
            "is_transposon",
            "amg_flags",
        ),
    },
    "distill": {
        # Workflow-owned empty contract; not a claimed native export.
        "amg_summary.tsv": (
            "gene",
            "gene_id",
            "scaffold",
            "auxiliary_score",
            "amg_flags",
            "potential_amg",
        ),
        "vMAG_stats.tsv": (
            "",
            "VIRSorter category",
            "Circular",
            "Prophage",
            "Gene count",
            "Strand switches",
            "potential AMG count",
            "Transposase present",
            "Possible Non-Viral Contig",
            "Viral hypothetical genes",
            "Viral genes with host benefits",
            "Viral structure genes",
            "Viral replication genes",
            "Viral genes with unknown function",
        ),
    },
}


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def validate_table(path, required_columns, *, indexed=False):
    """Validate native TSV structure without rewriting its serialization."""
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if not header or len(header) != len(set(header)):
            raise ValueError(f"{path}: missing or duplicate column names")

        if indexed:
            # DRAM's native unnamed index is intentional.
            if header[0] != "" or any(not name for name in header[1:]):
                raise ValueError(f"{path}: invalid native indexed header")
        elif any(not name for name in header):
            raise ValueError(f"{path}: empty column name")

        if not set(required_columns).issubset(header):
            raise ValueError(f"{path}: missing required columns")

        count = 0
        for row in reader:
            if len(row) != len(header):
                raise ValueError(f"{path}:{reader.line_num}: invalid row width")
            if indexed and not row[0]:
                raise ValueError(f"{path}:{reader.line_num}: empty index")
            count += 1

    return count


def source_files(root):
    """Inspect only this attempt's native output, never retained output state."""
    files = []
    for directory, directories, filenames in os.walk(root, followlinks=False):
        directory = Path(directory)
        for name in directories:
            child = directory / name
            if child.is_symlink():
                raise ValueError(f"native directory symlink is unsupported: {child}")

        for name in filenames:
            path = directory / name
            if not path.is_file():
                raise ValueError(f"native output is not a regular file: {path}")
            files.append(path)

    return sorted(files, key=lambda path: path.relative_to(root).as_posix())


def validate_paths(workdir, collection, inventory, native_log, inputs):
    """Reject cleanup/publication overlap and unsafe destination geometry."""
    for path in (workdir, collection, inventory, native_log):
        check_ancestors(path)
        if path.is_symlink():
            raise ValueError(f"symlink destination is unsupported: {path}")

    for path in (workdir, collection):
        if path.exists() and not path.is_dir():
            raise ValueError(f"expected directory: {path}")

    for path in (inventory, native_log):
        if path.exists() and not path.is_file():
            raise ValueError(f"expected file: {path}")

    resolved = [path.resolve() for path in (
        workdir, collection, inventory, native_log
    )]
    for index, first in enumerate(resolved):
        for second in resolved[index + 1:]:
            if (
                first == second
                or first in second.parents
                or second in first.parents
            ):
                raise ValueError("scratch/publication paths overlap")

    validate_protected_inputs(
        workdir,
        [collection, inventory, native_log],
        inputs,
    )
    for path in inputs:
        if not path.is_file():
            raise ValueError(f"missing declared DRAM input: {path}")


def publish_collection(source, destination, files):
    """Replace the complete producer-owned collection with a fresh staged tree.

    Old contents are not used to determine the new scientific inventory.
    Existing historical files, including old native logs, are removed with
    the old collection after successful replacement.
    """
    destination.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(
        dir=destination.parent,
        prefix=f".{destination.name}.publish.",
    ))
    backup = None
    installed = False

    try:
        for path in files:
            relative = path.relative_to(source)
            target = staging / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            # copyfile follows file symlinks, avoiding retained scratch links.
            shutil.copyfile(path, target)

        if destination.exists():
            # Reject directory symlinks anywhere in the collection being
            # replaced, including historical output.
            for directory, directories, _ in os.walk(
                destination, followlinks=False
            ):
                for name in directories:
                    child = Path(directory) / name
                    if child.is_symlink():
                        raise ValueError(
                            f"retained directory symlink is unsupported: {child}"
                        )

            backup = Path(tempfile.mkdtemp(
                dir=destination.parent,
                prefix=f".{destination.name}.previous.",
            ))
            backup.rmdir()
            os.replace(destination, backup)

        try:
            os.replace(staging, destination)
            installed = True
        except BaseException:
            if backup is not None:
                os.replace(backup, destination)
                backup = None
            raise

        if backup is not None:
            shutil.rmtree(backup)
            backup = None
    finally:
        if not installed and staging.exists():
            shutil.rmtree(staging)
        # A backup surviving failed old-collection cleanup is deliberately
        # retained rather than destroyed in a failure handler.


def read_upstream_execution(path, operation, input_path, viral_annotations=None):
    document = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(document, dict):
        raise ValueError(f"{path}: expected upstream evidence object")

    expected_operation = "prepare" if operation == "annotate" else "annotate"
    if (
        document.get("schema_version") != "1.0"
        or document.get("operation") != expected_operation
    ):
        raise ValueError(f"{path}: unexpected upstream evidence identity")

    execution = document.get("execution")
    if not isinstance(execution, dict):
        raise ValueError(f"{path}: missing upstream execution")

    status = execution.get("status")
    if status == "completed":
        if (
            type(execution.get("returncode")) is not int
            or execution["returncode"] != 0
        ):
            raise ValueError(f"{path}: unsuccessful upstream execution")
    elif status == "skipped_empty":
        if (
            execution.get("reason") != "empty_votu_reference"
            or execution.get("command") is not None
            or execution.get("returncode") is not None
            or execution.get("tool") is not None
        ):
            raise ValueError(f"{path}: invalid upstream skip evidence")
    else:
        raise ValueError(f"{path}: unsupported upstream status")

    if operation == "annotate":
        outputs = document.get("outputs")
        if not isinstance(outputs, dict):
            raise ValueError(f"{path}: missing preparation outputs")

        expected_outputs = {
            "dram_fasta": input_path,
            "viral_annotations": viral_annotations,
        }
        for key, expected in expected_outputs.items():
            recorded = outputs.get(key)
            if (
                not isinstance(recorded, str)
                or not recorded
                or Path(recorded).resolve() != expected.resolve()
            ):
                raise ValueError(f"{path}: preparation input identity mismatch")
    else:
        collection = document.get("collection")
        if (
            not isinstance(collection, str)
            or not collection
            or (Path(collection) / "annotations.tsv").resolve()
            != input_path.resolve()
        ):
            raise ValueError(f"{path}: annotation input identity mismatch")

    return execution


def publish_skipped(
    args,
    workdir,
    collection,
    inventory,
    native_log,
    upstream,
):
    native = workdir / "native"
    native.mkdir()

    scientific_files = []
    table_rows = {}

    for name, header in EMPTY_TABLE_HEADERS[args.operation].items():
        path = native / name
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(
                handle,
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writerow(header)

        scientific_files.append(path)
        table_rows[name] = validate_table(
            path,
            REQUIRED_COLUMNS[name],
            indexed=name in {"annotations.tsv", "vMAG_stats.tsv"},
        )

    records = [
        {
            "path": path.relative_to(native).as_posix(),
            "size_bytes": path.stat().st_size,
        }
        for path in scientific_files
    ]

    publish_collection(native, collection, scientific_files)

    # Operational workflow message, not a native DRAM log.
    source_log = workdir / "skipped.log"
    source_log.write_text(
        "DRAM execution skipped: empty selected-vOTU reference.\n",
        encoding="utf-8",
    )
    publish_files(
        [(source_log, native_log)],
        required_nonempty=[source_log],
    )

    write_json(inventory, {
        "schema_version": "1.0",
        "operation": args.operation,
        "collection": str(collection),
        "files": records,
        "tables": table_rows,
        "native_log": str(native_log),
        "execution": {
            "status": "skipped_empty",
            "reason": "empty_votu_reference",
            "command": None,
            "returncode": None,
            "tool": None,
            "upstream": {
                "record": str(args.upstream_execution.absolute()),
                "status": upstream["status"],
            },
        },
        "publication": {
            "stale_artifact_policy": "replace_complete_producer_collection",
            "serialization": "workflow-owned header-only contract tables",
            "log_origin": "workflow",
            "file_symlinks": "materialized",
            "directory_symlinks": "rejected",
            "transaction_scope": (
                "staged collection replacement with backup/rollback; "
                "log and evidence published separately"
            ),
        },
    })

    # Failures retain scratch; cleanup occurs only after success.
    shutil.rmtree(workdir)


def run(args):
    workdir = args.workdir.absolute()
    collection = args.collection.absolute()
    inventory = args.inventory.absolute()
    native_log = args.native_log.absolute()
    inputs = [args.input.absolute(), args.config.absolute()]
    if args.operation == "annotate":
        inputs.append(args.viral_annotations.absolute())

    inputs.append(args.upstream_execution.absolute())
    validate_paths(workdir, collection, inventory, native_log, inputs)

    # Invalidate prior completion evidence before starting a new attempt.
    inventory.unlink(missing_ok=True)

    if workdir.exists():
        shutil.rmtree(workdir)
    workdir.mkdir(parents=True)

    upstream = read_upstream_execution(
        args.upstream_execution.absolute(),
        args.operation,
        args.input.absolute(),
        (
            args.viral_annotations.absolute()
            if args.operation == "annotate"
            else None
        ),
    )

    if upstream["status"] == "skipped_empty":
        if args.operation == "annotate":
            if (
                args.input.stat().st_size != 0
                or args.viral_annotations.stat().st_size != 0
            ):
                raise ValueError(
                    "skipped preparation must publish empty operational inputs"
                )
        else:
            input_rows = validate_table(
                args.input.absolute(),
                REQUIRED_COLUMNS["annotations.tsv"],
                indexed=True,
            )
            if input_rows != 0:
                raise ValueError(
                    "skipped annotation evidence has nonempty annotation input"
                )

        publish_skipped(
            args,
            workdir,
            collection,
            inventory,
            native_log,
            upstream,
        )
        return

    native = workdir / "native"
    command = [
        "DRAM-v.py",
        args.operation,
        "-i", str(inputs[0]),
    ]
    if args.operation == "annotate":
        if inputs[0].stat().st_size == 0:
            raise ValueError("DRAM annotation does not support empty FASTA input")
        command.extend([
            "-v", str(args.viral_annotations.absolute()),
        ])
    else:
        input_rows = validate_table(
            inputs[0],
            REQUIRED_COLUMNS["annotations.tsv"],
            indexed=True,
        )
        if input_rows == 0:
            raise ValueError(
                "DRAM distillation does not support empty annotation input"
            )

    command.extend(["--output_dir", str(native)])
    if args.operation == "annotate":
        command.extend([
            "--threads", str(args.threads),
            "--min_contig_size", str(args.min_contig_size),
        ])
    command.extend(["--config_loc", str(args.config.absolute())])

    # This Conda installation exposes neither Python distribution metadata
    # for "dram" nor a DRAM-v.py --version option. Read the installed package
    # record from the environment running this script.
    tool = tool_record(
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
    raise SystemExit(
        f"Expected one installed Conda package record for dram; "
        f"found {len(records)} in {sys.prefix}"
    )

record = records[0]
version = record.get("version")
build = record.get("build")
if not isinstance(version, str) or not version.strip():
    raise SystemExit("Installed dram package record has no valid version")

print(f"DRAM {version} (conda build {build})")
""",
        ],
    )

    started_at = utc_now()
    result = subprocess.run(command, check=False)
    if result.returncode != 0:
        raise RuntimeError(
            f"DRAM {args.operation} failed with return code {result.returncode}"
        )
    completed_at = utc_now()

    if native.is_symlink() or not native.is_dir():
        raise ValueError(f"missing native DRAM output directory: {native}")

    files = source_files(native)
    for name in REQUIRED_FILES[args.operation]:
        path = native / name
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"missing or empty required DRAM output: {path}")

    table_rows = {}
    for name in REQUIRED_FILES[args.operation]:
        if name in REQUIRED_COLUMNS:
            table_rows[name] = validate_table(
                native / name,
                REQUIRED_COLUMNS[name],
                indexed=name in {"annotations.tsv", "vMAG_stats.tsv"},
            )

    if args.operation == "annotate":
        genbank = [
            path for path in files
            if path.relative_to(native).parts[0] == "genbank"
            and path.suffix == ".gbk"
            and path.stat().st_size > 0
        ]
        if not genbank:
            raise ValueError("DRAM annotation lacks a nonempty GenBank output")

    source_log = native / NATIVE_LOG[args.operation]
    if not source_log.is_file() or source_log.stat().st_size == 0:
        raise ValueError(f"missing native DRAM log: {source_log}")

    # Preserve the native scientific collection, excluding logging and
    # Snakemake bookkeeping. Optional RNA tables are included when produced.
    scientific_files = [
        path for path in files
        if path != source_log
        and path.name != ".snakemake_timestamp"
    ]
    records = [
        {
            "path": path.relative_to(native).as_posix(),
            "size_bytes": path.stat().st_size,
        }
        for path in scientific_files
    ]

    publish_collection(native, collection, scientific_files)
    publish_files(
        [(source_log, native_log)],
        required_nonempty=[source_log],
    )

    # Write completion evidence only after both publications succeed.
    write_json(inventory, {
        "schema_version": "1.0",
        "operation": args.operation,
        "collection": str(collection),
        "files": records,
        "tables": table_rows,
        "native_log": str(native_log),
        "execution": {
            "status": "completed",
            "returncode": result.returncode,
            "command": command,
            "tool": tool,
            "started_at": started_at,
            "completed_at": completed_at,
            "upstream": {
                "record": str(args.upstream_execution.absolute()),
                "status": upstream["status"],
            },
        },
        "publication": {
            "stale_artifact_policy": "replace_complete_producer_collection",
            "file_symlinks": "materialized",
            "directory_symlinks": "rejected",
            "transaction_scope": (
                "staged collection replacement with backup/rollback; "
                "log and evidence published separately"
            ),
        },
    })

    # No finally cleanup: failures retain this attempt's execution scratch.
    shutil.rmtree(workdir)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("annotate", "distill"))
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--viral-annotations", type=Path)
    parser.add_argument("--threads", type=int)
    parser.add_argument("--min-contig-size", type=int)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--collection", type=Path, required=True)
    parser.add_argument("--inventory", type=Path, required=True)
    parser.add_argument("--native-log", type=Path, required=True)
    parser.add_argument(
        "--upstream-execution",
        type=Path,
        required=True,
    )
    args = parser.parse_args()

    if args.operation == "annotate" and (
        args.viral_annotations is None
        or args.threads is None
        or args.min_contig_size is None
    ):
        parser.error(
            "annotate requires --viral-annotations, --threads, "
            "and --min-contig-size"
        )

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
