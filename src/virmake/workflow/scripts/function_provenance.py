"""Build consolidated FUNCTION provenance inside the producer environment.

Execution evidence and artifact declarations are supplied directly by the
combined producer. No per-step provenance or inventory files are written.
"""

import re
from pathlib import Path

# Support both workflow package imports and direct producer-script imports.
if __package__:
    from .assembly_provenance import write_json
    from .function_genbank import (
        canonical_votu,
        parse_boolean,
        read_tsv,
    )
    from .function_spec import (
        PROVENANCE_PATH,
        validate_function_artifacts,
    )
else:
    from assembly_provenance import write_json
    from function_genbank import (
        canonical_votu,
        parse_boolean,
        read_tsv,
    )
    from function_spec import (
        PROVENANCE_PATH,
        validate_function_artifacts,
    )


def require_path_identity(recorded, expected, context):
    if (
        not isinstance(recorded, str)
        or not recorded
        or Path(recorded).resolve() != Path(expected).resolve()
    ):
        raise ValueError(f"{context}: path identity mismatch")


def validate_tool_evidence(tool, context):
    """Validate observed version evidence, not configured environment pins."""
    if not isinstance(tool, dict):
        raise ValueError(f"{context}: missing tool evidence")

    for key in ("name", "version", "version_output"):
        value = tool.get(key)
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"{context}: missing observed tool {key}")

    return dict(tool)


def validate_execution(operation, evidence):
    """Validate evidence captured directly by this producer."""
    if not isinstance(evidence, dict):
        raise ValueError(f"{operation}: missing execution evidence")

    status = evidence.get("status")

    if status == "completed":
        if (
            type(evidence.get("returncode")) is not int
            or evidence["returncode"] != 0
        ):
            raise ValueError(f"{operation}: unsuccessful execution")

        command = evidence.get("command")
        if (
            not isinstance(command, list)
            or len(command) < 2
            or command[:2] != ["DRAM-v.py", operation]
            or any(
                not isinstance(value, str) or not value
                for value in command
            )
        ):
            raise ValueError(f"{operation}: invalid command evidence")

        tool = validate_tool_evidence(
            evidence.get("tool"),
            operation,
        )
        if tool["name"] != "dram":
            raise ValueError(f"{operation}: unexpected tool identity")

        for key in ("started_at", "completed_at"):
            value = evidence.get(key)
            if not isinstance(value, str) or not value.strip():
                raise ValueError(f"{operation}: missing {key}")

    elif status == "skipped_empty":
        allowed_reasons = {
            "annotate": {"empty_votu_reference"},
            "distill": {
                "empty_votu_reference",
                "no_annotated_genes",
            },
        }
        if evidence.get("reason") not in allowed_reasons[operation]:
            raise ValueError(f"{operation}: invalid empty-result reason")

        if any(
            evidence.get(key) is not None
            for key in ("command", "returncode", "tool")
        ):
            raise ValueError(f"{operation}: invalid skipped execution")

    else:
        raise ValueError(
            f"{operation}: unsupported execution status: {status!r}"
        )

    return dict(evidence)


def nonnegative_integer(value, context):
    """Parse a native nonnegative integer count without rounding."""
    if not isinstance(value, str):
        raise ValueError(f"{context}: expected a count string")

    text = value.strip()
    if re.fullmatch(r"[0-9]+", text) is None:
        raise ValueError(f"{context}: invalid integer count: {value!r}")

    return int(text)


def distillation_summary(path, *, annotated_votu_ids):
    """Summarize native vMAG statistics and reject canonical-ID collisions."""
    rows = read_tsv(
        path,
        [
            "Gene count",
            "potential AMG count",
            "Transposase present",
        ],
        indexed=True,
    )

    annotated = set(annotated_votu_ids)
    seen_scaffolds = set()
    represented = set()
    gene_count = 0
    potential_amg_count = 0
    votus_with_amgs = set()
    votus_with_transposases = set()

    for row in rows:
        scaffold = row[""]
        if scaffold in seen_scaffolds:
            raise ValueError(
                f"{path}: duplicate native scaffold: {scaffold}"
            )
        seen_scaffolds.add(scaffold)

        votu = canonical_votu(scaffold)
        if votu not in annotated:
            raise ValueError(
                f"{path}: scaffold has no published GenBank vOTU: "
                f"{scaffold}"
            )

        # Multiple distinct scaffolds per vOTU are allowed here. Their native
        # counts are aggregated for the headline provenance summary.
        represented.add(votu)

        genes = nonnegative_integer(
            row["Gene count"],
            f"{path}: {scaffold}: Gene count",
        )
        amgs = nonnegative_integer(
            row["potential AMG count"],
            f"{path}: {scaffold}: potential AMG count",
        )
        if amgs > genes:
            raise ValueError(
                f"{path}: potential AMG count exceeds gene count: "
                f"{scaffold}"
            )

        gene_count += genes
        potential_amg_count += amgs

        if amgs:
            votus_with_amgs.add(votu)

        if parse_boolean(
            row["Transposase present"],
            f"{path}: {scaffold}: Transposase present",
        ):
            votus_with_transposases.add(votu)

    return {
        "viral_genome_rows": len(rows),
        "distilled_votu_count": len(represented),
        "distilled_gene_count": gene_count,
        "distilled_potential_amg_count": potential_amg_count,
        "distilled_votu_with_potential_amg_count": len(votus_with_amgs),
        "votu_with_transposase_count": len(votus_with_transposases),
    }


def gff_tool_evidence(path):
    """Extract Prodigal version evidence explicitly present in native GFF.

    This does not infer execution of RNA tools or other installed dependencies.
    """
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"missing regular native GFF: {path}")

    versions = {}
    pattern = re.compile(
        r"Prodigal(?:_v|\.v)(\d+\.\d+(?:\.\d+)*)"
    )

    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                evidence = line.rstrip("\n")
            else:
                fields = line.rstrip("\n").split("\t")
                if len(fields) != 9:
                    raise ValueError(f"{path}: invalid GFF row width")
                evidence = fields[1]

            for match in pattern.finditer(evidence):
                version = match.group(1)
                versions.setdefault(version, set()).add(evidence)

    return [
        {
            "name": "prodigal",
            "version": version,
            "evidence_source": "native genes.gff",
            "evidence": sorted(evidence),
        }
        for version, evidence in sorted(versions.items())
    ]


def build_function_provenance(
    *,
    producer_version,
    output_dir,
    database_check,
    dram_config,
    viral_sequences,
    viral_annotations,
    reference_fasta,
    cohort,
    preparation,
    parameters,
    executions,
    artifacts,
    genbank_result,
    table_result,
    distilled_result,
    gene_callers,
):
    """Build provenance using current producer results supplied in memory.

    Native paths used to calculate summaries may be in disposable scratch.
    Retained artifact paths are canonical and output-relative.
    """
    if not isinstance(producer_version, str) or not producer_version.strip():
        raise ValueError("producer_version must be non-blank")

    output_dir = Path(output_dir)
    artifacts = validate_function_artifacts(artifacts)

    if (
        not isinstance(database_check, dict)
        or database_check.get("database") != "dram"
        or database_check.get("integrity_check", {}).get("status") != "passed"
    ):
        raise ValueError("DRAM database integrity check did not pass")

    for path in (
        dram_config,
        viral_sequences,
        viral_annotations,
        reference_fasta,
    ):
        if not Path(path).is_file():
            raise ValueError(f"missing declared FUNCTION input: {path}")

    if not isinstance(cohort, dict):
        raise ValueError("missing declared cohort assessment")

    require_path_identity(
        cohort.get("inputs", {}).get("genomes"),
        reference_fasta,
        "FUNCTION reference",
    )

    if not isinstance(preparation, dict):
        raise ValueError("missing preparation evidence")

    if (
        preparation.get("schema_version") != "1.0"
        or preparation.get("operation") != "prepare"
    ):
        raise ValueError("invalid preparation evidence identity")

    preparation_inputs = preparation.get("inputs")
    preparation_outputs = preparation.get("outputs")
    preparation_execution = preparation.get("execution")
    if not all(
        isinstance(value, dict)
        for value in (
            preparation_inputs,
            preparation_outputs,
            preparation_execution,
        )
    ):
        raise ValueError("incomplete preparation evidence")

    require_path_identity(
        preparation_inputs.get("genomes"),
        reference_fasta,
        "preparation reference",
    )
    require_path_identity(
        preparation_outputs.get("dram_fasta"),
        viral_sequences,
        "prepared DRAM FASTA",
    )
    require_path_identity(
        preparation_outputs.get("viral_annotations"),
        viral_annotations,
        "prepared viral annotations",
    )

    if set(executions) != {"annotate", "distill"}:
        raise ValueError("unexpected FUNCTION execution set")

    executions = {
        operation: validate_execution(operation, evidence)
        for operation, evidence in executions.items()
    }

    summary = dict(genbank_result["summary"])

    if (
        type(cohort.get("genome_count")) is not int
        or cohort["genome_count"] != summary["reference_votu_count"]
        or preparation_inputs.get("genome_count")
        != summary["reference_votu_count"]
    ):
        raise ValueError("reference/preparation/cohort count mismatch")

    state = cohort.get("state")
    if state == "empty":
        if (
            summary["reference_votu_count"] != 0
            or summary["prepared_votu_count"] != 0
            or summary["annotated_record_count"] != 0
            or preparation_execution.get("status") != "skipped_empty"
            or preparation_execution.get("reason")
            != "empty_votu_reference"
            or any(
                preparation_execution.get(key) is not None
                for key in ("command", "returncode", "tool")
            )
            or any(
                evidence["status"] != "skipped_empty"
                or evidence["reason"] != "empty_votu_reference"
                for evidence in executions.values()
            )
        ):
            raise ValueError("invalid empty-reference execution chain")

    elif state == "nonempty":
        # Confirm the exact nonempty state spelling against cohort_state.py
        # before integration; see the implementation note below.
        if (
            summary["reference_votu_count"] == 0
            or preparation_execution.get("status") != "completed"
            or type(preparation_execution.get("returncode")) is not int
            or preparation_execution["returncode"] != 0
            or executions["annotate"]["status"] != "completed"
        ):
            raise ValueError("invalid nonempty-reference execution chain")

        prepare_tool = validate_tool_evidence(
            preparation_execution.get("tool"),
            "preparation",
        )
        if prepare_tool["name"] != "virsorter2":
            raise ValueError("unexpected preparation tool")

    else:
        raise ValueError(f"unsupported cohort state: {state!r}")

    annotation_gene_ids = set(table_result["annotation_gene_ids"])
    cds_gene_ids = set(genbank_result["cds_gene_ids"])

    # Native DRAM annotations describe protein-coding genes. Require their
    # identities to agree with CDS qualifiers when all CDS IDs are present.
    if summary["cds_features_without_gene_id"] == 0:
        if annotation_gene_ids != cds_gene_ids:
            raise ValueError(
                "annotation-table and GenBank CDS gene identifiers disagree"
            )

    if executions["distill"]["status"] == "skipped_empty":
        if annotation_gene_ids:
            raise ValueError(
                "distillation cannot be skipped with annotated genes"
            )

    summary.update({
        key: value
        for key, value in table_result.items()
        if key != "annotation_gene_ids"
    })
    summary.update(distilled_result)

    if summary["distilled_gene_count"] != summary["annotation_table_gene_count"]:
        raise ValueError(
            "vMAG statistics and annotation-table gene counts disagree"
        )

    if (
        summary["distilled_potential_amg_count"]
        != summary["potential_amg_count"]
        or summary["distilled_votu_with_potential_amg_count"]
        != summary["votu_with_potential_amg_count"]
    ):
        raise ValueError(
            "AMG summary and vMAG statistics AMG counts disagree"
        )

    artifact_votus = sorted(
        artifact["votu"]
        for artifact in artifacts
        if artifact["kind"] == "genbank"
    )
    if artifact_votus != summary["annotated_votu_ids"]:
        raise ValueError(
            "GenBank artifact declarations and annotated vOTUs disagree"
        )

    summary["retained_artifact_count"] = len(artifacts)
    summary["content_verified_artifact_count"] = sum(
        artifact["content_verified"]
        for artifact in artifacts
    )
    summary["execution_statuses"] = {
        operation: evidence["status"]
        for operation, evidence in executions.items()
    }

    tools = []
    if preparation_execution.get("status") == "completed":
        tools.append({
            **validate_tool_evidence(
                preparation_execution.get("tool"),
                "preparation",
            ),
            "operation": "prepare",
        })

    for operation, evidence in executions.items():
        if evidence["status"] == "completed":
            tools.append({
                **evidence["tool"],
                "operation": operation,
            })

    return {
        "schema_version": "1.0",
        "producer": {
            "name": "virmake",
            "version": producer_version.strip(),
        },
        "inputs": {
            "reference_fasta": str(Path(reference_fasta).absolute()),
            "viral_sequences": str(Path(viral_sequences).absolute()),
            "viral_annotations": str(Path(viral_annotations).absolute()),
            "dram_config": str(Path(dram_config).absolute()),
            "database_assessment": database_check,
            "cohort": cohort,
            "preparation": preparation,
        },
        "parameters": dict(parameters),
        "executions": executions,
        "tools": tools,
        "gene_callers": list(gene_callers),
        "artifacts": artifacts,
        "summary": summary,
        "scope": {
            "genbank_mapping": (
                "Remove only a terminal -cat_<digits> suffix and validate "
                "membership in the declared representative reference."
            ),
            "genbank_serialization": (
                "Biopython serialization of native annotated records; "
                "native sequences, identifiers, features, and qualifiers "
                "are preserved, but textual formatting may change."
            ),
            "genbank_relocations": genbank_result["source_records"],
            "limitations": [
                "Auxiliary native scientific files are retained but are "
                "not individually content-verified.",
                "Functional annotation categories overlap; their counts "
                "must not be summed into a total gene count.",
                "Missing RNA features do not establish that an RNA search "
                "executed and found no RNA.",
                "Unannotated representatives are not assigned a filtering "
                "reason unless producer evidence establishes it.",
                "Native operational logs remain under the configured "
                "log root, outside the scientific artifact manifest.",
                "Artifact validity does not establish biological quality.",
            ],
        },
    }


def write_function_provenance(destination, **kwargs):
    expected = Path(kwargs["output_dir"]) / PROVENANCE_PATH
    require_path_identity(
        str(destination),
        expected,
        "FUNCTION provenance destination",
    )
    document = build_function_provenance(**kwargs)
    write_json(destination, document)
