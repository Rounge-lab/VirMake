import re
from pathlib import Path
from types import SimpleNamespace
import json
import yaml

from virmake import __version__
from scripts.assembly_provenance import (
    assembly_evaluation_summary,
    provenance_summary,
    write_json,
)
from scripts.assembly_spec import (
    SUMMARY_TABLES,
    assembly_artifact_paths,
    build_assembly_spec,
)
from scripts.workflow_utils import (
    get_samples,
    get_qc_reads_loc,
    get_assembly_loc,
    paired_assembly_reads,
    read_sample_ids,
)

sample_table, SAMPLE = get_samples(config["path"]["samples"])

OUTPUT = Path(config["path"]["output"])
CONTIGS_DIR = str(OUTPUT / "contigs")
CONTIGS = str(OUTPUT / "contigs" / "{sample}_contigs.fasta")
ASSEMBLY_WORK = str(OUTPUT / "assembly" / "work")
METAQUAST = str(OUTPUT / "assembly" / "metaquast")

ASSEMBLY_QC_INPUTS = (
    [str(OUTPUT / "qc_manifest.json")] if read_sample_ids(sample_table) else []
)
VERSION_RECORD = ASSEMBLY_WORK + "/versions/{sample}.assembler.json"
METAQUAST_VERSION = ASSEMBLY_WORK + "/versions/metaquast.json"

REFSEQ_METADATA = str(OUTPUT / "database_setup" / "refseq-viral-fasta.json")
REFSEQ_CHECK = str(
    OUTPUT
    / "database_checks"
    / config["_database_invocation"]
    / "refseq-viral-fasta.json"
)


def resolved_assembly_paths(wildcards):
    return [
        str(
            get_assembly_loc(
                SimpleNamespace(sample=sample_id),
                sample_table,
                config["assembler"],
                OUTPUT,
            )
        )
        for sample_id in SAMPLE
    ]


def generated_assembly_ids():
    return [
        sample_id
        for sample_id in SAMPLE
        if not sample_table[sample_id].has_supplied_contigs
        and sample_table[sample_id].has_reads
    ]


def assembler_version_paths(wildcards):
    return [
        VERSION_RECORD.replace("{sample}", sample_id)
        for sample_id in generated_assembly_ids()
    ]


def assembly_specification(wildcards):
    return build_assembly_spec(
        list(SAMPLE),
        __version__,
        config["rule_inclusion"]["all"]["metaquast"],
    )


def assembly_verification_artifacts(wildcards):
    return [
        str(OUTPUT / path)
        for path in assembly_artifact_paths(
            config["rule_inclusion"]["all"]["metaquast"]
        )
    ]


def assembly_sample_pattern(assembler):
    """Select generated assemblies without claiming supplied contigs."""
    ids = [
        sample_id
        for sample_id, sample in sample_table.items()
        if not sample.has_supplied_contigs
        and sample.has_reads
        and config["assembler"] == assembler
    ]
    return (
        "(?:" + "|".join(re.escape(sample_id) for sample_id in ids) + ")"
        if ids
        else "(?!)"
    )


def generated_contigs(path):
    """Retention applies only to workflow-generated contigs."""
    return path if config["keep_assembly"] else temp(path)


# ASSEMBLY #

METASPADES_MEM = [120000, 240000, 480000]  # MB, one entry per attempt
METASPADES_TIME = ["6 h", "12 h", "24 h"]


def _ladder(values, attempt):
    return values[min(attempt, len(values)) - 1]


rule ASSEMBLY:
    input:
        str(OUTPUT / "assembly_manifest.json"),


rule metaSpades:
    """Publish canonical contigs, retaining no SPAdes working outputs."""
    input:
        R1=lambda w: paired_assembly_reads(
            w.sample, sample_table, config["path"]["output"]
        )[0],
        R2=lambda w: paired_assembly_reads(
            w.sample, sample_table, config["path"]["output"]
        )[1],
        provenance=config["path"]["scripts"] + "/assembly_provenance.py",
        database_check=REFSEQ_CHECK,
    output:
        contigs=generated_contigs(CONTIGS),
        version=temp(VERSION_RECORD),
    log:
        config["path"]["log"] + "/metaSpades/{sample}.log",
    benchmark:
        config["path"]["benchmark"] + "/metaSpades/{sample}.txt"
    wildcard_constraints:
        sample=assembly_sample_pattern("metaSpades"),
    conda:
        config["path"]["envs"] + "/metaSpades.yaml"
    threads: config["threads"]
    resources:
        mem_mb=lambda wc, attempt: _ladder(METASPADES_MEM, attempt),
        runtime=lambda wc, attempt: _ladder(METASPADES_TIME, attempt),
    params:
        workdir=ASSEMBLY_WORK + "/metaspades/{sample}",
        scratch=ASSEMBLY_WORK + "/metaspades_scratch/{sample}",
        parent=ASSEMBLY_WORK + "/metaspades",
        contigs_dir=CONTIGS_DIR,
    shell:
        r"""
        (
            # Retries start fresh; checkpoint/resume is not implemented.
            rm -rf -- {params.workdir:q} {params.scratch:q}
            mkdir -p {params.parent:q} {params.scratch:q} {params.contigs_dir:q}

            # SPAdes -m is expressed in GB.
            mem_gb=$(({resources.mem_mb} / 1024))
            if [ "$mem_gb" -lt 1 ]; then mem_gb=1; fi

            metaspades.py \
                -1 {input.R1:q} \
                -2 {input.R2:q} \
                -o {params.workdir:q} \
                --tmp-dir {params.scratch:q} \
                -t {threads} \
                -m "$mem_gb"

            test -s {params.workdir:q}/contigs.fasta
            mv -- {params.workdir:q}/contigs.fasta {output.contigs:q}
            test -s {output.contigs:q}

            python {input.provenance:q} tool \
                --name metaSpades \
                --output {output.version:q} \
                -- metaspades.py --version

            rm -rf -- {params.workdir:q} {params.scratch:q}
        ) >{log:q} 2>&1
        """


rule run_megahit:
    """Publish canonical contigs, retaining no MEGAHIT working outputs."""
    input:
        reads=lambda w: paired_assembly_reads(
            w.sample, sample_table, config["path"]["output"]
        ),
        provenance=config["path"]["scripts"] + "/assembly_provenance.py",
    output:
        contigs=generated_contigs(CONTIGS),
        version=temp(VERSION_RECORD),
    log:
        config["path"]["log"] + "/megahit/{sample}.log",
    benchmark:
        config["path"]["benchmark"] + "/megahit/{sample}.txt"
    wildcard_constraints:
        sample=assembly_sample_pattern("megahit"),
    conda:
        config["path"]["envs"] + "/megahit.yaml"
    threads: config["threads"]
    resources:
        mem_mb=250000,
        runtime=1440,
    params:
        workdir=ASSEMBLY_WORK + "/megahit/{sample}",
        parent=ASSEMBLY_WORK + "/megahit",
        contigs_dir=CONTIGS_DIR,
    shell:
        r"""
        (
            rm -rf -- {params.workdir:q}
            mkdir -p {params.parent:q} {params.contigs_dir:q}

            megahit \
                -1 {input.reads[0]:q} \
                -2 {input.reads[1]:q} \
                -o {params.workdir:q} \
                -t {threads} \
                -m 0.9 \
                --min-count 10 \
                --k-list 21,29,39,59,79,99,119,141

            test -s {params.workdir:q}/final.contigs.fa
            mv -- {params.workdir:q}/final.contigs.fa {output.contigs:q}
            test -s {output.contigs:q}

            python {input.provenance:q} tool \
                --name megahit \
                --output {output.version:q} \
                -- megahit --version

            rm -rf -- {params.workdir:q}
        ) >{log:q} 2>&1
        """


rule metaQUAST:
    # Evaluate resolved contigs jointly and retain only selected tables.
    input:
        contigs=[
            get_assembly_loc(
                SimpleNamespace(sample=sample),
                sample_table,
                config["assembler"],
                OUTPUT,
            )
            for sample in SAMPLE
        ],
        reference_path=str(OUTPUT / "database_setup" / "refseq-viral-fasta.path"),
        reference_metadata=REFSEQ_METADATA,
        publish=config["path"]["scripts"] + "/publish_metaquast.py",
        provenance=config["path"]["scripts"] + "/assembly_provenance.py",
        artifact_contract=config["path"]["scripts"] + "/assembly_spec.py",
    output:
        report=METAQUAST + "/report.tsv",
        summary=[METAQUAST + "/summary/" + name for name in SUMMARY_TABLES],
        version=temp(METAQUAST_VERSION),
    log:
        config["path"]["log"] + "/metaQUAST.log",
    benchmark:
        config["path"]["benchmark"] + "/metaQUAST.txt"
    conda:
        config["path"]["envs"] + "/metaQUAST.yaml"
    threads: config["threads"]
    resources:
        mem_mb=config["memory"]["enormous"],
        runtime=config["time"]["big"],
    params:
        workdir=ASSEMBLY_WORK + "/metaquast",
        labels=",".join(SAMPLE),
        min_contig=config["min_contig_size"],
        destination=METAQUAST,
    shell:
        r"""
        (
            IFS= read -r REFSEQ <{input.reference_path:q}
            test -n "$REFSEQ"

            if [ ! -f "$REFSEQ" ]; then
                echo "ERROR: configured RefSeq FASTA is missing: $REFSEQ" >&2
                echo "Rebuild the shared RefSeq installation, then rerun VirMake." >&2
                exit 1
            fi

            rm -rf -- {params.workdir:q}
            mkdir -p {params.workdir:q}

            metaquast.py {input.contigs:q} \
                -o {params.workdir:q} \
                -r "$REFSEQ" \
                --labels {params.labels:q} \
                --threads {threads} \
                --max-ref-number 0 \
                --min-contig {params.min_contig} \
                --no-icarus \
                --space-efficient

            python {input.provenance:q} tool \
                --name metaquast \
                --output {output.version:q} \
                -- metaquast.py --version

            python {input.publish:q} \
                --workdir {params.workdir:q} \
                --destination {params.destination:q}

            rm -rf -- {params.workdir:q}
        ) >{log:q} 2>&1
        """


rule write_assembly_provenance:
    input:
        sheet=config["path"]["samples"],
        contigs=resolved_assembly_paths,
        versions=assembler_version_paths,
        metaquast_version=(
            [METAQUAST_VERSION] if config["rule_inclusion"]["all"]["metaquast"] else []
        ),
        reference_metadata=(
            [REFSEQ_METADATA] if config["rule_inclusion"]["all"]["metaquast"] else []
        ),
        metaquast_report=(
            [METAQUAST + "/report.tsv"]
            if config["rule_inclusion"]["all"]["metaquast"]
            else []
        ),
        database_check=(
            [REFSEQ_CHECK] if config["rule_inclusion"]["all"]["metaquast"] else []
        ),
    output:
        provenance=str(OUTPUT / "assembly" / "provenance.json"),
    run:
        tools = {}
        for sample_id, path in zip(
            generated_assembly_ids(), input.versions, strict=True
        ):
            tools[sample_id] = json.loads(Path(path).read_text(encoding="utf-8"))
        assemblies = []
        for sample_id in SAMPLE:
            supplied = sample_table[sample_id].has_supplied_contigs
            assemblies.append(
                {
                    "sample_id": sample_id,
                    "source": "supplied" if supplied else "generated",
                    "assembler": None if supplied else tools[sample_id],
                }
            )
        metaquast = {"enabled": bool(input.metaquast_version)}
        if input.metaquast_version:
            metaquast["tool"] = json.loads(
                Path(input.metaquast_version[0]).read_text(encoding="utf-8")
            )
            metaquast["reference"] = json.loads(
                Path(input.reference_metadata[0]).read_text(encoding="utf-8")
            )
            metaquast["parameters"] = {
                "min_contig": config["min_contig_size"],
                "max_ref_number": 0,
            }
        summary = provenance_summary(assemblies, metaquast)
        summary.update(
            assembly_evaluation_summary(
                input.metaquast_report[0] if input.metaquast_report else None,
                SAMPLE,
            )
        )
        document = {
            "schema_version": "1.0",
            "assemblies": assemblies,
            "metaquast": metaquast,
            "summary": summary,
        }
        write_json(output.provenance, document)


rule write_assembly_spec:
    input:
        sheet=config["path"]["samples"],
    output:
        spec=str(OUTPUT / "assembly_spec.yaml"),
    params:
        specification=assembly_specification,
    run:
        destination = Path(output.spec)
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(
            yaml.safe_dump(params.specification, sort_keys=False),
            encoding="utf-8",
        )


rule verify_assembly:
    input:
        spec=rules.write_assembly_spec.output.spec,
        artifacts=assembly_verification_artifacts,
        contigs=resolved_assembly_paths,
        qc=ASSEMBLY_QC_INPUTS,
    output:
        manifest=str(OUTPUT / "assembly_manifest.json"),
    log:
        config["path"]["log"] + "/assembly_verification.log",
    conda:
        config["path"]["envs"] + "/coda.yaml"
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["tiny"],
    params:
        run_id=config["run_id"],
    shell:
        """
        workflow-coda verify {output.manifest:q} \
            --spec {input.spec:q} \
            --run-id {params.run_id:q} \
            --on-failure fail \
            >{log:q} 2>&1
        """
