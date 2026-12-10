import re
from pathlib import Path
from types import SimpleNamespace

from scripts.workflow_utils import (
    get_samples,
    get_qc_reads_loc,
    get_assembly_loc,
    paired_assembly_reads,
    read_sample_ids,
)

sample_table, SAMPLE = get_samples(config["path"]["samples"])

ASSEMBLY_QC_INPUTS = (
    [config["path"]["output"] + "/qc_manifest.json"]
    if read_sample_ids(sample_table)
    else []
)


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


CONTIGS = config["path"]["output"] + "/contigs/{sample}_contigs.fasta"

# Separate from the legacy ALL cleanup root during migration.
ASSEMBLY_WORK = str(Path(config["path"]["output"]).parent / "assembly_work")

# ASSEMBLY #

METASPADES_MEM = [120000, 240000, 480000]  # MB, one entry per attempt
METASPADES_TIME = ["6 h", "12 h", "24 h"]


def _ladder(values, attempt):
    return values[min(attempt, len(values)) - 1]


rule ASSEMBLY:
    input:
        qc=ASSEMBLY_QC_INPUTS,
        contigs=[
            get_assembly_loc(
                SimpleNamespace(sample=sample),
                sample_table,
                config["assembler"],
                config["path"]["output"],
            )
            for sample in SAMPLE
        ],
        metaquast=(
            [
                config["path"]["output"]
                + "/metaQUAST/combined_reference/transposed_report.tsv"
            ]
            if config["rule_inclusion"]["all"]["metaquast"]
            else []
        ),
    output:
        config["path"]["temp"] + "/finished_ASSEMBLY",
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["tiny"],
    message:
        "[ASSEMBLY] Assembly of all samples finished"
    shell:
        """
        touch {output}
        """


rule metaSpades:
    """Publish canonical contigs, retaining no SPAdes working outputs."""
    input:
        R1=lambda w: paired_assembly_reads(
            w.sample, sample_table, config["path"]["output"]
        )[0],
        R2=lambda w: paired_assembly_reads(
            w.sample, sample_table, config["path"]["output"]
        )[1],
    output:
        contigs=generated_contigs(CONTIGS),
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
        contigs_dir=config["path"]["output"] + "/contigs",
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
            cp -- {params.workdir:q}/contigs.fasta {output.contigs:q}
            test -s {output.contigs:q}

            rm -rf -- {params.workdir:q} {params.scratch:q}
        ) >{log:q} 2>&1
        """


rule run_megahit:
    """Publish canonical contigs, retaining no MEGAHIT working outputs."""
    input:
        reads=lambda w: paired_assembly_reads(
            w.sample, sample_table, config["path"]["output"]
        ),
    output:
        contigs=generated_contigs(CONTIGS),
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
        contigs_dir=config["path"]["output"] + "/contigs",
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
            cp -- {params.workdir:q}/final.contigs.fa {output.contigs:q}
            test -s {output.contigs:q}

            rm -rf -- {params.workdir:q}
        ) >{log:q} 2>&1
        """


rule get_contigs_for_metaquast:
    input:
        contigs=lambda w: get_assembly_loc(
            w, sample_table, config["assembler"], config["path"]["output"]
        ),
    output:
        contigs=temp(config["path"]["output"] + "/assembly/tmp/{sample}.fasta"),
    shell:
        "cp {input.contigs:q} {output.contigs:q}"


rule metaQUAST:
    """
    Performs quality control on all assembled contigs
    with the reference database RefSeq Viral
    """
    input:
        contigs=expand(
            config["path"]["output"] + "/assembly/tmp/{sample}.fasta",
            sample=SAMPLE,
        ),
        reference_path=(
            config["path"]["output"] + "/database_setup/refseq-viral-fasta.path"
        ),
    output:
        dir=directory(config["path"]["output"] + "/metaQUAST/"),
        report=config["path"]["output"] + "/metaQUAST/report.html",
        transposed_report=config["path"]["output"]
        + "/metaQUAST/combined_reference/transposed_report.tsv",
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
        min_contig=config["min_contig_size"],
    shell:
        r"""
        (
            IFS= read -r REFSEQ <{input.reference_path:q}
            test -n "$REFSEQ"

            if [ ! -f "$REFSEQ" ]; then
                echo "ERROR: configured RefSeq FASTA is missing: $REFSEQ" >&2
                echo "Run virmake db for this run directory to restore it." >&2
                exit 1
            fi

            mkdir -p {output.dir:q}

            metaquast.py {input.contigs:q} -o {output.dir:q} \
                -r "$REFSEQ" --threads {threads} --max-ref-number 0 \
                --min-contig {params.min_contig} \
                --no-icarus --space-efficient
        ) >{log:q} 2>&1
        """
