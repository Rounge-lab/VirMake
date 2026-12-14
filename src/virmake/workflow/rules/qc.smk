# Declaration-based QC producers and strict artifact verification.

import re
from pathlib import Path

import yaml

from virmake import __version__
from scripts.qc_provenance import write_qc_provenance
from scripts.qc_spec import build_qc_spec, qc_artifact_paths
from scripts.workflow_utils import load_samples, resolved_qc_reads

samples, SAMPLE = load_samples(config["path"]["samples"])

OUTPUT = Path(config["path"]["output"])
READS = str(OUTPUT / "reads" / "reads_qc")
FASTP = str(OUTPUT / "qc" / "fastp")
FASTQC = str(OUTPUT / "qc" / "fastqc")
QC_WORK = str(OUTPUT / "qc" / "work")

RAW_SINGLE = [
    sample_id
    for sample_id, sample in samples.items()
    if sample.requires_trimming and sample.read_type == "short" and not sample.is_paired
]
RAW_PAIRED = [
    sample_id
    for sample_id, sample in samples.items()
    if sample.requires_trimming and sample.read_type == "short" and sample.is_paired
]


def sample_pattern(ids):
    # A never-matching expression keeps rules with empty selections inactive.
    return "(?:" + "|".join(re.escape(value) for value in ids) + ")" if ids else "(?!)"


def generated_reads(path):
    return path if config["keep_qc_reads"] else temp(path)


def qc_spec():
    # Called only for selected QC jobs: unsupported reads do not block
    # unrelated targets simply because this module is imported.
    return build_qc_spec(tuple(samples.values()), __version__)


def qc_artifacts(wildcards):
    return [str(OUTPUT / path) for path in qc_artifact_paths(tuple(samples.values()))]


def fastqc_read(wildcards):
    paths = resolved_qc_reads(wildcards.sample, samples, OUTPUT)
    mate = int(wildcards.mate)
    if mate > len(paths):
        raise ValueError(f"sample {wildcards.sample!r} has no mate {wildcards.mate}")
    return paths[mate - 1]


rule QC:
    input:
        str(OUTPUT / "qc_manifest.json"),


rule fastp_se:
    input:
        R1=lambda w: str(samples[w.sample].r1),
    output:
        R1=generated_reads(READS + "/{sample}_1.fastq.gz"),
        json=FASTP + "/{sample}.json",
    log:
        config["path"]["log"] + "/fastp/{sample}.log",
    benchmark:
        config["path"]["benchmark"] + "/fastp/{sample}.txt"
    wildcard_constraints:
        sample=sample_pattern(RAW_SINGLE),
    conda:
        config["path"]["envs"] + "/fastp.yaml"
    threads: 4
    resources:
        mem_mb=config["memory"]["tiny"],
        runtime=config["time"]["small"],
    params:
        workdir=QC_WORK + "/fastp/{sample}",
    shell:
        r"""
        (
            rm -rf -- {params.workdir:q}
            mkdir -p {params.workdir:q}

            fastp \
                --in1 {input.R1:q} \
                --out1 {params.workdir:q}/reads_1.fastq.gz \
                --json {params.workdir:q}/fastp.json \
                --html {params.workdir:q}/fastp.html \
                --thread {threads}

            test -s {params.workdir:q}/fastp.json

            mkdir -p "$(dirname {output.R1:q})" \
                "$(dirname {output.json:q})"

            mv -- {params.workdir:q}/reads_1.fastq.gz {output.R1:q}
            mv -- {params.workdir:q}/fastp.json {output.json:q}

            rm -rf -- {params.workdir:q}
        ) >{log:q} 2>&1
        """


rule fastp_pe:
    input:
        R1=lambda w: str(samples[w.sample].r1),
        R2=lambda w: str(samples[w.sample].r2),
    output:
        R1=generated_reads(READS + "/{sample}_1.fastq.gz"),
        R2=generated_reads(READS + "/{sample}_2.fastq.gz"),
        json=FASTP + "/{sample}.json",
    log:
        config["path"]["log"] + "/fastp/{sample}.log",
    benchmark:
        config["path"]["benchmark"] + "/fastp/{sample}.txt"
    wildcard_constraints:
        sample=sample_pattern(RAW_PAIRED),
    conda:
        config["path"]["envs"] + "/fastp.yaml"
    threads: 4
    resources:
        mem_mb=config["memory"]["tiny"],
        runtime=config["time"]["small"],
    params:
        workdir=QC_WORK + "/fastp/{sample}",
    shell:
        r"""
        (
            rm -rf -- {params.workdir:q}
            mkdir -p {params.workdir:q}

            fastp \
                --in1 {input.R1:q} \
                --in2 {input.R2:q} \
                --out1 {params.workdir:q}/reads_1.fastq.gz \
                --out2 {params.workdir:q}/reads_2.fastq.gz \
                --json {params.workdir:q}/fastp.json \
                --html {params.workdir:q}/fastp.html \
                --thread {threads}

            test -s {params.workdir:q}/fastp.json

            mkdir -p "$(dirname {output.R1:q})" \
                "$(dirname {output.R2:q})" \
                "$(dirname {output.json:q})"

            mv -- {params.workdir:q}/reads_1.fastq.gz {output.R1:q}
            mv -- {params.workdir:q}/reads_2.fastq.gz {output.R2:q}
            mv -- {params.workdir:q}/fastp.json {output.json:q}

            rm -rf -- {params.workdir:q}
        ) >{log:q} 2>&1
        """


rule fastqc:
    """Run FastQC and publish only the extracted verification artifact."""
    input:
        reads=fastqc_read,
        extract=config["path"]["scripts"] + "/fastqc.py",
    output:
        data=FASTQC + "/{sample}_{mate}_fastqc_data.txt",
    log:
        config["path"]["log"] + "/fastqc/{sample}_{mate}.log",
    benchmark:
        config["path"]["benchmark"] + "/fastqc/{sample}_{mate}.txt"
    wildcard_constraints:
        sample=sample_pattern(
            [
                sample_id
                for sample_id, sample in samples.items()
                if sample.has_reads and sample.read_type == "short"
            ]
        ),
        mate="[12]",
    conda:
        config["path"]["envs"] + "/fastqc.yaml"
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["normal"],
    params:
        workdir=QC_WORK + "/fastqc/{sample}_{mate}",
        stem="{sample}_{mate}",
    shell:
        r"""
        (
            rm -rf -- {params.workdir:q}
            mkdir -p {params.workdir:q}

            # Use an absolute target: relative input paths would otherwise
            # resolve relative to the symlink's working directory.
            SOURCE=$(readlink -f -- {input.reads:q})
            test -f "$SOURCE"

            case {input.reads:q} in
                *.gz) EXTENSION=fastq.gz ;;
                *) EXTENSION=fastq ;;
            esac

            STAGED={params.workdir:q}/{params.stem:q}."$EXTENSION"
            ln -s -- "$SOURCE" "$STAGED"

            fastqc "$STAGED" \
                --outdir {params.workdir:q} \
                --threads {threads}

            test -s {params.workdir:q}/{params.stem:q}_fastqc.zip

            python {input.extract:q} \
                {params.workdir:q}/{params.stem:q}_fastqc.zip \
                {params.workdir:q}/fastqc_data.txt

            test -s {params.workdir:q}/fastqc_data.txt

            mkdir -p "$(dirname {output.data:q})"
            mv -- {params.workdir:q}/fastqc_data.txt {output.data:q}

            rm -rf -- {params.workdir:q}
        ) >{log:q} 2>&1
        """


rule write_qc_spec:
    input:
        sheet=config["path"]["samples"],
    output:
        spec=str(OUTPUT / "qc_spec.yaml"),
    params:
        specification=lambda w: qc_spec(),
    run:
        destination = Path(output.spec)
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(
            yaml.safe_dump(params.specification, sort_keys=False),
            encoding="utf-8",
        )


rule write_qc_provenance:
    input:
        sheet=config["path"]["samples"],
        artifacts=qc_artifacts,
    output:
        provenance=str(OUTPUT / "qc" / "provenance.json"),
    run:
        write_qc_provenance(
            output.provenance,
            tuple(samples.values()),
            OUTPUT,
        )


rule verify_qc:
    input:
        spec=rules.write_qc_spec.output.spec,
        artifacts=qc_artifacts,
        provenance=rules.write_qc_provenance.output.provenance,
    output:
        manifest=str(OUTPUT / "qc_manifest.json"),
    log:
        config["path"]["log"] + "/qc_verification.log",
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
