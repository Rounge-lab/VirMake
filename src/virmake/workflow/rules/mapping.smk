from pathlib import Path
import re
import shlex
import yaml

from virmake import __version__
from scripts.cohort_state import read_cohort_state
from scripts.workflow_utils import (
    get_samples,
    read_sample_ids,
    resolved_qc_reads,
)
from scripts.get_sample_stats import process_abundance_data
from scripts.mapping_spec import build_mapping_spec, mapping_artifact_paths
from scripts.mapping_provenance import write_mapping_provenance

sample_table, ALL_SAMPLE = get_samples(config["path"]["samples"])
SAMPLE = read_sample_ids(sample_table)
MAPPING_OUTPUT = Path(config["path"]["output"])


def mapping_arguments(wildcards, input):
    reads = list(input.reads)
    if len(reads) == 1:
        return "-U " + shlex.quote(reads[0])
    if len(reads) == 2:
        return "-1 " + shlex.quote(reads[0]) + " -2 " + shlex.quote(reads[1])
    raise ValueError(f"sample {wildcards.sample!r}: mapping requires one or two mates")


def mapping_cohort():
    job = checkpoints.describe_votu_cohort.get()
    return read_cohort_state(job.output.state)


def coverage_stats_inputs(wildcards):
    if mapping_cohort()["state"] == "empty":
        return []
    return expand(
        config["path"]["output"]
        + "/mapping/pileup/{sample}/postfilter_coverage_stats.txt",
        sample=SAMPLE,
    )


def coverage_binned_inputs(wildcards):
    if mapping_cohort()["state"] == "empty":
        return []
    return expand(
        config["path"]["output"]
        + "/mapping/pileup/{sample}/postfilter_coverage_binned.txt",
        sample=SAMPLE,
    )


def mapping_dependencies(wildcards):
    empty = mapping_cohort()["state"] == "empty"
    return [
        str(MAPPING_OUTPUT / path)
        for path in mapping_artifact_paths(SAMPLE, empty_reference=empty)
    ]


def mapping_provenance_dependencies(wildcards):
    return [
        path
        for path in mapping_dependencies(wildcards)
        if path != str(MAPPING_OUTPUT / "mapping/provenance.json")
    ]


def mapping_index_inputs(wildcards):
    if mapping_cohort()["state"] == "empty":
        return []
    return [str(MAPPING_OUTPUT / "mapping/index")]


def mapping_evidence_inputs(kind, tool):
    def inputs(wildcards):
        if mapping_cohort()["state"] == "empty":
            return []
        return [
            str(MAPPING_OUTPUT / f"mapping/work/versions/{kind}/{sample}.{tool}.json")
            for sample in SAMPLE
        ]

    return inputs


def optional_instrain_dependencies(wildcards):
    if not config["rule_inclusion"]["all"]["instrain"]:
        return []
    return [rules.instrain_compare.output.collection]


# MAPPING
checkpoint describe_votu_cohort:
    """Publish explicit reference state for downstream dependency selection."""
    input:
        genomes=str(MAPPING_OUTPUT / "identification/galah/vOTUs.fasta"),
        helper=config["path"]["scripts"] + "/cohort_state.py",
        json_writer=config["path"]["scripts"] + "/assembly_provenance.py",
    output:
        state=str(MAPPING_OUTPUT / "identification/galah/cohort_state.json"),
    conda:
        config["path"]["envs"] + "/galah.yaml"
    threads: 1
    shell:
        """
        python {input.helper:q} \
            --genomes {input.genomes:q} \
            --output {output.state:q}
        """


rule MAPPING:
    input:
        str(MAPPING_OUTPUT / "mapping_manifest.json"),
        optional_instrain_dependencies,


rule write_mapping_spec:
    input:
        samples=config["path"]["samples"],
        contract=config["path"]["scripts"] + "/mapping_spec.py",
        exporter=config["path"]["scripts"] + "/mapping_abundance.py",
    output:
        spec=str(MAPPING_OUTPUT / "mapping_spec.yaml"),
    run:
        destination = Path(output.spec)
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(
            yaml.safe_dump(
                build_mapping_spec(SAMPLE, __version__),
                sort_keys=False,
            ),
            encoding="utf-8",
        )


rule verify_mapping:
    input:
        spec=rules.write_mapping_spec.output.spec,
        retained=mapping_dependencies,
        identification=str(MAPPING_OUTPUT / "identification_manifest.json"),
        taxonomy=str(MAPPING_OUTPUT / "taxonomy_manifest.json"),
        verifier=config["path"]["scripts"] + "/verify_stage.py",
    output:
        manifest=str(MAPPING_OUTPUT / "mapping_manifest.json"),
    log:
        config["path"]["log"] + "/mapping_verification.log",
    conda:
        config["path"]["envs"] + "/coda.yaml"
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["tiny"],
    params:
        run_id=config["run_id"],
    shell:
        r"""
        set -euo pipefail

        python -u {input.verifier:q} \
            --manifest {output.manifest:q} \
            --spec {input.spec:q} \
            --run-id {params.run_id:q} \
            >{log:q} 2>&1
        """


rule export_mapping_taxonomy_abundance:
    input:
        abundance=config["path"]["output"] + "/mapping/rel_abundance_table.tsv",
        taxonomy=(config["path"]["output"] + "/taxonomy/vcontact3/vOTU_assignments.csv"),
        taxonomy_manifest=config["path"]["output"] + "/taxonomy_manifest.json",
        helper=config["path"]["scripts"] + "/mapping_abundance.py",
    output:
        profile=config["path"]["output"] + "/mapping/abundance/{sample}.taxonomy.tsv",
    conda:
        config["path"]["envs"] + "/coda.yaml"
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["tiny"],
    script:
        config["path"]["scripts"] + "/mapping_abundance.py"


rule build_index:
    """
    Builds and publishes a validated Bowtie2 index.
    """
    input:
        genomes=config["path"]["output"] + "/identification/galah/vOTUs.fasta",
        runner=config["path"]["scripts"] + "/run_mapping_index.py",
        validator=config["path"]["scripts"] + "/mapping_validation.py",
        tool_provenance=config["path"]["scripts"] + "/assembly_provenance.py",
    output:
        index_dir=directory(config["path"]["output"] + "/mapping/index"),
    log:
        config["path"]["log"] + "/bowtie2_build_index.log",
    benchmark:
        config["path"]["benchmark"] + "/build_index.txt"
    conda:
        config["path"]["envs"] + "/bowtie2.yaml"
    threads: 4
    resources:
        mem_mb=config["memory"]["tiny"],
        runtime=config["time"]["tiny"],
    params:
        output_root=str(MAPPING_OUTPUT),
        producer_version=__version__,
    message:
        "[build_index] Building index for mapping..."
    shell:
        r"""
        set -euo pipefail
        python {input.runner:q} \
            --output {params.output_root:q} \
            --genomes {input.genomes:q} \
            --threads {threads} \
            --producer-version {params.producer_version:q} \
            >{log:q} 2>&1
        """


rule read_mapping:
    """
    Maps reads in owned scratch and publishes a validated temporary BAM.
    """
    input:
        reads=lambda w: resolved_qc_reads(
            w.sample, sample_table, config["path"]["output"]
        ),
        index_dir=rules.build_index.output.index_dir,
        publisher=config["path"]["scripts"] + "/publish_mapping.py",
        shared_publisher=config["path"]["scripts"] + "/publish_identification.py",
        validator=config["path"]["scripts"] + "/mapping_validation.py",
        tool_provenance=config["path"]["scripts"] + "/assembly_provenance.py",
    output:
        bam=temp(config["path"]["output"] + "/mapping/work/bam_inputs/{sample}.map.bam"),
        bowtie2_version=temp(
            config["path"]["output"]
            + "/mapping/work/versions/read_mapping/{sample}.bowtie2.json"
        ),
        samtools_version=temp(
            config["path"]["output"]
            + "/mapping/work/versions/read_mapping/{sample}.samtools.json"
        ),
    log:
        bowtie2=config["path"]["log"] + "/bowtie2_mapping/{sample}.log",
        samtools=config["path"]["log"] + "/sam_to_bam/{sample}.log",
    benchmark:
        config["path"]["benchmark"] + "/bowtie2_mapping/{sample}.txt"
    conda:
        config["path"]["envs"] + "/bowtie2.yaml"
    threads: config["threads"]
    resources:
        mem_mb=config["memory"]["normal"],
        runtime=config["time"]["tiny"],
    params:
        reads=mapping_arguments,
        workdir=str(MAPPING_OUTPUT / "mapping/work/read_mapping/{sample}"),
    shell:
        r"""
        set -euo pipefail

        python {input.publisher:q} prepare \
            --workdir {params.workdir:q} \
            --destination {output.bam:q} \
            --destination {output.bowtie2_version:q} \
            --destination {output.samtools_version:q} \
            --protected-input {input.index_dir:q} \
            {input.reads:q}

        bowtie2 -p {threads} \
            -x {input.index_dir:q}/mapping_index \
            {params.reads} \
            2>{log.bowtie2:q} \
            | samtools view --threads 4 -b \
                -o {params.workdir:q}/mapping.bam - \
                >{log.samtools:q} 2>&1

        samtools quickcheck -v \
            {params.workdir:q}/mapping.bam \
            >>{log.samtools:q} 2>&1

        python {input.tool_provenance:q} tool \
            --name bowtie2 \
            --output {params.workdir:q}/bowtie2.json \
            -- bowtie2 --version \
            >>{log.bowtie2:q} 2>&1

        python {input.tool_provenance:q} tool \
            --name samtools \
            --output {params.workdir:q}/samtools.json \
            -- samtools --version \
            >>{log.samtools:q} 2>&1

        python {input.publisher:q} publish \
            --workdir {params.workdir:q} \
            --pair {params.workdir:q}/mapping.bam {output.bam:q} \
            --pair \
            {params.workdir:q}/bowtie2.json \
            {output.bowtie2_version:q} \
            --pair \
            {params.workdir:q}/samtools.json \
            {output.samtools_version:q} \
            >>{log.samtools:q} 2>&1
        """


rule flagstat:
    """
    Creates a read mapping summary for each sample
    """
    input:
        bam=rules.read_mapping.output.bam,
        publisher=config["path"]["scripts"] + "/publish_mapping.py",
        shared_publisher=config["path"]["scripts"] + "/publish_identification.py",
        validator=config["path"]["scripts"] + "/mapping_validation.py",
        tool_provenance=config["path"]["scripts"] + "/assembly_provenance.py",
    output:
        flagstat=(config["path"]["output"] + "/mapping/flagstat/{sample}_flagstat.txt"),
        version=temp(
            config["path"]["output"]
            + "/mapping/work/versions/flagstat/{sample}.samtools.json"
        ),
    log:
        config["path"]["log"] + "/mapping/flagstat/{sample}.log",
    benchmark:
        config["path"]["benchmark"] + "/mapping/flagstat/{sample}.txt"
    priority: 1
    conda:
        config["path"]["envs"] + "/bowtie2.yaml"
    threads: 2
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["tiny"],
    params:
        workdir=str(MAPPING_OUTPUT / "mapping/work/flagstat/{sample}"),
    shell:
        r"""
        set -euo pipefail

        python {input.publisher:q} prepare \
            --workdir {params.workdir:q} \
            --destination {output.flagstat:q} \
            --destination {output.version:q} \
            --protected-input {input.bam:q}

        samtools flagstat \
            {input.bam:q} \
            -O tsv \
            --threads {threads} \
            >{params.workdir:q}/flagstat.tsv 2>{log:q}

        python {input.tool_provenance:q} tool \
            --name samtools \
            --output {params.workdir:q}/samtools.json \
            -- samtools --version \
            >>{log:q} 2>&1

        python {input.publisher:q} publish \
            --kind flagstat \
            --workdir {params.workdir:q} \
            --pair {params.workdir:q}/flagstat.tsv {output.flagstat:q} \
            --pair {params.workdir:q}/samtools.json {output.version:q} \
            >>{log:q} 2>&1
        """


rule pileup:
    """
    Creates simple coverage statisitcs for each sample
    """
    input:
        genomes=config["path"]["output"] + "/identification/galah/vOTUs.fasta",
        bam=rules.read_mapping.output.bam,
        publisher=config["path"]["scripts"] + "/publish_mapping.py",
        shared_publisher=config["path"]["scripts"] + "/publish_identification.py",
        validator=config["path"]["scripts"] + "/mapping_validation.py",
        tool_provenance=config["path"]["scripts"] + "/assembly_provenance.py",
    output:
        basecov=config["path"]["output"]
        + "/mapping/pileup/{sample}/postfilter_base_coverage.txt.gz",
        covhist=config["path"]["output"]
        + "/mapping/pileup/{sample}/postfilter_coverage_histogram.txt",
        covstats=config["path"]["output"]
        + "/mapping/pileup/{sample}/postfilter_coverage_stats.txt",
        bincov=config["path"]["output"]
        + "/mapping/pileup/{sample}/postfilter_coverage_binned.txt",
        version=temp(
            config["path"]["output"]
            + "/mapping/work/versions/pileup/{sample}.bbtools.json"
        ),
    log:
        config["path"]["log"] + "/mapping/pileup/{sample}.log",
    benchmark:
        config["path"]["benchmark"] + "/mapping/pileup/{sample}.txt"
    priority: 2
    conda:
        config["path"]["envs"] + "/bowtie2.yaml"
    threads: config["threads"]
    resources:
        mem_mb=config["memory"]["normal"],
        runtime=config["time"]["tiny"],
    params:
        workdir=str(MAPPING_OUTPUT / "mapping/work/pileup/{sample}"),
    message:
        "[contig_stats] Creating coverage statistics for each sample..."
    shell:
        r"""
        set -euo pipefail
        python {input.publisher:q} prepare \
            --workdir {params.workdir:q} \
            --destination {output.basecov:q} \
            --destination {output.covhist:q} \
            --destination {output.covstats:q} \
            --destination {output.bincov:q} \
            --destination {output.version:q} \
            --protected-input {input.genomes:q} {input.bam:q}

        mem_heap=$(({resources.mem_mb} * 85 / 100))

        pileup.sh \
            ref={input.genomes:q} \
            in={input.bam:q} \
            threads={threads} \
            -Xmx${{mem_heap}}m \
            covstats={params.workdir:q}/postfilter_coverage_stats.txt \
            hist={params.workdir:q}/postfilter_coverage_histogram.txt \
            basecov={params.workdir:q}/postfilter_base_coverage.txt.gz \
            concise=t \
            secondary=t \
            bincov={params.workdir:q}/postfilter_coverage_binned.txt \
            >{log:q} 2>&1

        python {input.tool_provenance:q} tool \
            --name bbtools \
            --output {params.workdir:q}/bbtools.json \
            -- bbversion.sh \
            >>{log:q} 2>&1

        python {input.publisher:q} publish \
            --kind pileup \
            --workdir {params.workdir:q} \
            --pair \
            {params.workdir:q}/postfilter_base_coverage.txt.gz \
            {output.basecov:q} \
            --pair \
            {params.workdir:q}/postfilter_coverage_histogram.txt \
            {output.covhist:q} \
            --pair \
            {params.workdir:q}/postfilter_coverage_stats.txt \
            {output.covstats:q} \
            --pair \
            {params.workdir:q}/postfilter_coverage_binned.txt \
            {output.bincov:q} \
            --pair \
            {params.workdir:q}/bbtools.json \
            {output.version:q} \
            >>{log:q} 2>&1
        """


checkpoint combine_coverage:
    """
    Combines all the coverages into one file,
    prepeares for making the relative abundance
    """
    input:
        covstats=coverage_stats_inputs,
        binned_coverage=coverage_binned_inputs,
        publisher=config["path"]["scripts"] + "/publish_mapping.py",
        shared_publisher=config["path"]["scripts"] + "/publish_identification.py",
        validator=config["path"]["scripts"] + "/mapping_validation.py",
        cohort_state=str(MAPPING_OUTPUT / "identification/galah/cohort_state.json"),
        calculation=config["path"]["scripts"] + "/combine_coverage.R",
    output:
        covstats=config["path"]["output"] + "/mapping/covstats.tsv",
        mapped_reads=config["path"]["output"] + "/mapping/mapped_reads_table.tsv",
        rel_abundance=config["path"]["output"] + "/mapping/rel_abundance_table.tsv",
        evidence=temp(
            config["path"]["output"] + "/mapping/work/evidence/combine_coverage.json"
        ),
    log:
        config["path"]["log"] + "/mapping/combine_coverage.log",
    benchmark:
        config["path"]["benchmark"] + "/combine_coverage.txt"
    conda:
        config["path"]["envs"] + "/mapping_coverage.yaml"
    threads: 1
    resources:
        mem_mb=config["memory"]["normal"],
        runtime=config["time"]["tiny"],
    params:
        min_coverage=config["min_coverage"],
        sample_ids=list(SAMPLE),
        workdir=str(MAPPING_OUTPUT / "mapping/work/combine_coverage/cohort"),
    script:
        config["path"]["scripts"] + "/combine_coverage.R"


rule write_mapping_provenance:
    """
    Consolidates declared core mapping evidence without executing tools.
    """
    input:
        sheet=config["path"]["samples"],
        builder=config["path"]["scripts"] + "/mapping_provenance.py",
        contract=config["path"]["scripts"] + "/mapping_spec.py",
        json_writer=config["path"]["scripts"] + "/assembly_provenance.py",
        evidence_validator=(config["path"]["scripts"] + "/identification_provenance.py"),
        retained=mapping_provenance_dependencies,
        cohort_state=str(MAPPING_OUTPUT / "identification/galah/cohort_state.json"),
        index_dir=mapping_index_inputs,
        bowtie2_versions=mapping_evidence_inputs("read_mapping", "bowtie2"),
        mapping_samtools_versions=mapping_evidence_inputs("read_mapping", "samtools"),
        flagstat_versions=mapping_evidence_inputs("flagstat", "samtools"),
        pileup_versions=mapping_evidence_inputs("pileup", "bbtools"),
        coverage_evidence=rules.combine_coverage.output.evidence,
        identification=str(MAPPING_OUTPUT / "identification_manifest.json"),
        taxonomy=str(MAPPING_OUTPUT / "taxonomy_manifest.json"),
    output:
        provenance=str(MAPPING_OUTPUT / "mapping/provenance.json"),
    params:
        producer_version=__version__,
    run:
        cohort = read_cohort_state(input.cohort_state)
        empty = cohort["state"] == "empty"
        evidence_samples = [] if empty else list(SAMPLE)
        index_dir = Path(input.index_dir[0]) if input.index_dir else None
        write_mapping_provenance(
            output.provenance,
            cohort_state=input.cohort_state,
            sample_ids=list(SAMPLE),
            producer_version=params.producer_version,
            output_dir=MAPPING_OUTPUT,
            bowtie2_records=dict(
                zip(evidence_samples, input.bowtie2_versions, strict=True)
            ),
            mapping_samtools_records=dict(
                zip(evidence_samples, input.mapping_samtools_versions, strict=True)
            ),
            flagstat_records=dict(
                zip(evidence_samples, input.flagstat_versions, strict=True)
            ),
            pileup_records=dict(
                zip(evidence_samples, input.pileup_versions, strict=True)
            ),
            index_execution=(
                index_dir / "execution.json" if index_dir is not None else None
            ),
            index_inventory=(
                index_dir / "inventory.json" if index_dir is not None else None
            ),
            coverage_record=input.coverage_evidence,
            upstream_manifests={
                "identification": str(input.identification),
                "taxonomy": str(input.taxonomy),
            },
        )


rule instrain_profile:
    """Run profiling in owned scratch and publish the native collection."""
    input:
        genome=config["path"]["output"] + "/identification/galah/vOTUs.fasta",
        mapping=rules.read_mapping.output.bam,
        runner=config["path"]["scripts"] + "/run_instrain_profile.py",
        directory_publisher=config["path"]["scripts"] + "/run_mapping_index.py",
        geometry=config["path"]["scripts"] + "/publish_mapping.py",
        publisher=config["path"]["scripts"] + "/publish_identification.py",
        validator=config["path"]["scripts"] + "/mapping_validation.py",
        tool_provenance=config["path"]["scripts"] + "/assembly_provenance.py",
    output:
        collection=directory(str(MAPPING_OUTPUT / "mapping/instrain/profiles/{sample}")),
    log:
        config["path"]["log"] + "/instrain/{sample}.log",
    benchmark:
        config["path"]["benchmark"] + "/instrain/{sample}.txt"
    wildcard_constraints:
        sample=(
            "(?:" + "|".join(re.escape(sample) for sample in SAMPLE) + ")"
            if SAMPLE
            else r"(?!)"
        ),
    conda:
        config["path"]["envs"] + "/instrain.yaml"
    threads: 8
    resources:
        mem_mb=config["memory"]["big"],
        runtime=config["time"]["normal"],
    params:
        workdir=str(MAPPING_OUTPUT / "mapping/work/instrain_profile/{sample}"),
    message:
        "[instrain_profile] Creating inStrain profiles..."
    shell:
        r"""
        set -euo pipefail

        python -u {input.runner:q} \
            --workdir {params.workdir:q} \
            --destination {output.collection:q} \
            --bam {input.mapping:q} \
            --genomes {input.genome:q} \
            --sample {wildcards.sample:q} \
            --threads {threads} \
            >{log:q} 2>&1
        """


def samples_for_instrain(wildcards):
    job = checkpoints.combine_coverage.get()
    abundance_summary = process_abundance_data(job.output.rel_abundance)

    selected = abundance_summary.loc[
        abundance_summary["n_present"] > 0,
        "sample_id",
    ].tolist()

    if len(selected) != len(set(selected)):
        raise ValueError("duplicate inStrain sample selection")
    if not set(selected).issubset(SAMPLE):
        raise ValueError("unknown sample in inStrain selection")

    # Preserve declared sample order.
    selected = set(selected)
    return [
        str(MAPPING_OUTPUT / f"mapping/instrain/profiles/{sample}")
        for sample in SAMPLE
        if sample in selected
    ]


rule instrain_compare:
    """Compare selected profiles or record an empty-selection skip."""
    input:
        profiles=samples_for_instrain,
        selection_record=rules.combine_coverage.output.evidence,
        cohort_state=str(MAPPING_OUTPUT / "identification/galah/cohort_state.json"),
        directory_publisher=config["path"]["scripts"] + "/run_mapping_index.py",
        geometry=config["path"]["scripts"] + "/publish_mapping.py",
        publisher=config["path"]["scripts"] + "/publish_identification.py",
        validator=config["path"]["scripts"] + "/mapping_validation.py",
        provenance=config["path"]["scripts"] + "/assembly_provenance.py",
        cohort_helper=config["path"]["scripts"] + "/cohort_state.py",
        runner=config["path"]["scripts"] + "/run_instrain_compare.py",
    output:
        collection=directory(str(MAPPING_OUTPUT / "mapping/instrain/comparison")),
    log:
        config["path"]["log"] + "/instrain/compare.log",
    benchmark:
        config["path"]["benchmark"] + "/instrain/compare.txt"
    conda:
        config["path"]["envs"] + "/instrain.yaml"
    threads: config["threads"]
    resources:
        mem_mb=config["memory"]["enormous"],
        runtime=config["time"]["long"],
    params:
        workdir=str(MAPPING_OUTPUT / "mapping/work/instrain_compare/cohort"),
        profiles=lambda wildcards, input: " ".join(
            "--profile " + shlex.quote(str(path)) for path in input.profiles
        ),
    shell:
        r"""
        set -euo pipefail

        python -u {input.runner:q} \
            --workdir {params.workdir:q} \
            --destination {output.collection:q} \
            --selection-record {input.selection_record:q} \
            --cohort-state {input.cohort_state:q} \
            --threads {threads} \
            {params.profiles} \
            >{log:q} 2>&1
        """
