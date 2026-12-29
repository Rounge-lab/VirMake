from pathlib import Path
import shlex
import yaml

from virmake import __version__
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


def mapping_dependencies(wildcards):
    return [str(MAPPING_OUTPUT / path) for path in mapping_artifact_paths(SAMPLE)]


def mapping_arguments(wildcards, input):
    reads = list(input.reads)
    if len(reads) == 1:
        return "-U " + shlex.quote(reads[0])
    if len(reads) == 2:
        return "-1 " + shlex.quote(reads[0]) + " -2 " + shlex.quote(reads[1])
    raise ValueError(f"sample {wildcards.sample!r}: mapping requires one or two mates")


def mapping_provenance_dependencies(wildcards):
    return [
        str(MAPPING_OUTPUT / path)
        for path in mapping_artifact_paths(SAMPLE)
        if path != "mapping/provenance.json"
    ]


# MAPPING
rule MAPPING:
    input:
        str(MAPPING_OUTPUT / "mapping_manifest.json"),
        str(
            MAPPING_OUTPUT
            / "instrain/comparison/output/comparison_comparisonsTable.tsv"
        )
        if config["rule_inclusion"]["all"]["instrain"]
        else [],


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
        """
        workflow-coda verify {output.manifest:q} \
            --spec {input.spec:q} \
            --run-id {params.run_id:q} \
            --on-failure fail \
            >{log:q} 2>&1
        """


rule export_mapping_taxonomy_abundance:
    input:
        abundance=config["path"]["output"] + "/mapping/rel_abundance_table.tsv",
        taxonomy=config["path"]["output"] + "/vcontact3/vOTU_assignments.csv",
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
        bowtie2_version=(
            config["path"]["output"]
            + "/mapping/evidence/read_mapping/{sample}.bowtie2.json"
        ),
        samtools_version=(
            config["path"]["output"]
            + "/mapping/evidence/read_mapping/{sample}.samtools.json"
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
        flagstat=config["path"]["output"] + "/mapping/flagstat/{sample}_flagstat.txt",
        version=(
            config["path"]["output"]
            + "/mapping/evidence/flagstat/{sample}.samtools.json"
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
        version=(
            config["path"]["output"] + "/mapping/evidence/pileup/{sample}.bbtools.json"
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
        covstats=expand(
            config["path"]["output"]
            + "/mapping/pileup/{sample}/postfilter_coverage_stats.txt",
            sample=SAMPLE,
        ),
        binned_coverage=expand(
            config["path"]["output"]
            + "/mapping/pileup/{sample}/postfilter_coverage_binned.txt",
            sample=SAMPLE,
        ),
        publisher=config["path"]["scripts"] + "/publish_mapping.py",
        shared_publisher=config["path"]["scripts"] + "/publish_identification.py",
        validator=config["path"]["scripts"] + "/mapping_validation.py",
    output:
        covstats=config["path"]["output"] + "/mapping/covstats.tsv",
        mapped_reads=config["path"]["output"] + "/mapping/mapped_reads_table.tsv",
        rel_abundance=config["path"]["output"] + "/mapping/rel_abundance_table.tsv",
        evidence=(config["path"]["output"] + "/mapping/evidence/combine_coverage.json"),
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
        index_dir=rules.build_index.output.index_dir,
        bowtie2_versions=expand(
            str(
                MAPPING_OUTPUT / "mapping/evidence/read_mapping/{sample}.bowtie2.json"
            ),
            sample=SAMPLE,
        ),
        mapping_samtools_versions=expand(
            str(
                MAPPING_OUTPUT / "mapping/evidence/read_mapping/{sample}.samtools.json"
            ),
            sample=SAMPLE,
        ),
        flagstat_versions=expand(
            str(MAPPING_OUTPUT / "mapping/evidence/flagstat/{sample}.samtools.json"),
            sample=SAMPLE,
        ),
        pileup_versions=expand(
            str(MAPPING_OUTPUT / "mapping/evidence/pileup/{sample}.bbtools.json"),
            sample=SAMPLE,
        ),
        coverage_evidence=str(MAPPING_OUTPUT / "mapping/evidence/combine_coverage.json"),
        identification=str(MAPPING_OUTPUT / "identification_manifest.json"),
        taxonomy=str(MAPPING_OUTPUT / "taxonomy_manifest.json"),
    output:
        provenance=str(MAPPING_OUTPUT / "mapping/provenance.json"),
    params:
        producer_version=__version__,
    run:
        index_dir = Path(input.index_dir)
        write_mapping_provenance(
            output.provenance,
            sample_ids=list(SAMPLE),
            producer_version=params.producer_version,
            output_dir=MAPPING_OUTPUT,
            bowtie2_records=dict(zip(SAMPLE, input.bowtie2_versions, strict=True)),
            mapping_samtools_records=dict(
                zip(SAMPLE, input.mapping_samtools_versions, strict=True)
            ),
            flagstat_records=dict(
                zip(SAMPLE, input.flagstat_versions, strict=True)
            ),
            pileup_records=dict(zip(SAMPLE, input.pileup_versions, strict=True)),
            index_execution=index_dir / "execution.json",
            index_inventory=index_dir / "inventory.json",
            coverage_record=input.coverage_evidence,
            upstream_manifests={
                "identification": str(input.identification),
                "taxonomy": str(input.taxonomy),
            },
        )


rule instrain_profile:
    """
    Create inStrain profiles
    """
    input:
        genome=config["path"]["output"] + "/identification/galah/vOTUs.fasta",
        mapping=rules.read_mapping.output.bam,
    output:
        directory(config["path"]["output"] + "/instrain/{sample}/"),
    log:
        config["path"]["log"] + "/instrain/{sample}.log",
    benchmark:
        config["path"]["benchmark"] + "/instrain/{sample}.txt"
    conda:
        config["path"]["envs"] + "/instrain.yaml"
    threads: 8
    resources:
        mem_mb=config["memory"]["big"],
        runtime=config["time"]["normal"],
    message:
        "[instrain_profile] Creating inStrain profiles..."
    shell:
        """
        inStrain profile {input.mapping} {input.genome} -o {output} -p {threads} &>{log}
        """


def samples_for_instrain(wildcards):
    rel_abundance_file = checkpoints.combine_coverage.get(
        **wildcards
    ).output.rel_abundance
    abundance_summary = process_abundance_data(rel_abundance_file)

    inst_samples = abundance_summary.loc[
        abundance_summary["n_present"] > 0, "sample_id"
    ]
    return [config["path"]["output"] + f"/instrain/{sa}/" for sa in inst_samples]


rule instrain_compare:
    """
    Compare inStrain profiles
    """
    input:
        lambda w: samples_for_instrain(w),
    output:
        instrain_genome_summary=config["path"]["output"]
        + "/instrain/comparison/output/comparison_comparisonsTable.tsv",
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
        dir=config["path"]["output"] + "/instrain/comparison",
    message:
        "[instrain_compare] Comparing inStrain profiles..."
    shell:
        """
        mkdir -p {params.dir}
        inStrain compare --force_compress -i {input} -o {params.dir} -p {threads} &>{log}
        gzip -d {output.instrain_genome_summary}.gz
        """
