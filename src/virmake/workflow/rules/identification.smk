import shlex
import json
import yaml

from virmake import __version__
from scripts.identification_spec import (
    build_identification_spec,
    identification_artifacts,
    sample_artifacts,
)
from scripts.identification_provenance import write_identification_provenance
from scripts.workflow_utils import (
    get_samples,
    get_min_quality,
    get_assembly_loc,
    read_sample_ids,
)
from pathlib import Path

sample_table, SAMPLE = get_samples(config["path"]["samples"])

OUTPUT = Path(config["path"]["output"])

IDENTIFICATION_QC_INPUTS = (
    [str(OUTPUT / "qc_manifest.json")] if read_sample_ids(sample_table) else []
)
IDENTIFIER_VERSION = str(
    OUTPUT / "identification" / "work" / "versions" / "{sample}.identifier.json"
)

# Databases
VS2_DATA = str(Path(config["db_root"]).expanduser().resolve() / "virsorter2" / "data")
VS2_CHECK = str(OUTPUT / "database_checks" / "virsorter2.json")
GENOMAD_DATA = str(
    Path(config["db_root"]).expanduser().resolve() / "genomad" / "data" / "genomad_db"
)
GENOMAD_CHECK = str(OUTPUT / "database_checks" / "genomad.json")
CHECKV_DATA = str(
    Path(config["db_root"]).expanduser().resolve() / "checkv" / "data" / "checkv-db"
)
CHECKV_CHECK = str(OUTPUT / "database_checks" / "checkv.json")


# Helpers
def identifier_fasta(wildcards):
    if wildcards.id_tool not in {"virsorter", "genomad"}:
        raise ValueError(f"unsupported identification tool: {wildcards.id_tool!r}")
    return str(
        OUTPUT / "identification" / "viral_contigs" / f"{wildcards.sample}.fasta"
    )


def identifier_table_dependency(wildcards):
    table = Path(identifier_table(wildcards))
    if wildcards.id_tool == "genomad":
        return str(table.parent)
    return str(table)


def identifier_table(wildcards):
    if wildcards.id_tool == "virsorter":
        return str(
            OUTPUT
            / "identification"
            / "work"
            / "virsorter2_inputs"
            / wildcards.sample
            / "final-viral-boundary.tsv"
        )
    if wildcards.id_tool == "genomad":
        return str(
            OUTPUT
            / "identification"
            / "genomad"
            / wildcards.sample
            / "summary"
            / "virus_summary.tsv"
        )
    raise ValueError(f"unsupported identification tool: {wildcards.id_tool!r}")


def identification_sample_dependencies(wildcards):
    """Static retained sample outputs; no inventory reads during DAG creation."""
    return [
        str(OUTPUT / artifact.path)
        for sample_id in SAMPLE
        for artifact in sample_artifacts(sample_id, config["identifier"])
    ]


def identification_summary_dependencies(wildcards):
    if config["identifier"] != "genomad":
        return []
    return [
        str(OUTPUT / "identification" / "genomad" / sample_id / "summary")
        for sample_id in SAMPLE
    ]


def identification_inventory_dependencies(wildcards):
    if config["identifier"] != "genomad":
        return []
    return [
        str(
            OUTPUT / "identification" / "genomad" / sample_id / "summary_inventory.json"
        )
        for sample_id in SAMPLE
    ]


def identification_retained_artifacts():
    """Read inventories only after their declared producers have finished."""
    summary_files = None

    if config["identifier"] == "genomad":
        summary_files = {}
        for sample_id in SAMPLE:
            path = (
                OUTPUT
                / "identification"
                / "genomad"
                / sample_id
                / "summary_inventory.json"
            )
            document = json.loads(path.read_text(encoding="utf-8"))
            if (
                not isinstance(document, dict)
                or document.get("schema_version") != "1.0"
                or not isinstance(document.get("summary_files"), list)
            ):
                raise ValueError(f"{path}: invalid geNomad inventory")
            summary_files[sample_id] = document["summary_files"]

    return identification_artifacts(
        list(SAMPLE),
        config["identifier"],
        genomad_summary_files=summary_files,
    )


def identification_verification_inputs(wildcards):
    # When incomplete, get() suspends evaluation and schedules the checkpoint.
    # Inventory reads happen only after checkpoint completion.
    checkpoint_job = checkpoints.write_identification_spec.get()

    return [
        str(checkpoint_job.output.spec),
        *(
            str(OUTPUT / artifact.path)
            for artifact in identification_retained_artifacts()
        ),
    ]


# VIRAL IDENTIFICATION #
if config["identifier"] == "genomad":

    ruleorder: genomad > virsorter

elif config["identifier"] == "virsorter2":

    ruleorder: virsorter > genomad

else:
    raise ValueError(f"unsupported identifier: {config['identifier']!r}")


rule virsorter:
    """Run VirSorter2 and publish selected outputs from job-owned work."""
    input:
        assembly_output=lambda w: get_assembly_loc(
            w,
            sample_table,
            config["assembler"],
            config["path"]["output"],
        ),
        database_check=VS2_CHECK,
        publish=config["path"]["scripts"] + "/publish_identification.py",
        provenance=config["path"]["scripts"] + "/assembly_provenance.py",
    output:
        viral_scores=(
            config["path"]["output"]
            + "/identification/virsorter2/{sample}-final-viral-score.tsv"
        ),
        viral_boundary=temp(
            config["path"]["output"]
            + "/identification/work/virsorter2_inputs/{sample}"
            + "/final-viral-boundary.tsv"
        ),
        virus_predictions=(
            config["path"]["output"] + "/identification/viral_contigs/{sample}.fasta"
        ),
        version=temp(IDENTIFIER_VERSION),
    log:
        config["path"]["log"] + "/virsorter/{sample}.log",
    benchmark:
        config["path"]["benchmark"] + "/virsorter/{sample}.txt"
    conda:
        config["path"]["envs"] + "/virsorter2.yaml"
    threads: 4
    resources:
        mem_mb=config["memory"]["tiny"],
        runtime=config["time"]["long"],
    params:
        workdir=(config["path"]["output"] + "/identification/work/virsorter2/{sample}"),
        cutoff_length=config["virsorter2"]["id"]["min_length"],
        cutoff_score=config["virsorter2"]["id"]["min_score"],
        groups=config["virsorter2"]["id"]["viral_groups"],
        db_dir=VS2_DATA,
    shell:
        r"""
        (
            set -euo pipefail

            # Clean only this producer's execution scratch.
            rm -rf -- {params.workdir:q}
            mkdir -p {params.workdir:q}

            # Run virsorter
            virsorter run \
                -w {params.workdir:q} \
                -j {threads} \
                --include-groups {params.groups:q} \
                --min-length {params.cutoff_length} \
                --min-score {params.cutoff_score} \
                --db-dir {params.db_dir:q} \
                -i {input.assembly_output:q}

            # Provenance
            python {input.provenance:q} tool \
                --name virsorter2 \
                --output {output.version:q} \
                -- virsorter --version

            # Publication
            python {input.publish:q} virsorter2 \
                --workdir {params.workdir:q} \
                --scores {output.viral_scores:q} \
                --boundary {output.viral_boundary:q} \
                --canonical-fasta {output.virus_predictions:q}

            rm -rf -- {params.workdir:q}
        ) >{log:q} 2>&1
        """


rule genomad:
    # Retain summary data, relocating the viral FASTA to its canonical path.
    input:
        assembly_output=lambda w: get_assembly_loc(
            w,
            sample_table,
            config["assembler"],
            config["path"]["output"],
        ),
        database_check=GENOMAD_CHECK,
        publish=config["path"]["scripts"] + "/publish_genomad.py",
        provenance=config["path"]["scripts"] + "/assembly_provenance.py",
    output:
        virus_predictions=(
            config["path"]["output"] + "/identification/viral_contigs/{sample}.fasta"
        ),
        summary=directory(
            config["path"]["output"] + "/identification/genomad/{sample}/summary"
        ),
        inventory=(
            config["path"]["output"]
            + "/identification/genomad/{sample}/summary_inventory.json"
        ),
        version=temp(IDENTIFIER_VERSION),
    log:
        config["path"]["log"] + "/genomad/{sample}.log",
    benchmark:
        config["path"]["benchmark"] + "/genomad/{sample}.txt"
    conda:
        config["path"]["envs"] + "/genomad.yaml"
    threads: config["threads"]
    resources:
        mem_mb=config["memory"]["big"],
        runtime=config["time"]["normal"],
    params:
        workdir=(config["path"]["output"] + "/identification/work/genomad/{sample}"),
        db_dir=GENOMAD_DATA,
    shell:
        r"""
        (
            set -euo pipefail

            # Each attempt starts fresh; resume is not implemented.
            rm -rf -- {params.workdir:q}
            mkdir -p {params.workdir:q}

            # Running genomad
            genomad end-to-end \
                {input.assembly_output:q} \
                {params.workdir:q} \
                {params.db_dir:q} \
                --threads {threads}

            # Provenance
            python {input.provenance:q} tool \
                --name genomad \
                --output {output.version:q} \
                -- genomad --version

            # Publishing
            python {input.publish:q} \
                --workdir {params.workdir:q} \
                --fasta {output.virus_predictions:q} \
                --summary {output.summary:q} \
                --inventory {output.inventory:q}

            rm -rf -- {params.workdir:q}
        ) >{log:q} 2>&1
        """


rule checkv:
    """Evaluate identifier calls and publish explicit CheckV tables."""
    input:
        virus_predictions=(
            config["path"]["output"] + "/identification/viral_contigs/{sample}.fasta"
        ),
        database_check=CHECKV_CHECK,
        publish=config["path"]["scripts"] + "/publish_identification.py",
        empty_summary=(
            config["path"]["virmake"] + "/resources/dummy/quality_summary_dummy.tsv"
        ),
        empty_contamination=(
            config["path"]["virmake"] + "/resources/dummy/contamination_dummy.tsv"
        ),
        execution_script=(config["path"]["scripts"] + "/identification_execution.py"),
        tool_provenance=(config["path"]["scripts"] + "/assembly_provenance.py"),
    output:
        summary=(
            config["path"]["output"]
            + "/identification/checkv/{sample}_quality_summary.tsv"
        ),
        contamination=temp(
            config["path"]["output"]
            + "/identification/work/checkv_inputs/{sample}/contamination.tsv"
        ),
        execution=temp(
            config["path"]["output"]
            + "/identification/work/versions/{sample}.checkv.json"
        ),
    log:
        config["path"]["log"] + "/checkv/{sample}.log",
    benchmark:
        config["path"]["benchmark"] + "/checkv/{sample}.txt"
    conda:
        config["path"]["envs"] + "/checkv.yaml"
    threads: config["threads"]
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["tiny"],
    params:
        workdir=(config["path"]["output"] + "/identification/work/checkv/{sample}"),
        db_dir=CHECKV_DATA,
    shell:
        r"""
        (
            set -euo pipefail

            # Clean only this producer's execution scratch.
            rm -rf -- {params.workdir:q}
            mkdir -p {params.workdir:q}

            if [ ! -s {input.virus_predictions:q} ]; then
                echo "No identifier calls; CheckV not executed."
                head -n 1 {input.empty_summary:q} \
                    >{params.workdir:q}/quality_summary.tsv
                head -n 1 {input.empty_contamination:q} \
                    >{params.workdir:q}/contamination.tsv
                STATUS=skipped_empty
            else
                checkv end_to_end \
                    {input.virus_predictions:q} \
                    {params.workdir:q} \
                    -t {threads} \
                    -d {params.db_dir:q}
                STATUS=completed
            fi

            python {input.execution_script:q} \
                --name checkv \
                --status "$STATUS" \
                --output {output.execution:q} \
                -- python -c \
                'from importlib.metadata import version; print("CheckV " + version("checkv"))'

            python {input.publish:q} checkv \
                --workdir {params.workdir:q} \
                --summary {output.summary:q} \
                --contamination {output.contamination:q}

            rm -rf -- {params.workdir:q}
        ) >{log:q} 2>&1
        """


rule reformat_virus_prediction:
    input:
        virus_id_table=identifier_table_dependency,
        checkv_contamination=(
            config["path"]["output"]
            + "/identification/work/checkv_inputs/{sample}/contamination.tsv"
        ),
        checkv_res=(
            config["path"]["output"]
            + "/identification/checkv/{sample}_quality_summary.tsv"
        ),
    output:
        reformatted_table=temp(
            config["path"]["output"]
            + "/identification/work/prediction_inputs/{sample}"
            + "/{id_tool}_checkv_reformat.tsv"
        ),
    conda:
        config["path"]["envs"] + "/tidyverse.yaml"
    threads: 1
    params:
        virus_id_table=identifier_table,
    script:
        "../scripts/process_viral_identification.R"


rule filter_predicted_viruses:
    """Select viral predictions using the existing scientific parameters."""
    input:
        virus_pred_tables=(
            config["path"]["output"]
            + "/identification/work/prediction_inputs/{sample}/"
            + {"virsorter2": "virsorter", "genomad": "genomad"}[config["identifier"]]
            + "_checkv_reformat.tsv"
        ),
    output:
        gathered_qual=(
            config["path"]["output"]
            + "/identification/predictions/{sample}/gathered_quality_tables.tsv"
        ),
        representative_selection=(
            config["path"]["output"]
            + "/identification/predictions/{sample}"
            + "/representative_virus_predictions.tsv"
        ),
        regions=temp(
            config["path"]["output"]
            + "/identification/work/prediction_regions/{sample}.bed"
        ),
    conda:
        config["path"]["envs"] + "/tidyverse.yaml"
    threads: 1
    params:
        checkv_quality=get_min_quality(config["quality_threshold"]),
        overlap_threshold=0.1,
        length_selection="min_length",
        tool_combination="all",
        remove_lt2gene=True,
    script:
        "../scripts/select_viral_predictions.R"


rule extract_predicted_viruses:
    """Extract selected regions from the sample's assembly."""
    input:
        contigs=lambda w: get_assembly_loc(
            w,
            sample_table,
            config["assembler"],
            config["path"]["output"],
        ),
        regions=(
            config["path"]["output"]
            + "/identification/work/prediction_regions/{sample}.bed"
        ),
        extract=config["path"]["scripts"] + "/extract_viral_regions.py",
    output:
        predicted_viruses=(
            config["path"]["output"]
            + "/identification/predicted_viruses/{sample}.fasta"
        ),
    conda:
        config["path"]["envs"] + "/DRAMv.yaml"
    threads: 1
    shell:
        """
        python {input.extract:q} \
            --fasta {input.contigs:q} \
            --bed {input.regions:q} \
            --output {output.predicted_viruses:q}
        """


rule gather_checkV_summaries:
    """Gather selected prediction quality and prepare Galah quality input."""
    input:
        gathered_qual=expand(
            config["path"]["output"]
            + "/identification/predictions/{sample}/gathered_quality_tables.tsv",
            sample=SAMPLE,
        ),
        helper=config["path"]["scripts"] + "/gather_checkv.py",
    output:
        checkV_gathered=(
            config["path"]["output"] + "/identification/galah/prediction_quality.tsv"
        ),
        checkM_format=temp(
            config["path"]["output"]
            + "/identification/work/galah_inputs/checkM_summary.tsv"
        ),
    conda:
        config["path"]["envs"] + "/checkv.yaml"
    threads: 1
    params:
        input_arguments=lambda wildcards, input: " ".join(
            "--input " + shlex.quote(str(path)) for path in input.gathered_qual
        ),
    shell:
        """
        python {input.helper:q} \
            {params.input_arguments} \
            --gathered {output.checkV_gathered:q} \
            --checkm {output.checkM_format:q}
        """


rule dereplication:
    """Run Galah and publish representatives, membership, and ID mapping."""
    input:
        predicted_viruses=expand(
            config["path"]["output"]
            + "/identification/predicted_viruses/{sample}.fasta",
            sample=SAMPLE,
        ),
        checkM_format=(
            config["path"]["output"]
            + "/identification/work/galah_inputs/checkM_summary.tsv"
        ),
        helper=config["path"]["scripts"] + "/run_galah.py",
        publisher=config["path"]["scripts"] + "/publish_identification.py",
        tool_provenance=(config["path"]["scripts"] + "/assembly_provenance.py"),
    output:
        genomes=(config["path"]["output"] + "/identification/galah/vOTUs.fasta"),
        clusters=(config["path"]["output"] + "/identification/galah/clusters.tsv"),
        contig_id_file=(
            config["path"]["output"] + "/identification/galah/old_to_new_ids.tsv"
        ),
        summary=(config["path"]["output"] + "/identification/galah/summary.json"),
    log:
        config["path"]["log"] + "/dereplication/dereplication.log",
    benchmark:
        config["path"]["benchmark"] + "/dereplication.txt"
    conda:
        config["path"]["envs"] + "/galah.yaml"
    threads: config["threads"]
    resources:
        mem_mb=config["memory"]["big"],
        runtime=config["time"]["big"],
    params:
        input_arguments=lambda wildcards, input: " ".join(
            "--input " + shlex.quote(str(path)) for path in input.predicted_viruses
        ),
        workdir=(config["path"]["output"] + "/identification/work/galah"),
        qual_formula="completeness-5contamination",
        ani=config["dereplication"]["ani"],
        precluster_ani=config["dereplication"]["precluster_ani"],
        min_aligned_fraction=config["dereplication"]["min_aligned_fraction"],
        votu_start=config["dereplication"]["vOTU_num_start"],
        votu_prefix=str(config["dereplication"]["vOTU_prefix"]),
        votu_suffix=str(config["dereplication"]["vOTU_suffix"]),
        votu_width=config["dereplication"]["vOTU_num_len"],
    shell:
        r"""
        python {input.helper:q} \
            {params.input_arguments} \
            --quality {input.checkM_format:q} \
            --workdir {params.workdir:q} \
            --fasta {output.genomes:q} \
            --clusters {output.clusters:q} \
            --mapping {output.contig_id_file:q} \
            --summary {output.summary:q} \
            --ani {params.ani} \
            --precluster-ani {params.precluster_ani} \
            --min-aligned-fraction {params.min_aligned_fraction} \
            --quality-formula {params.qual_formula:q} \
            --threads {threads} \
            --prefix={params.votu_prefix:q} \
            --suffix={params.votu_suffix:q} \
            --start {params.votu_start} \
            --width {params.votu_width} \
            >{log:q} 2>&1
        """


checkpoint describe_votu_cohort:
    """Publish explicit reference state for downstream dependency selection."""
    input:
        genomes=rules.dereplication.output.genomes,
        helper=config["path"]["scripts"] + "/cohort_state.py",
        json_writer=config["path"]["scripts"] + "/assembly_provenance.py",
    output:
        state=str(OUTPUT / "identification/galah/cohort_state.json"),
    conda:
        config["path"]["envs"] + "/galah.yaml"
    threads: 1
    shell:
        """
        python {input.helper:q} \
            --genomes {input.genomes:q} \
            --output {output.state:q}
        """


rule virsorter_for_dram:
    """Prepare vOTUs for DRAMv and the post-VirSorter2 CheckV pass."""
    input:
        genomes=(config["path"]["output"] + "/identification/galah/vOTUs.fasta"),
        database_check=VS2_CHECK,
        publish=config["path"]["scripts"] + "/publish_identification.py",
        cohort_state=rules.describe_votu_cohort.output.state,
        runner=config["path"]["scripts"] + "/run_dram_preparation.py",
        cohort_helper=config["path"]["scripts"] + "/cohort_state.py",
        geometry=config["path"]["scripts"] + "/publish_mapping.py",
        mapping_validation=config["path"]["scripts"] + "/mapping_validation.py",
        provenance=config["path"]["scripts"] + "/assembly_provenance.py",
    output:
        vs_annotations=(
            config["path"]["output"]
            + "/identification/virsorter2_for_dram"
            + "/viral-affi-contigs-for-dramv.tab"
        ),
        vs_seqs=(
            config["path"]["output"]
            + "/identification/virsorter2_for_dram"
            + "/final-viral-combined-for-dramv.fa"
        ),
        checkv_seqs=temp(
            config["path"]["output"]
            + "/identification/work/votu_checkv_inputs"
            + "/final-viral-combined.fa"
        ),
        execution=(
            config["path"]["output"]
            + "/identification/virsorter2_for_dram/execution.json"
        ),
    log:
        config["path"]["log"] + "/virsorter_for_dram.log",
    benchmark:
        config["path"]["benchmark"] + "/virsorter_for_dram.txt"
    conda:
        config["path"]["envs"] + "/virsorter2.yaml"
    threads: 4
    resources:
        mem_mb=config["memory"]["normal"],
        runtime=config["time"]["big"],
    params:
        workdir=(config["path"]["output"] + "/identification/work/virsorter2_for_dram"),
        cutoff_length=config["virsorter2"]["for_dramv"]["min_length"],
        cutoff_score=config["virsorter2"]["for_dramv"]["min_score"],
        groups=config["virsorter2"]["for_dramv"]["viral_groups"],
        db_dir=VS2_DATA,
    shell:
        r"""
        set -euo pipefail

        python -u {input.runner:q} \
            --genomes {input.genomes:q} \
            --cohort-state {input.cohort_state:q} \
            --workdir {params.workdir:q} \
            --annotations {output.vs_annotations:q} \
            --dram-fasta {output.vs_seqs:q} \
            --checkv-fasta {output.checkv_seqs:q} \
            --execution {output.execution:q} \
            --database {params.db_dir:q} \
            --threads {threads} \
            --groups {params.groups:q} \
            --min-length {params.cutoff_length} \
            --min-score {params.cutoff_score} \
            >{log:q} 2>&1
        """


rule checkv_vOTU_virsorter2:
    """Evaluate the explicit post-VirSorter2 vOTU FASTA."""
    input:
        genomes=rules.virsorter_for_dram.output.checkv_seqs,
        database_check=CHECKV_CHECK,
        publish=config["path"]["scripts"] + "/publish_identification.py",
        empty_summary=(
            config["path"]["virmake"] + "/resources/dummy/quality_summary_dummy.tsv"
        ),
        empty_contamination=(
            config["path"]["virmake"] + "/resources/dummy/contamination_dummy.tsv"
        ),
    output:
        summary=(
            config["path"]["output"]
            + "/identification/checkv/vOTU_quality_summary.tsv"
        ),
        contamination=temp(
            config["path"]["output"]
            + "/identification/work/votu_checkv_tables/contamination.tsv"
        ),
    log:
        config["path"]["log"] + "/checkv_virsorter_for_dram.log",
    benchmark:
        config["path"]["benchmark"] + "/checkv_virsorter_for_dram.txt"
    conda:
        config["path"]["envs"] + "/checkv.yaml"
    threads: config["threads"]
    resources:
        mem_mb=config["memory"]["normal"],
        runtime=config["time"]["normal"],
    params:
        workdir=(config["path"]["output"] + "/identification/work/checkv_votus"),
        db_dir=CHECKV_DATA,
    shell:
        r"""
        (
            set -euo pipefail

            rm -rf -- {params.workdir:q}
            mkdir -p {params.workdir:q}

            if [ ! -s {input.genomes:q} ]; then
                echo "No post-VirSorter2 sequences; CheckV not executed."
                head -n 1 {input.empty_summary:q} \
                    >{params.workdir:q}/quality_summary.tsv
                head -n 1 {input.empty_contamination:q} \
                    >{params.workdir:q}/contamination.tsv
            else
                checkv end_to_end \
                    {input.genomes:q} \
                    {params.workdir:q} \
                    -t {threads} \
                    -d {params.db_dir:q}
            fi

            python {input.publish:q} checkv \
                --workdir {params.workdir:q} \
                --summary {output.summary:q} \
                --contamination {output.contamination:q}

            rm -rf -- {params.workdir:q}
        ) >{log:q} 2>&1
        """


rule write_identification_provenance:
    """Consolidate declared producer evidence and retained artifact inventory."""
    input:
        sheet=config["path"]["samples"],
        builder=(config["path"]["scripts"] + "/identification_provenance.py"),
        contract=config["path"]["scripts"] + "/identification_spec.py",
        json_writer=config["path"]["scripts"] + "/assembly_provenance.py",
        identifier_versions=expand(
            IDENTIFIER_VERSION,
            sample=SAMPLE,
        ),
        checkv_execution=expand(
            config["path"]["output"]
            + "/identification/work/versions/{sample}.checkv.json",
            sample=SAMPLE,
        ),
        sample_artifacts=identification_sample_dependencies,
        genomad_summaries=identification_summary_dependencies,
        genomad_inventories=identification_inventory_dependencies,
        genomes=rules.dereplication.output.genomes,
        clusters=rules.dereplication.output.clusters,
        mapping=rules.dereplication.output.contig_id_file,
        galah_summary=rules.dereplication.output.summary,
        prediction_quality=rules.gather_checkV_summaries.output.checkV_gathered,
        identifier_database=(
            GENOMAD_CHECK if config["identifier"] == "genomad" else VS2_CHECK
        ),
        checkv_database=CHECKV_CHECK,
        assembly=str(OUTPUT / "assembly_manifest.json"),
        qc=IDENTIFICATION_QC_INPUTS,
    output:
        provenance=str(OUTPUT / "identification" / "provenance.json"),
    params:
        identifier=config["identifier"],
        producer_version=__version__,
        prediction_selection={
            "quality_threshold": config["quality_threshold"],
            "checkv_quality": get_min_quality(config["quality_threshold"]),
            "overlap_threshold": 0.1,
            "length_selection": "min_length",
            "tool_combination": "all",
            "remove_lt2gene": True,
        },
        identifier_parameters=(
            {"command": "genomad end-to-end"}
            if config["identifier"] == "genomad"
            else {
                "command": "virsorter run",
                "min_length": config["virsorter2"]["id"]["min_length"],
                "min_score": config["virsorter2"]["id"]["min_score"],
                "viral_groups": config["virsorter2"]["id"]["viral_groups"],
            }
        ),
    run:
        identifier_records = dict(
            zip(SAMPLE, input.identifier_versions, strict=True)
        )
        checkv_records = dict(zip(SAMPLE, input.checkv_execution, strict=True))
        genomad_inventories = None
        if params.identifier == "genomad":
            genomad_inventories = dict(
                zip(SAMPLE, input.genomad_inventories, strict=True)
            )
        upstream_manifests = {"assembly": str(input.assembly)}
        if input.qc:
            upstream_manifests["qc"] = str(input.qc[0])
        write_identification_provenance(
            output.provenance,
            sample_ids=list(SAMPLE),
            identifier=params.identifier,
            producer_version=params.producer_version,
            output_dir=OUTPUT,
            identifier_records=identifier_records,
            checkv_records=checkv_records,
            galah_summary=input.galah_summary,
            database_checks={
                params.identifier: str(input.identifier_database),
                "checkv": str(input.checkv_database),
            },
            upstream_manifests=upstream_manifests,
            parameters={
                "identifier": dict(params.identifier_parameters),
                "prediction_selection": dict(params.prediction_selection),
            },
            genomad_inventories=genomad_inventories,
        )


checkpoint write_identification_spec:
    """Generate coda declarations after producer inventories are available."""
    input:
        sheet=config["path"]["samples"],
        contract=config["path"]["scripts"] + "/identification_spec.py",
        provenance=rules.write_identification_provenance.output.provenance,
        inventories=identification_inventory_dependencies,
        summaries=identification_summary_dependencies,
    output:
        spec=str(OUTPUT / "identification_spec.yaml"),
    params:
        producer_version=__version__,
    run:
        specification = build_identification_spec(
            identification_retained_artifacts(),
            params.producer_version,
        )
        destination = Path(output.spec)
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(
            yaml.safe_dump(specification, sort_keys=False),
            encoding="utf-8",
        )


rule verify_identification:
    """Verify retained identification outputs and publish a stage manifest."""
    input:
        retained=identification_verification_inputs,
        qc=IDENTIFICATION_QC_INPUTS,
        assembly=str(OUTPUT / "assembly_manifest.json"),
        verifier=config["path"]["scripts"] + "/verify_stage.py",
    output:
        manifest=str(OUTPUT / "identification_manifest.json"),
    log:
        config["path"]["log"] + "/identification_verification.log",
    conda:
        config["path"]["envs"] + "/coda.yaml"
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["tiny"],
    params:
        spec=str(OUTPUT / "identification_spec.yaml"),
        run_id=config["run_id"],
    shell:
        r"""
        set -euo pipefail

        python -u {input.verifier:q} \
            --manifest {output.manifest:q} \
            --spec {params.spec:q} \
            --run-id {params.run_id:q} \
            >{log:q} 2>&1
        """


rule IDENTIFICATION:
    input:
        rules.verify_identification.output.manifest,
