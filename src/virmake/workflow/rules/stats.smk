from scripts.workflow_utils import get_samples, read_sample_ids
from pathlib import Path

import yaml

from virmake import __version__
from scripts.cohort_state import read_cohort_state
from scripts.stats_spec import build_stats_spec, stats_artifact_paths
from scripts.stats_provenance import write_stats_provenance

STATS_OUTPUT = Path(config["path"]["output"])


def stats_retained_dependencies(wildcards):
    return [str(STATS_OUTPUT / path) for path in stats_artifact_paths()]


stats_sample_table, STATS_SAMPLE = get_samples(config["path"]["samples"])
MAPPING_SAMPLE = read_sample_ids(stats_sample_table)


def stats_flagstat_inputs(wildcards):
    if not config["rule_inclusion"]["stats"]["mapping"]:
        return []

    job = checkpoints.describe_votu_cohort.get()
    cohort = read_cohort_state(job.output.state)

    if cohort["state"] == "empty":
        return []

    return [
        str(STATS_OUTPUT / f"mapping/flagstat/{sample}_flagstat.txt")
        for sample in MAPPING_SAMPLE
    ]


def stats_mapping_cohort_inputs(wildcards):
    if not config["rule_inclusion"]["stats"]["mapping"]:
        return []

    job = checkpoints.describe_votu_cohort.get()
    return [str(job.output.state)]


rule STATS:
    input:
        str(STATS_OUTPUT / "stats_manifest.json"),


rule get_vOTU_stats:
    """
    Gathers info on vOTUs.
    """
    input:
        taxonomy=(config["path"]["output"] + "/taxonomy/vcontact3/vOTU_assignments.csv"),
        gathered_specs=(
            config["path"]["output"] + "/identification/galah/prediction_quality.tsv"
        ),
        derep_file=(config["path"]["output"] + "/identification/galah/clusters.tsv"),
        contig_id_file=(
            config["path"]["output"] + "/identification/galah/old_to_new_ids.tsv"
        ),
        rel_abund=(
            config["path"]["output"] + "/mapping/rel_abundance_table.tsv"
            if config["rule_inclusion"]["stats"]["mapping"]
            else []
        ),
        # instrain_by_genome=config["path"]["output"]+"/"
        # DRAM_annotations=config["path"]["output"]+"/DRAMv/annotations/annotations.tsv" if config["run_DRAMv"] else [],
        DRAM_distilled_stats=(
            rules.run_function.output.distilled
            if config["rule_inclusion"]["stats"]["dramv"]
            else []
        ),
        publication_helper=config["path"]["scripts"] + "/stats_execution.py",
        publisher=config["path"]["scripts"] + "/publish_identification.py",
        json_writer=config["path"]["scripts"] + "/assembly_provenance.py",
        provirus_helper=config["path"]["scripts"] + "/stats_provirus.py",
    output:
        vOTU_stats=config["path"]["output"] + "/statistics/vOTU_stats.tsv",
        execution=temp(
            config["path"]["output"]
            + "/statistics/work/evidence/vOTU_stats.execution.json"
        ),
    script:
        config["path"]["scripts"] + "/get_vOTU_stats.py"


rule get_sample_stats:
    """
    Gathers info on samples.
    """
    input:
        virus_id_tables=expand(
            config["path"]["output"]
            + "/identification/predictions/{sample}/gathered_quality_tables.tsv",
            sample=STATS_SAMPLE,
        ),
        mq_report=(
            config["path"]["output"] + "/assembly/metaquast/report.tsv"
            if config["rule_inclusion"]["stats"]["metaquast"]
            else []
        ),
        rel_abund=(
            config["path"]["output"] + "/mapping/rel_abundance_table.tsv"
            if config["rule_inclusion"]["stats"]["mapping"]
            else []
        ),
        flagstat=stats_flagstat_inputs,
        mapping_cohort=stats_mapping_cohort_inputs,
        cohort_helper=config["path"]["scripts"] + "/cohort_state.py",
        publication_helper=config["path"]["scripts"] + "/stats_execution.py",
        publisher=config["path"]["scripts"] + "/publish_identification.py",
        json_writer=config["path"]["scripts"] + "/assembly_provenance.py",
        provirus_helper=config["path"]["scripts"] + "/stats_provirus.py",
    output:
        sample_stats=config["path"]["output"] + "/statistics/sample_stats.tsv",
        execution=temp(
            config["path"]["output"]
            + "/statistics/work/evidence/sample_stats.execution.json"
        ),
    params:
        sample_ids=list(STATS_SAMPLE),
        mapping_sample_ids=(
            list(MAPPING_SAMPLE)
            if config["rule_inclusion"]["stats"]["mapping"]
            else []
        ),
    script:
        config["path"]["scripts"] + "/get_sample_stats.py"


rule write_stats_provenance:
    """Record declared aggregate inputs without scheduling unrelated stages."""
    input:
        sheet=config["path"]["samples"],
        builder=config["path"]["scripts"] + "/stats_provenance.py",
        contract=config["path"]["scripts"] + "/stats_spec.py",
        json_writer=config["path"]["scripts"] + "/assembly_provenance.py",
        votu_stats=rules.get_vOTU_stats.output.vOTU_stats,
        sample_stats=rules.get_sample_stats.output.sample_stats,
        taxonomy=rules.get_vOTU_stats.input.taxonomy,
        gathered_specs=rules.get_vOTU_stats.input.gathered_specs,
        derep_file=rules.get_vOTU_stats.input.derep_file,
        contig_id_file=rules.get_vOTU_stats.input.contig_id_file,
        virus_id_tables=rules.get_sample_stats.input.virus_id_tables,
        mq_report=rules.get_sample_stats.input.mq_report,
        rel_abund=rules.get_sample_stats.input.rel_abund,
        flagstat=rules.get_sample_stats.input.flagstat,
        dram_stats=rules.get_vOTU_stats.input.DRAM_distilled_stats,
        votu_execution=rules.get_vOTU_stats.output.execution,
        sample_execution=rules.get_sample_stats.output.execution,
        mapping_cohort=rules.get_sample_stats.input.mapping_cohort,
    output:
        provenance=str(STATS_OUTPUT / "statistics/provenance.json"),
    params:
        producer_version=__version__,
        sample_ids=list(STATS_SAMPLE),
        mapping_sample_ids=(
            list(MAPPING_SAMPLE)
            if config["rule_inclusion"]["stats"]["mapping"]
            else []
        ),
        inclusion={
            name: config["rule_inclusion"]["stats"][name]
            for name in ("mapping", "metaquast", "dramv")
        },
    run:
        write_stats_provenance(
            output.provenance,
            producer_version=params.producer_version,
            output_dir=STATS_OUTPUT,
            sample_ids=list(params.sample_ids),
            mapping_sample_ids=list(params.mapping_sample_ids),
            inclusion=dict(params.inclusion),
            declared_inputs={
                "taxonomy": [str(input.taxonomy)],
                "prediction_quality": [str(input.gathered_specs)],
                "clusters": [str(input.derep_file)],
                "votu_id_mapping": [str(input.contig_id_file)],
                "sample_prediction_quality": list(input.virus_id_tables),
                "metaquast": ([str(input.mq_report)] if input.mq_report else []),
                "relative_abundance": (
                    [str(input.rel_abund)] if input.rel_abund else []
                ),
                "flagstat": list(input.flagstat),
                "dram_statistics": (
                    [str(Path(str(input.dram_stats)) / "vMAG_stats.tsv")]
                    if input.dram_stats
                    else []
                ),
                "mapping_cohort": list(input.mapping_cohort),
            },
            execution_records={
                "votu-stats": str(input.votu_execution),
                "sample-stats": str(input.sample_execution),
            },
        )


rule write_stats_spec:
    input:
        contract=config["path"]["scripts"] + "/stats_spec.py",
    output:
        spec=str(STATS_OUTPUT / "stats_spec.yaml"),
    run:
        destination = Path(output.spec)
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(
            yaml.safe_dump(
                build_stats_spec(__version__),
                sort_keys=False,
            ),
            encoding="utf-8",
        )


rule verify_stats:
    input:
        spec=rules.write_stats_spec.output.spec,
        retained=stats_retained_dependencies,
        verifier=config["path"]["scripts"] + "/verify_stage.py",
    output:
        manifest=str(STATS_OUTPUT / "stats_manifest.json"),
    log:
        config["path"]["log"] + "/stats_verification.log",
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
