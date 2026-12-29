from pathlib import Path

import yaml

from virmake import __version__
from scripts.function_spec import function_artifacts, build_function_spec
from scripts.function_provenance import write_function_provenance

FUNCTION_OUTPUT = Path(config["path"]["output"])


def function_verification_inputs(wildcards):
    checkpoint_job = checkpoints.write_function_spec.get()
    return [
        str(checkpoint_job.output.spec),
        *(
            str(FUNCTION_OUTPUT / artifact["path"])
            for artifact in function_artifacts(FUNCTION_OUTPUT)
        ),
    ]


DRAM_CHECK = config["path"]["output"] + "/database_checks/dram.json"
DRAM_CONFIG = config["path"]["output"] + "/database_setup/dram.config"


# FUNCTIONAL ANALYSIS
rule FUNCTION:
    input:
        str(FUNCTION_OUTPUT / "function_manifest.json"),


rule dramv_annotate:
    """Annotate in owned scratch and publish native scientific outputs."""
    input:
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
        database_check=DRAM_CHECK,
        DRAM_config=DRAM_CONFIG,
        runner=config["path"]["scripts"] + "/run_dram.py",
        publisher=config["path"]["scripts"] + "/publish_identification.py",
        geometry=config["path"]["scripts"] + "/publish_mapping.py",
        provenance=config["path"]["scripts"] + "/assembly_provenance.py",
        mapping_validation=config["path"]["scripts"] + "/mapping_validation.py",
        preparation_execution=rules.virsorter_for_dram.output.execution,
    output:
        dir=directory(config["path"]["output"] + "/DRAMv/annotations"),
        inventory=(config["path"]["output"] + "/function/annotations_inventory.json"),
    log:
        config["path"]["log"] + "/DRAMv.log",
    benchmark:
        config["path"]["benchmark"] + "/DRAMv.txt"
    conda:
        config["path"]["envs"] + "/DRAMv.yaml"
    threads: config["threads"]
    resources:
        mem_mb=config["memory"]["big"],
        runtime=config["time"]["long"],
    params:
        min_contig_size=config["min_contig_size"],
        workdir=(config["path"]["output"] + "/function/work/dramv_annotate/cohort"),
        native_log=config["path"]["log"] + "/DRAMv/annotate.log",
    shell:
        r"""
        python -u {input.runner:q} annotate \
            --input {input.vs_seqs:q} \
            --viral-annotations {input.vs_annotations:q} \
            --config {input.DRAM_config:q} \
            --threads {threads} \
            --min-contig-size {params.min_contig_size} \
            --workdir {params.workdir:q} \
            --collection {output.dir:q} \
            --inventory {output.inventory:q} \
            --native-log {params.native_log:q} \
            --upstream-execution {input.preparation_execution:q} \
            >{log:q} 2>&1
        """


rule dramv_distill:
    """Distill published annotations without merging producer scheduling."""
    input:
        annotation_collection=rules.dramv_annotate.output.dir,
        annotation_inventory=rules.dramv_annotate.output.inventory,
        database_check=DRAM_CHECK,
        DRAM_config=DRAM_CONFIG,
        runner=config["path"]["scripts"] + "/run_dram.py",
        publisher=config["path"]["scripts"] + "/publish_identification.py",
        geometry=config["path"]["scripts"] + "/publish_mapping.py",
        provenance=config["path"]["scripts"] + "/assembly_provenance.py",
        mapping_validation=config["path"]["scripts"] + "/mapping_validation.py",
    output:
        dir=directory(config["path"]["output"] + "/DRAMv/distilled"),
        inventory=(config["path"]["output"] + "/function/distilled_inventory.json"),
    log:
        config["path"]["log"] + "/DRAMv_distill.log",
    benchmark:
        config["path"]["benchmark"] + "/DRAMv_distill.txt"
    conda:
        config["path"]["envs"] + "/DRAMv.yaml"
    resources:
        mem_mb=config["memory"]["tiny"],
        runtime=config["time"]["tiny"],
    params:
        annotations=(config["path"]["output"] + "/DRAMv/annotations/annotations.tsv"),
        workdir=(config["path"]["output"] + "/function/work/dramv_distill/cohort"),
        native_log=config["path"]["log"] + "/DRAMv/distill.log",
    shell:
        r"""
        python -u {input.runner:q} distill \
            --input {params.annotations:q} \
            --config {input.DRAM_config:q} \
            --workdir {params.workdir:q} \
            --collection {output.dir:q} \
            --inventory {output.inventory:q} \
            --native-log {params.native_log:q} \
            --upstream-execution {input.annotation_inventory:q} \
            >{log:q} 2>&1
        """


rule write_function_provenance:
    input:
        annotation_collection=rules.dramv_annotate.output.dir,
        annotation_inventory=rules.dramv_annotate.output.inventory,
        distilled_collection=rules.dramv_distill.output.dir,
        distilled_inventory=rules.dramv_distill.output.inventory,
        database_check=DRAM_CHECK,
        dram_config=DRAM_CONFIG,
        viral_sequences=(
            config["path"]["output"]
            + "/identification/virsorter2_for_dram"
            + "/final-viral-combined-for-dramv.fa"
        ),
        viral_annotations=(
            config["path"]["output"]
            + "/identification/virsorter2_for_dram"
            + "/viral-affi-contigs-for-dramv.tab"
        ),
        builder=config["path"]["scripts"] + "/function_provenance.py",
        contract=config["path"]["scripts"] + "/function_spec.py",
        json_writer=config["path"]["scripts"] + "/assembly_provenance.py",
        evidence_reader=config["path"]["scripts"] + "/identification_provenance.py",
        preparation_execution=rules.virsorter_for_dram.output.execution,
        cohort_state=rules.describe_votu_cohort.output.state,
        cohort_helper=config["path"]["scripts"] + "/cohort_state.py",
    output:
        provenance=str(FUNCTION_OUTPUT / "function/provenance.json"),
    params:
        producer_version=__version__,
        scientific_parameters={
            "annotation": {
                "threads": config["threads"],
                "min_contig_size": config["min_contig_size"],
            },
            "distillation": {
                "command": "DRAM-v.py distill",
            },
        },
    run:
        write_function_provenance(
            output.provenance,
            output_dir=FUNCTION_OUTPUT,
            producer_version=params.producer_version,
            database_check=input.database_check,
            dram_config=input.dram_config,
            viral_sequences=input.viral_sequences,
            viral_annotations=input.viral_annotations,
            parameters=dict(params.scientific_parameters),
        )


checkpoint write_function_spec:
    input:
        contract=config["path"]["scripts"] + "/function_spec.py",
        provenance=rules.write_function_provenance.output.provenance,
        annotation_inventory=rules.dramv_annotate.output.inventory,
        distilled_inventory=rules.dramv_distill.output.inventory,
        annotation_collection=rules.dramv_annotate.output.dir,
        distilled_collection=rules.dramv_distill.output.dir,
    output:
        spec=str(FUNCTION_OUTPUT / "function_spec.yaml"),
    run:
        specification = build_function_spec(
            function_artifacts(FUNCTION_OUTPUT),
            __version__,
        )
        destination = Path(output.spec)
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(
            yaml.safe_dump(specification, sort_keys=False),
            encoding="utf-8",
        )


rule verify_function:
    input:
        retained=function_verification_inputs,
    output:
        manifest=str(FUNCTION_OUTPUT / "function_manifest.json"),
    log:
        config["path"]["log"] + "/function_verification.log",
    conda:
        config["path"]["envs"] + "/coda.yaml"
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["tiny"],
    params:
        spec=str(FUNCTION_OUTPUT / "function_spec.yaml"),
        run_id=config["run_id"],
    shell:
        r"""
        set -euo pipefail

        temporary=$(mktemp -d "$(dirname {output.manifest:q})/.function-verify.XXXXXX")
        trap 'rm -rf -- "$temporary"' EXIT

        # The temporary manifest must be beside the public manifest so
        # recorded artifact paths have the same base directory.
        candidate="$(dirname {output.manifest:q})/$(basename "$temporary").json"
        trap 'rm -rf -- "$temporary"; rm -f -- "$candidate"' EXIT

        workflow-coda verify "$candidate" \
            --spec {params.spec:q} \
            --run-id {params.run_id:q} \
            --on-failure fail \
            >{log:q} 2>&1

        mv -f -- "$candidate" {output.manifest:q}
        """
