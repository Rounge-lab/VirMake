from pathlib import Path

import yaml

from virmake import __version__
from scripts.function_spec import (
    build_function_spec,
    function_artifacts,
    require_regular,
)

FUNCTION_OUTPUT = Path(config["path"]["output"])

DRAM_CHECK = str(FUNCTION_OUTPUT / "database_checks/dram.json")
DRAM_CONFIG = str(FUNCTION_OUTPUT / "database_setup/dram.config")


rule FUNCTION:
    input:
        str(FUNCTION_OUTPUT / "function_manifest.json"),


rule run_function:
    """Run DRAM annotation, GenBank publication, and distillation together."""
    input:
        vs_annotations=str(
            FUNCTION_OUTPUT
            / "identification/virsorter2_for_dram"
            / "viral-affi-contigs-for-dramv.tab"
        ),
        vs_seqs=str(
            FUNCTION_OUTPUT
            / "identification/virsorter2_for_dram"
            / "final-viral-combined-for-dramv.fa"
        ),
        reference=str(FUNCTION_OUTPUT / "identification/galah/vOTUs.fasta"),
        cohort_state=str(FUNCTION_OUTPUT / "identification/galah/cohort_state.json"),
        preparation=str(
            FUNCTION_OUTPUT
            / "identification/work/evidence"
            / "virsorter2_for_dram.execution.json"
        ),
        database_check=DRAM_CHECK,
        dram_config=DRAM_CONFIG,
        runner=config["path"]["scripts"] + "/run_function.py",
        native_helpers=config["path"]["scripts"] + "/run_dram.py",
        genbank_helper=config["path"]["scripts"] + "/function_genbank.py",
        provenance_helper=(config["path"]["scripts"] + "/function_provenance.py"),
        contract=config["path"]["scripts"] + "/function_spec.py",
        cohort_helper=config["path"]["scripts"] + "/cohort_state.py",
        publisher=config["path"]["scripts"] + "/publish_identification.py",
        geometry=config["path"]["scripts"] + "/publish_mapping.py",
        json_writer=config["path"]["scripts"] + "/assembly_provenance.py",
        evidence_reader=(config["path"]["scripts"] + "/identification_provenance.py"),
        mapping_validation=(config["path"]["scripts"] + "/mapping_validation.py"),
    output:
        annotations=directory(str(FUNCTION_OUTPUT / "function/DRAMv/annotations")),
        genbank=directory(str(FUNCTION_OUTPUT / "function/DRAMv/genbank")),
        distilled=directory(str(FUNCTION_OUTPUT / "function/DRAMv/distilled")),
        provenance=str(FUNCTION_OUTPUT / "function/provenance.json"),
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
        output_dir=str(FUNCTION_OUTPUT),
        workdir=str(FUNCTION_OUTPUT / "function/work/DRAMv/cohort"),
        annotation_log=config["path"]["log"] + "/DRAMv/annotate.log",
        distillation_log=config["path"]["log"] + "/DRAMv/distill.log",
        min_contig_size=config["min_contig_size"],
        producer_version=__version__,
    shell:
        r"""
        set -euo pipefail

        python -u {input.runner:q} \
            --output-dir {params.output_dir:q} \
            --workdir {params.workdir:q} \
            --input {input.vs_seqs:q} \
            --viral-annotations {input.vs_annotations:q} \
            --reference {input.reference:q} \
            --cohort-state {input.cohort_state:q} \
            --preparation {input.preparation:q} \
            --database-check {input.database_check:q} \
            --config {input.dram_config:q} \
            --annotation-log {params.annotation_log:q} \
            --distillation-log {params.distillation_log:q} \
            --threads {threads} \
            --min-contig-size {params.min_contig_size} \
            --producer-version {params.producer_version:q} \
            >{log:q} 2>&1
        """


rule write_function_spec:
    """Build verification declarations from completed producer provenance."""
    input:
        contract=config["path"]["scripts"] + "/function_spec.py",
        evidence_reader=(config["path"]["scripts"] + "/identification_provenance.py"),
        provenance=rules.run_function.output.provenance,
        annotations=rules.run_function.output.annotations,
        genbank=rules.run_function.output.genbank,
        distilled=rules.run_function.output.distilled,
    output:
        spec=str(FUNCTION_OUTPUT / "function_spec.yaml"),
    run:
        import os
        import tempfile

        artifacts = function_artifacts(FUNCTION_OUTPUT)
        # Retained auxiliary files are required even though they do not
        # receive individual coda content-verification declarations.
        for artifact in artifacts:
            require_regular(FUNCTION_OUTPUT / artifact["path"])
        specification = build_function_spec(artifacts, __version__)
        destination = Path(output.spec)
        destination.parent.mkdir(parents=True, exist_ok=True)
        temporary = None
        try:
            with tempfile.NamedTemporaryFile(
                mode="w",
                encoding="utf-8",
                dir=destination.parent,
                prefix=f".{destination.name}.",
                delete=False,
            ) as handle:
                temporary = Path(handle.name)
                yaml.safe_dump(
                    specification,
                    handle,
                    sort_keys=False,
                )
            os.replace(temporary, destination)
        finally:
            if temporary is not None:
                temporary.unlink(missing_ok=True)


rule verify_function:
    input:
        spec=rules.write_function_spec.output.spec,
        provenance=rules.run_function.output.provenance,
        annotations=rules.run_function.output.annotations,
        genbank=rules.run_function.output.genbank,
        distilled=rules.run_function.output.distilled,
        contract=config["path"]["scripts"] + "/function_spec.py",
        evidence_reader=(config["path"]["scripts"] + "/identification_provenance.py"),
        verifier=config["path"]["scripts"] + "/verify_stage.py",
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
        run_id=config["run_id"],
    run:
        # Read only after the explicitly declared producer has completed.
        # This enforces retention without verifying auxiliary file contents.
        for artifact in function_artifacts(FUNCTION_OUTPUT):
            require_regular(FUNCTION_OUTPUT / artifact["path"])
        shell(r"""
            set -euo pipefail

            python -u {input.verifier:q} \
                --manifest {output.manifest:q} \
                --spec {input.spec:q} \
                --run-id {params.run_id:q} \
                >{log:q} 2>&1
            """)
