from pathlib import Path

import yaml

from virmake import __version__
from scripts.taxonomy_spec import build_taxonomy_spec, taxonomy_artifact_paths

OUTPUT = Path(config["path"]["output"])
VCONTACT3_ROOT = Path(config["db_root"]).expanduser().resolve() / "vcontact3"
VCONTACT3_CHECK = str(OUTPUT / "database_checks/vcontact3.json")
VCONTACT3_METADATA = str(OUTPUT / "database_setup/vcontact3.json")


def taxonomy_dependencies(wildcards):
    return [str(OUTPUT / path) for path in taxonomy_artifact_paths()]


rule TAXONOMY:
    input:
        str(OUTPUT / "taxonomy_manifest.json"),


rule vcontact3:
    input:
        genomes=str(OUTPUT / "identification/galah/vOTUs.fasta"),
        identification=str(OUTPUT / "identification_manifest.json"),
        database_check=VCONTACT3_CHECK,
        database_metadata=VCONTACT3_METADATA,
        runner=config["path"]["scripts"] + "/run_taxonomy.py",
        publisher=config["path"]["scripts"] + "/publish_identification.py",
        tool_provenance=config["path"]["scripts"] + "/assembly_provenance.py",
        contract=config["path"]["scripts"] + "/taxonomy_spec.py",
        cohort_helper=config["path"]["scripts"] + "/cohort_state.py",
    output:
        artifacts=[str(OUTPUT / path) for path in taxonomy_artifact_paths()],
    log:
        config["path"]["log"] + "/vcontact3.log",
    benchmark:
        config["path"]["benchmark"] + "/vcontact3.txt"
    conda:
        config["path"]["envs"] + "/vcontact3.yaml"
    threads: config["threads"]
    resources:
        mem_mb=config["memory"]["big"],
        runtime=config["time"]["big"],
    params:
        output=str(OUTPUT),
        database=str(VCONTACT3_ROOT / "data"),
        prefix=str(config["dereplication"]["vOTU_prefix"]),
        suffix=str(config["dereplication"]["vOTU_suffix"]),
        producer_version=__version__,
    shell:
        r"""
        set -euo pipefail
        python -u {input.runner:q} \
            --output {params.output:q} \
            --genomes {input.genomes:q} \
            --database {params.database:q} \
            --database-metadata {input.database_metadata:q} \
            --database-check {input.database_check:q} \
            --identification-manifest {input.identification:q} \
            --threads {threads} \
            --prefix={params.prefix:q} \
            --suffix={params.suffix:q} \
            --producer-version {params.producer_version:q} \
            >{log:q} 2>&1
        """


rule write_taxonomy_spec:
    input:
        contract=config["path"]["scripts"] + "/taxonomy_spec.py",
    output:
        spec=str(OUTPUT / "taxonomy_spec.yaml"),
    run:
        destination = Path(output.spec)
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(
            yaml.safe_dump(build_taxonomy_spec(__version__), sort_keys=False),
            encoding="utf-8",
        )


rule verify_taxonomy:
    input:
        spec=rules.write_taxonomy_spec.output.spec,
        retained=taxonomy_dependencies,
        identification=str(OUTPUT / "identification_manifest.json"),
        verifier=config["path"]["scripts"] + "/verify_stage.py",
    output:
        manifest=str(OUTPUT / "taxonomy_manifest.json"),
    log:
        config["path"]["log"] + "/taxonomy_verification.log",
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
