from pathlib import Path

VCONTACT3_ROOT = Path(config["db_root"]).expanduser().resolve() / "vcontact3"
VCONTACT3_CHECK = config["path"]["output"] + "/database_checks/vcontact3.json"
VCONTACT3_METADATA = config["path"]["output"] + "/database_setup/vcontact3.json"


# TAXONOMIC ANALYSIS


rule TAXONOMY:
    input:
        config["path"]["output"] + "/vcontact3/vOTU_assignments.csv",
    output:
        config["path"]["temp"] + "/finished_TAXONOMY",
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["tiny"],
    shell:
        """
        touch {output}
        """


rule vcontact3:
    # Performs Taxonomic annotation with vConTACT3
    input:
        genomes=config["path"]["output"] + "/identification/galah/vOTUs.fasta",
        database_check=VCONTACT3_CHECK,
        database_metadata=VCONTACT3_METADATA,
    output:
        final_assignments=config["path"]["output"]
        + "/vcontact3/exports/final_assignments.csv",
        vOTU_assignments=config["path"]["output"] + "/vcontact3/vOTU_assignments.csv",
        performance_metrics=config["path"]["output"]
        + "/vcontact3/exports/performance_metrics.csv",
    log:
        config["path"]["log"] + "/vcontact3.log",
    benchmark:
        config["path"]["benchmark"] + "/vcontact3.txt"
    shadow:
        "minimal"
    conda:
        config["path"]["envs"] + "/vcontact3.yaml"
    threads: config["threads"]
    resources:
        mem_mb=config["memory"]["big"],
        runtime=config["time"]["big"],
    params:
        db_domain="prokaryotes",
        db_path=str(VCONTACT3_ROOT / "data"),
        output_path=config["path"]["output"] + "/vcontact3",
        vOTU_prefix=config["dereplication"]["vOTU_prefix"],
        vOTU_suffix=config["dereplication"]["vOTU_suffix"],
    shell:
        r"""
        db_version=$(
            python -c \
                'import json, sys; print(json.load(open(sys.argv[1]))["resolved_release"])' \
                {input.database_metadata:q}
        )

        vcontact3 run \
            --nucleotide {input.genomes:q} \
            --output {params.output_path:q} \
            --threads {threads} \
            --db-path {params.db_path:q} \
            --db-domain {params.db_domain:q} \
            --db-version "$db_version" \
            --no-progress \
            --force-overwrite \
            --verbose \
            >{log:q} 2>&1

        awk -F',' \
            'NR==1 || $1 ~ /^{params.vOTU_prefix}.*{params.vOTU_suffix}$/' \
            {output.final_assignments:q} >{output.vOTU_assignments:q}
        """
