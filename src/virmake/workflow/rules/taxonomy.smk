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
        db_flag=config["path"]["database"]["vcontact3"] + "/flag",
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
        db_path=config["path"]["database"]["vcontact3"],
        output_path=config["path"]["output"] + "/vcontact3",
        vOTU_prefix=config["dereplication"]["vOTU_prefix"],
        vOTU_suffix=config["dereplication"]["vOTU_suffix"],
    shell:
        """
        db_version=$(basename {params.db_path}/*.json .json)

        vcontact3 run \
            --nucleotide {input.genomes} \
            --output {params.output_path} \
            --threads {threads} \
            --db-path {params.db_path} \
            --db-domain {params.db_domain} \
            --db-version "$db_version" \
            --no-progress \
            --force-overwrite \
            --verbose \
            &>{log}

        awk -F',' 'NR==1 || $1 ~ /^{params.vOTU_prefix}.*{params.vOTU_suffix}$/' {output.final_assignments} >{output.vOTU_assignments}
        """
