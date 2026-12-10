from pathlib import Path

import yaml

identifier = config["identifier"]

REFSEQ_DEFINITION = (
    Path(config["path"]["database_definitions"]) / "refseq-viral-fasta.yaml"
)
REFSEQ_DECLARATION = yaml.safe_load(REFSEQ_DEFINITION.read_text())
REFSEQ_VOLUME_PATHS = [entry["path"] for entry in REFSEQ_DECLARATION["downloads"]]

REFSEQ_REFERENCE_PATH = (
    config["path"]["output"] + "/database_setup/refseq-viral-fasta.path"
)
REFSEQ_METADATA_PATH = (
    config["path"]["output"] + "/database_setup/refseq-viral-fasta.json"
)


rule SETUP_DB:
    input:
        REFSEQ_REFERENCE_PATH if config["rule_inclusion"]["all"]["metaquast"] else [],
        config["path"]["database"][identifier] + "/flag"
        if config["rule_inclusion"]["all"]["identification"]
        else [],
        config["path"]["database"]["checkv"]
        if config["rule_inclusion"]["all"]["identification"]
        else [],
        config["path"]["database"]["vcontact2"] + "/flag"
        if config["rule_inclusion"]["all"]["taxonomy"]
        else [],
        config["path"]["database"]["INPHARED"] + "/vConTACT2_proteins.faa"
        if config["rule_inclusion"]["all"]["taxonomy"]
        else [],
        config["path"]["database"]["INPHARED"] + "/data_excluding_refseq.tsv"
        if config["rule_inclusion"]["all"]["taxonomy"]
        else [],
        config["path"]["database"]["INPHARED"] + "/vConTACT2_gene_to_genome.csv"
        if config["rule_inclusion"]["all"]["taxonomy"]
        else [],
        config["path"]["database"]["DRAM"] + "/DRAM.config"
        if config["rule_inclusion"]["all"]["function"]
        else [],
    output:
        config["path"]["temp"] + "/finished_DB",
    shell:
        "touch {output}"


rule refseq:
    input:
        definition=str(REFSEQ_DEFINITION),
        builder=config["path"]["scripts"] + "/refseq_fasta.py",
        provenance=config["path"]["scripts"] + "/assembly_provenance.py",
    output:
        reference_path=REFSEQ_REFERENCE_PATH,
        metadata=REFSEQ_METADATA_PATH,
    log:
        config["path"]["log"] + "/refseq_db.log",
    conda:
        config["path"]["envs"] + "/dbmgr.yaml"
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["big"],
    params:
        root=config["db_root"],
        volumes=REFSEQ_VOLUME_PATHS,
        version="238-fasta1",
    shell:
        r"""
        (
            STAGE=$(dbmgr fetch \
                --definition {input.definition:q} \
                --root {params.root:q})

            if [ -n "$STAGE" ]; then
                volume_args=()
                for volume in {params.volumes:q}; do
                    volume_args+=(--volume "$STAGE/inputs/$volume")
                done

                python {input.builder:q} \
                    "${{volume_args[@]}}" \
                    --output "$STAGE/outputs/viral_refseq.fna"

                dbmgr publish \
                    --stage "$STAGE" \
                    --file viral_refseq.fna
            fi

            REFSEQ=$(dbmgr resolve \
                --root {params.root:q} \
                --name refseq-viral-fasta \
                --version {params.version:q} \
                --path viral_refseq.fna)

            test -n "$REFSEQ"
            case "$REFSEQ" in
                /*) ;;
                *)
                    echo "ERROR: dbmgr resolve did not return an absolute path" >&2
                    exit 1
                    ;;
            esac
            test -f "$REFSEQ"

            mkdir -p "$(dirname {output.reference_path:q})"
            printf '%s\n' "$REFSEQ" >{output.reference_path:q}

            python {input.provenance:q} reference \
                --fasta "$REFSEQ" \
                --database-version {params.version:q} \
                --output {output.metadata:q}
        ) >{log:q} 2>&1
        """


rule vibrant_db:
    output:
        db_dir=directory(config["path"]["database"]["vibrant"]),
        flag=config["path"]["database"]["vibrant"] + "/flag",
    conda:
        config["path"]["envs"] + "/vibrant.yaml"
    shell:
        """
        download-db.sh {output.db_dir}
        touch {output.flag}
        """


rule genomad_db:
    output:
        dir=directory(config["path"]["database"]["genomad"]),
        version=config["path"]["database"]["genomad"] + "/genomad_db/version.txt",
        flag=config["path"]["database"]["genomad"] + "/flag",
    conda:
        config["path"]["envs"] + "/genomad.yaml"
    threads: 1
    shell:
        """
        genomad download-database {output.dir}/.
        touch {output.flag}
        """


rule vs2_db:
    output:
        dir=directory(config["path"]["database"]["virsorter2"]),
        flag=config["path"]["database"]["virsorter2"] + "/flag",
    conda:
        config["path"]["envs"] + "/virsorter2.yaml"
    threads: 4
    shell:
        """
        virsorter setup -d {output.dir} -j {threads}
        touch {output.flag}
        """


rule checkv_db:
    output:
        dir=directory(config["path"]["database"]["checkv"]),
        flag=config["path"]["database"]["checkv"] + "/flag",
    log:
        config["path"]["log"] + "/checkv_db/checkv_db.log",
    conda:
        config["path"]["envs"] + "/checkv.yaml"
    threads: 8
    params:
        db_dir=config["path"]["database"]["checkv"] + "/checkv-db-v1.5",
    shell:
        """
        checkv download_database {output.dir}
        diamond makedb --in {params.db_dir}/genome_db/checkv_reps.faa \
            --db {params.db_dir}/genome_db/checkv_reps --threads {threads} &>{log}
        touch {output.flag}
        """


rule DRAMv_db:
    output:
        dram_config=config["path"]["database"]["DRAM"] + "/DRAM.config",
        dram_dir=directory(config["path"]["database"]["DRAM"]),
    # Downloads DRAMv databases.
    # If Users want to skip this simply add a # symbol in front of:
    # directory(config["path"]["database"]["DRAM"]+"/DRAM_data"),
    # Keep in mind that the pipeline needs this to run.
    # If downloaded independantly, simply add it to the config with same folder structure
    # include the DRAM.config from DRAMv here also.
    # VOGDB is repacked because DRAM 1.5.0 expects the .hmm files at the top
    # level of the tarball, while the release nests them in hmm/ (DRAM #340).
    # dbCAN needs no handling here: the dead bcb.unl.edu host is rewritten by
    # workflow/envs/DRAMv.post-deploy.sh.
    conda:
        config["path"]["envs"] + "/DRAMv.yaml"
    threads: 2
    resources:
        mem_mb=config["memory"]["big"],
        runtime=config["time"]["normal"],
    params:
        dl_dir=config["path"]["database"]["DRAM"] + "_downloads",
        vog_url="https://fileshare.lisc.univie.ac.at/vog/latest/vog.hmm.tar.gz",
    shell:
        """
        mkdir -p {output.dram_dir}/vogdb {params.dl_dir}

        wget -nv --tries=3 --timeout=60 \
            -O {params.dl_dir}/vog.hmm.tar.gz "{params.vog_url}"
        if ! gzip -t {params.dl_dir}/vog.hmm.tar.gz; then
            echo "ERROR: VOGDB download is not a valid gzip archive - URL moved?" >&2
            exit 1
        fi
        rm -rf {params.dl_dir}/vog_unpack
        mkdir -p {params.dl_dir}/vog_unpack
        tar xzf {params.dl_dir}/vog.hmm.tar.gz -C {params.dl_dir}/vog_unpack
        if [ -d {params.dl_dir}/vog_unpack/hmm ]; then
            hmm_dir={params.dl_dir}/vog_unpack/hmm
        else
            hmm_dir={params.dl_dir}/vog_unpack
        fi
        n_hmm=$(find "$hmm_dir" -maxdepth 1 -name '*.hmm' | wc -l)
        if [ "$n_hmm" -eq 0 ]; then
            echo "ERROR: no .hmm files found in the VOGDB archive" >&2
            exit 1
        fi
        echo "VOGDB: repacking $n_hmm HMM profiles"
        tar czf {output.dram_dir}/vogdb/vog.hmm.tar.gz -C "$hmm_dir" .
        rm -rf {params.dl_dir}/vog_unpack {params.dl_dir}/vog.hmm.tar.gz

        DRAM-setup.py prepare_databases --output_dir {output.dram_dir} \
            --verbose --skip_uniref --threads {threads} \
            --vogdb_loc {output.dram_dir}/vogdb/vog.hmm.tar.gz
        DRAM-setup.py export_config --output_file {output.dram_config}
        """


rule Vcontact2:
    output:
        config["path"]["database"]["vcontact2"] + "/flag",
    conda:
        config["path"]["envs"] + "/vcontact2.yaml"
    shell:
        "touch {output}"


rule vcontact3_db:
    output:
        config["path"]["database"]["vcontact3"] + "/flag",
    conda:
        config["path"]["envs"] + "/vcontact3.yaml"
    threads: 1
    params:
        version=config["vcontact3"]["db_version"],
        db_path=config["path"]["database"]["vcontact3"],
    shell:
        "vcontact3 prepare_databases --get-version {params.version} -s {params.db_path} && touch {output}"


rule inphared_db:
    output:
        dir=directory(config["path"]["database"]["INPHARED"]),
        g2g=config["path"]["database"]["INPHARED"] + "/vConTACT2_gene_to_genome.csv",
        prot=config["path"]["database"]["INPHARED"] + "/vConTACT2_proteins.faa",
        exclref=config["path"]["database"]["INPHARED"] + "/data_excluding_refseq.tsv",
        version=config["path"]["database"]["INPHARED"] + "/version.txt",
    params:
        version="1May2023",
    shell:
        """
        wget 'https://millardlab-inphared.s3.climb.ac.uk/{params.version}_vConTACT2_gene_to_genome.csv.gz' \
            -O {output.g2g}.gz -nH
        wget 'https://millardlab-inphared.s3.climb.ac.uk/{params.version}_vConTACT2_proteins.faa.gz' \
            -O {output.prot}.gz -nH
        wget 'https://millardlab-inphared.s3.climb.ac.uk/{params.version}_data_excluding_refseq.tsv.gz' \
            -O {output.exclref}.gz -nH
        gunzip {output.dir}/*.gz
        echo "INPHARED VERSION: {params.version}" >{output.version}
        """
