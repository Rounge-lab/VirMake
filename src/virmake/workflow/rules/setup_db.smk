from pathlib import Path
from virmake import paths

identifier = config["identifier"]

DATABASE_VALIDATION = config.get("database_validation", {})
if not isinstance(DATABASE_VALIDATION, dict):
    raise ValueError("database_validation must be a mapping")

DB_POLICY = DATABASE_VALIDATION.get("policy", "permissive")
if DB_POLICY not in ("permissive", "strict"):
    raise ValueError("database_validation.policy must be permissive or strict")

DB_ROOT = Path(config["db_root"]).expanduser().resolve()

# RefSeq
REFSEQ_EXPECTATION = paths.database_expectations_dir() / "refseq-viral-fasta.yaml"
REFSEQ_PROVENANCE = str(DB_ROOT / "refseq-viral-fasta" / "refseq-viral-fasta.json")
REFSEQ_REFERENCE_PATH = (
    config["path"]["output"] + "/database_setup/refseq-viral-fasta.path"
)
REFSEQ_METADATA_PATH = (
    config["path"]["output"] + "/database_setup/refseq-viral-fasta.json"
)
REFSEQ_CHECK = (
    config["path"]["output"]
    + "/database_checks/"
    + config["_database_invocation"]
    + "/refseq-viral-fasta.json"
)

# Virsorter2
VS2_EXPECTATION = paths.database_expectations_dir() / "virsorter2.yaml"
VS2_PROVENANCE = str(DB_ROOT / "virsorter2" / "virsorter2.json")
VS2_CHECK = (
    config["path"]["output"]
    + "/database_checks/"
    + config["_database_invocation"]
    + "/virsorter2.json"
)

# Genomad
GENOMAD_EXPECTATION = paths.database_expectations_dir() / "genomad.yaml"
GENOMAD_PROVENANCE = str(DB_ROOT / "genomad" / "genomad.json")
GENOMAD_CHECK = (
    config["path"]["output"]
    + "/database_checks/"
    + config["_database_invocation"]
    + "/genomad.json"
)

# CheckV
CHECKV_EXPECTATION = paths.database_expectations_dir() / "checkv.yaml"
CHECKV_PROVENANCE = str(DB_ROOT / "checkv" / "checkv.json")
CHECKV_CHECK = (
    config["path"]["output"]
    + "/database_checks/"
    + config["_database_invocation"]
    + "/checkv.json"
)

# IDENTIFIERS
IDENTIFIER_DATABASE_CHECKS = {
    "virsorter2": VS2_CHECK,
    "genomad": GENOMAD_CHECK,
}


rule SETUP_DB:
    input:
        REFSEQ_CHECK if config["rule_inclusion"]["all"]["metaquast"] else [],
        IDENTIFIER_DATABASE_CHECKS.get(
            identifier,
            config["path"]["database"][identifier] + "/flag",
        )
        if config["rule_inclusion"]["all"]["identification"]
        else [],
        CHECKV_CHECK if config["rule_inclusion"]["all"]["identification"] else [],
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


rule install_refseq:
    # Expectations are read by the helper, but are deliberately not an
    # input dependency of this rule. Updating packaged expectations must
    # not implicitly rebuild an existing shared database.
    input:
        acquisition=config["path"]["scripts"] + "/refseq_database.py",
        builder=config["path"]["scripts"] + "/refseq_fasta.py",
    output:
        provenance=REFSEQ_PROVENANCE,
    log:
        config["path"]["log"] + "/refseq_install.log",
    conda:
        config["path"]["envs"] + "/refseq.yaml"
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["big"],
    params:
        root=str(DB_ROOT),
        expectation=str(REFSEQ_EXPECTATION),
        policy=DB_POLICY,
    shell:
        r"""
        python {input.acquisition:q} setup \
            --root {params.root:q} \
            --expectation {params.expectation:q} \
            --policy {params.policy:q} \
            >{log:q} 2>&1
        """


rule refseq:
    input:
        installed=REFSEQ_PROVENANCE,
        expectation=str(REFSEQ_EXPECTATION),
        acquisition=config["path"]["scripts"] + "/refseq_database.py",
    output:
        reference_path=REFSEQ_REFERENCE_PATH,
        metadata=REFSEQ_METADATA_PATH,
        check=REFSEQ_CHECK,
    log:
        config["path"]["log"] + "/refseq_db.log",
    conda:
        config["path"]["envs"] + "/refseq.yaml"
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["big"],
    params:
        root=str(DB_ROOT),
        policy=DB_POLICY,
    shell:
        r"""
        python {input.acquisition:q} verify \
            --root {params.root:q} \
            --expectation {input.expectation:q} \
            --policy {params.policy:q} \
            --reference-path {output.reference_path:q} \
            --metadata {output.metadata:q} \
            --check {output.check:q} \
            >{log:q} 2>&1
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


rule install_genomad:
    output:
        provenance=GENOMAD_PROVENANCE,
    log:
        config["path"]["log"] + "/genomad_install.log",
    conda:
        config["path"]["envs"] + "/genomad.yaml"
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["big"],
    params:
        helper=config["path"]["scripts"] + "/tool_database.py",
        root=str(DB_ROOT),
        expectation=str(GENOMAD_EXPECTATION),
        policy=DB_POLICY,
    shell:
        r"""
        python {params.helper:q} setup \
            --database genomad \
            --root {params.root:q} \
            --expectation {params.expectation:q} \
            --policy {params.policy:q} \
            >{log:q} 2>&1
        """


rule genomad_db:
    input:
        provenance=GENOMAD_PROVENANCE,
        expectation=str(GENOMAD_EXPECTATION),
        helper=config["path"]["scripts"] + "/tool_database.py",
    output:
        check=GENOMAD_CHECK,
    log:
        config["path"]["log"] + "/genomad_db.log",
    conda:
        config["path"]["envs"] + "/genomad.yaml"
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["big"],
    params:
        root=str(DB_ROOT),
        policy=DB_POLICY,
    shell:
        r"""
        python {input.helper:q} verify \
            --database genomad \
            --root {params.root:q} \
            --expectation {input.expectation:q} \
            --policy {params.policy:q} \
            --check {output.check:q} \
            >{log:q} 2>&1
        """


rule install_vs2:
    output:
        provenance=VS2_PROVENANCE,
    log:
        config["path"]["log"] + "/virsorter2_install.log",
    conda:
        config["path"]["envs"] + "/virsorter2.yaml"
    threads: 4
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["big"],
    params:
        helper=config["path"]["scripts"] + "/tool_database.py",
        root=str(DB_ROOT),
        expectation=str(VS2_EXPECTATION),
        policy=DB_POLICY,
    shell:
        r"""
        python {params.helper:q} setup \
            --database virsorter2 \
            --root {params.root:q} \
            --expectation {params.expectation:q} \
            --policy {params.policy:q} \
            --threads {threads} \
            --direct \
            >{log:q} 2>&1
        """


rule vs2_db:
    input:
        provenance=VS2_PROVENANCE,
        expectation=str(VS2_EXPECTATION),
        helper=config["path"]["scripts"] + "/tool_database.py",
    output:
        check=VS2_CHECK,
    log:
        config["path"]["log"] + "/virsorter2_db.log",
    conda:
        config["path"]["envs"] + "/virsorter2.yaml"
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["big"],
    params:
        root=str(DB_ROOT),
        policy=DB_POLICY,
    shell:
        r"""
        python {input.helper:q} verify \
            --database virsorter2 \
            --root {params.root:q} \
            --expectation {input.expectation:q} \
            --policy {params.policy:q} \
            --check {output.check:q} \
            >{log:q} 2>&1
        """


rule install_checkv:
    output:
        provenance=CHECKV_PROVENANCE,
    log:
        config["path"]["log"] + "/checkv_install.log",
    conda:
        config["path"]["envs"] + "/checkv.yaml"
    threads: 8
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["big"],
    params:
        helper=config["path"]["scripts"] + "/tool_database.py",
        root=str(DB_ROOT),
        expectation=str(CHECKV_EXPECTATION),
        policy=DB_POLICY,
    shell:
        r"""
        python {params.helper:q} setup \
            --database checkv \
            --root {params.root:q} \
            --expectation {params.expectation:q} \
            --policy {params.policy:q} \
            --threads {threads} \
            >{log:q} 2>&1
        """


rule checkv_db:
    input:
        provenance=CHECKV_PROVENANCE,
        expectation=str(CHECKV_EXPECTATION),
        helper=config["path"]["scripts"] + "/tool_database.py",
    output:
        check=CHECKV_CHECK,
    log:
        config["path"]["log"] + "/checkv_db.log",
    conda:
        config["path"]["envs"] + "/checkv.yaml"
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["big"],
    params:
        root=str(DB_ROOT),
        policy=DB_POLICY,
    shell:
        r"""
        python {input.helper:q} verify \
            --database checkv \
            --root {params.root:q} \
            --expectation {input.expectation:q} \
            --policy {params.policy:q} \
            --check {output.check:q} \
            >{log:q} 2>&1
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
