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
DB_CHECK_DIR = Path(config["path"]["output"]) / "database_checks"

# RefSeq
REFSEQ_EXPECTATION = paths.database_expectations_dir() / "refseq-viral-fasta.yaml"
REFSEQ_PROVENANCE = str(DB_ROOT / "refseq-viral-fasta" / "refseq-viral-fasta.json")
REFSEQ_REFERENCE_PATH = (
    config["path"]["output"] + "/database_setup/refseq-viral-fasta.path"
)
REFSEQ_METADATA_PATH = (
    config["path"]["output"] + "/database_setup/refseq-viral-fasta.json"
)
REFSEQ_CHECK = str(DB_CHECK_DIR / "refseq-viral-fasta.json")

# Virsorter2
VS2_EXPECTATION = paths.database_expectations_dir() / "virsorter2.yaml"
VS2_PROVENANCE = str(DB_ROOT / "virsorter2" / "virsorter2.json")
VS2_CHECK = str(DB_CHECK_DIR / "virsorter2.json")

# Genomad
GENOMAD_EXPECTATION = paths.database_expectations_dir() / "genomad.yaml"
GENOMAD_PROVENANCE = str(DB_ROOT / "genomad" / "genomad.json")
GENOMAD_CHECK = str(DB_CHECK_DIR / "genomad.json")

# CheckV
CHECKV_EXPECTATION = paths.database_expectations_dir() / "checkv.yaml"
CHECKV_PROVENANCE = str(DB_ROOT / "checkv" / "checkv.json")
CHECKV_CHECK = str(DB_CHECK_DIR / "checkv.json")

# vConTACT3
VCONTACT3_EXPECTATION = paths.database_expectations_dir() / "vcontact3.yaml"
VCONTACT3_PROVENANCE = str(DB_ROOT / "vcontact3" / "vcontact3.json")
VCONTACT3_CHECK = str(DB_CHECK_DIR / "vcontact3.json")
VCONTACT3_METADATA = config["path"]["output"] + "/database_setup/vcontact3.json"

# DRAMv
DRAM_EXPECTATION = paths.database_expectations_dir() / "dram.yaml"
DRAM_PROVENANCE = str(DB_ROOT / "dram" / "dram.json")
DRAM_CHECK = str(DB_CHECK_DIR / "dram.json")
DRAM_CONFIG = config["path"]["output"] + "/database_setup/dram.config"

# IDENTIFIERS
IDENTIFIER_DATABASE_CHECKS = {
    "virsorter2": VS2_CHECK,
    "genomad": GENOMAD_CHECK,
}


rule SETUP_DB:
    input:
        # Refseq (for MetaQUAST)
        REFSEQ_CHECK if config["rule_inclusion"]["all"]["metaquast"] else [],
        # Viral identification
        IDENTIFIER_DATABASE_CHECKS[identifier]
        if config["rule_inclusion"]["all"]["identification"]
        else [],
        # CheckV
        CHECKV_CHECK if config["rule_inclusion"]["all"]["identification"] else [],
        # Functional analysis uses VirSorter2 even when geNomad is the
        # selected primary identifier.
        VS2_CHECK if config["rule_inclusion"]["all"]["function"] else [],
        # Taxonomy
        VCONTACT3_CHECK if config["rule_inclusion"]["all"]["taxonomy"] else [],
        # Functional annotation
        DRAM_CHECK if config["rule_inclusion"]["all"]["function"] else [],
    output:
        config["path"]["temp"] + "/finished_DB",
    shell:
        "touch {output:q}"


rule install_refseq:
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
        acquisition=config["path"]["scripts"] + "/refseq_database.py",
        root=str(DB_ROOT),
        expectation=str(REFSEQ_EXPECTATION),
        policy=DB_POLICY,
    shell:
        r"""
        python {params.acquisition:q} setup \
            --root {params.root:q} \
            --expectation {params.expectation:q} \
            --policy {params.policy:q} \
            >{log:q} 2>&1
        """


rule verify_refseq:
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


rule verify_genomad:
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
            >{log:q} 2>&1
        """


rule verify_vs2:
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


rule verify_checkv:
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


rule install_dram:
    output:
        provenance=DRAM_PROVENANCE,
    log:
        config["path"]["log"] + "/dram_install.log",
    conda:
        config["path"]["envs"] + "/DRAMv.yaml"
    threads: 2
    resources:
        mem_mb=config["memory"]["big"],
        runtime=config["time"]["normal"],
    params:
        helper=config["path"]["scripts"] + "/dram_database.py",
        root=str(DB_ROOT),
        data=str(DB_ROOT / "dram" / "data"),
        downloads=str(DB_ROOT / "dram" / "downloads"),
        setup_config=str(DB_ROOT / "dram" / "setup.config"),
        expectation=str(DRAM_EXPECTATION),
        policy=DB_POLICY,
        vog_url="https://fileshare.lisc.univie.ac.at/vog/latest/vog.hmm.tar.gz",
    shell:
        r"""
        (
            action=$(python {params.helper:q} prepare \
                --root {params.root:q} \
                --expectation {params.expectation:q} \
                --policy {params.policy:q})

            case "$action" in
                reuse)
                    ;;
                build)
                    export DRAM_CONFIG_LOCATION={params.setup_config:q}

                    wget -nv --tries=3 --timeout=60 \
                        -O {params.downloads:q}/vog-original.tar.gz \
                        {params.vog_url:q}

                    gzip -t {params.downloads:q}/vog-original.tar.gz

                    mkdir -p {params.downloads:q}/vog_unpack
                    tar xzf {params.downloads:q}/vog-original.tar.gz \
                        -C {params.downloads:q}/vog_unpack

                    if [ -d {params.downloads:q}/vog_unpack/hmm ]; then
                        hmm_dir={params.downloads:q}/vog_unpack/hmm
                    else
                        hmm_dir={params.downloads:q}/vog_unpack
                    fi

                    n_hmm=$(find "$hmm_dir" -maxdepth 1 \
                        -type f -name '*.hmm' | wc -l)
                    if [ "$n_hmm" -eq 0 ]; then
                        echo "ERROR: no HMM profiles in VOGDB archive" >&2
                        exit 1
                    fi

                    echo "VOGDB: repacking $n_hmm HMM profiles"
                    tar czf {params.downloads:q}/vog.hmm.tar.gz \
                        -C "$hmm_dir" .

                    DRAM-setup.py prepare_databases \
                        --output_dir {params.data:q} \
                        --verbose \
                        --skip_uniref \
                        --threads {threads} \
                        --vogdb_loc {params.downloads:q}/vog.hmm.tar.gz

                    DRAM-setup.py export_config \
                        --output_file {params.data:q}/DRAM.config

                    python {params.helper:q} record \
                        --root {params.root:q} \
                        --expectation {params.expectation:q} \
                        --policy {params.policy:q} \
                        --threads {threads} \
                        --vog-url {params.vog_url:q}
                    ;;
                *)
                    echo "ERROR: unexpected installation action: $action" >&2
                    exit 1
                    ;;
            esac
        ) >{log:q} 2>&1
        """


rule verify_dram:
    input:
        provenance=DRAM_PROVENANCE,
        expectation=str(DRAM_EXPECTATION),
        helper=config["path"]["scripts"] + "/dram_database.py",
        common_helper=config["path"]["scripts"] + "/tool_database.py",
    output:
        config=DRAM_CONFIG,
        check=DRAM_CHECK,
    log:
        config["path"]["log"] + "/dram_db.log",
    conda:
        config["path"]["envs"] + "/DRAMv.yaml"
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
            --root {params.root:q} \
            --expectation {input.expectation:q} \
            --policy {params.policy:q} \
            --config {output.config:q} \
            --check {output.check:q} \
            >{log:q} 2>&1
        """


rule install_vcontact3:
    output:
        provenance=VCONTACT3_PROVENANCE,
    log:
        config["path"]["log"] + "/vcontact3_install.log",
    conda:
        config["path"]["envs"] + "/vcontact3.yaml"
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["big"],
    params:
        helper=config["path"]["scripts"] + "/vcontact3_database.py",
        root=str(DB_ROOT),
        staging_data=str(DB_ROOT / "staging" / "vcontact3" / "data"),
        expectation=str(VCONTACT3_EXPECTATION),
        policy=DB_POLICY,
        release=str(config["vcontact3"]["db_version"]),
    shell:
        r"""
        (
            action=$(python {params.helper:q} prepare \
                --root {params.root:q} \
                --expectation {params.expectation:q} \
                --policy {params.policy:q} \
                --release {params.release:q})

            case "$action" in
                reuse)
                    ;;
                build)
                    tool_version=$(vcontact3 version)

                    vcontact3 prepare_databases \
                        --get-version {params.release:q} \
                        --set-location {params.staging_data:q}

                    python {params.helper:q} record \
                        --root {params.root:q} \
                        --expectation {params.expectation:q} \
                        --policy {params.policy:q} \
                        --release {params.release:q} \
                        --tool-version "$tool_version"
                    ;;
                *)
                    echo "ERROR: unexpected installation action: $action" >&2
                    exit 1
                    ;;
            esac
        ) >{log:q} 2>&1
        """


rule verify_vcontact3:
    input:
        provenance=VCONTACT3_PROVENANCE,
        expectation=str(VCONTACT3_EXPECTATION),
        helper=config["path"]["scripts"] + "/vcontact3_database.py",
        common_helper=config["path"]["scripts"] + "/tool_database.py",
    output:
        check=VCONTACT3_CHECK,
        metadata=VCONTACT3_METADATA,
    log:
        config["path"]["log"] + "/vcontact3_db.log",
    conda:
        config["path"]["envs"] + "/vcontact3.yaml"
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["big"],
    params:
        root=str(DB_ROOT),
        policy=DB_POLICY,
        release=str(config["vcontact3"]["db_version"]),
    shell:
        r"""
        python {input.helper:q} verify \
            --root {params.root:q} \
            --expectation {input.expectation:q} \
            --policy {params.policy:q} \
            --release {params.release:q} \
            --metadata {output.metadata:q} \
            --check {output.check:q} \
            >{log:q} 2>&1
        """
