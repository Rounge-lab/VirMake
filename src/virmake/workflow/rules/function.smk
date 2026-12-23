DRAM_CHECK = config["path"]["output"] + "/database_checks/dram.json"
DRAM_CONFIG = config["path"]["output"] + "/database_setup/dram.config"


# FUNCTIONAL ANALYSIS
rule FUNCTION:
    input:
        config["path"]["output"] + "/DRAMv/distilled/vMAG_stats.tsv",
    output:
        config["path"]["temp"] + "/finished_FUNCTION",
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["tiny"],
    shell:
        """
        touch {output}
        """


rule dramv_annotate:
    """
    Performs Functional annotation with DRAMv
    """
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
    output:
        dir=directory(config["path"]["output"] + "/DRAMv/annotations/"),
        annotations=config["path"]["output"] + "/DRAMv/annotations/annotations.tsv",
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
    shell:
        r"""
        rm -rf {output.dir:q}

        DRAM-v.py annotate \
            -i {input.vs_seqs:q} \
            -v {input.vs_annotations:q} \
            --output_dir {output.dir:q} \
            --threads {threads} \
            --min_contig_size {params.min_contig_size} \
            --config_loc {input.DRAM_config:q} \
            >{log:q} 2>&1
        """


rule dramv_distill:
    """
    Performs the distillation of functional annotation
    """
    input:
        annotations=rules.dramv_annotate.output.annotations,
        database_check=DRAM_CHECK,
        DRAM_config=DRAM_CONFIG,
    output:
        dir=directory(config["path"]["output"] + "/DRAMv/distilled/"),
        amg_summary=config["path"]["output"] + "/DRAMv/distilled/amg_summary.tsv",
        DRAM_distilled_stats=config["path"]["output"]
        + "/DRAMv/distilled/vMAG_stats.tsv",
    log:
        config["path"]["log"] + "/DRAMv_distill.log",
    benchmark:
        config["path"]["benchmark"] + "/DRAMv_distill.txt"
    conda:
        config["path"]["envs"] + "/DRAMv.yaml"
    resources:
        mem_mb=config["memory"]["tiny"],
        runtime=config["time"]["tiny"],
    shell:
        r"""
        rm -rf {output.dir:q}

        DRAM-v.py distill \
            -i {input.annotations:q} \
            --output_dir {output.dir:q} \
            --config_loc {input.DRAM_config:q} \
            >{log:q} 2>&1
        """
