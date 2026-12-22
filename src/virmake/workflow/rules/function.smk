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
        DRAM_config=config["path"]["database"]["DRAM"] + "/DRAM.config",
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
        """
        DRAM-setup.py import_config --config_loc {input.DRAM_config}
        rm -rdf {output.dir}
        DRAM-v.py annotate -i {input.vs_seqs} \
            -v {input.vs_annotations} \
            --output_dir {output.dir} \
            --threads {threads} \
            --min_contig_size {params.min_contig_size} \
            &>{log}
        """


rule dramv_distill:
    """
    Performs the distillation of functional annotation
    """
    input:
        rules.dramv_annotate.output.annotations,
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
        """
        rm -rd {output.dir}
        DRAM-v.py distill -i {input} \
            --output_dir {output.dir} \
            &>{log}
        """
