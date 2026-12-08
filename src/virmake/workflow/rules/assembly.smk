from types import SimpleNamespace

from scripts.workflow_utils import get_samples, get_qc_reads_loc, get_assembly_loc, paired_assembly_reads

sample_table, SAMPLE = get_samples(config["path"]["samples"])

# ASSEMBLY #

METASPADES_MEM = [120000, 240000, 480000]     # MB, one entry per attempt
METASPADES_TIME = ["6 h", "12 h", "24 h" ]

def _ladder(values, attempt):
    return values[min(attempt, len(values)) - 1]


rule ASSEMBLY:
    input:
        [
            get_assembly_loc(
                SimpleNamespace(sample=sample),
                sample_table,
                config["assembler"],
                config["path"]["output"],
            )
            for sample in SAMPLE
        ],
        config["path"]["output"] + "/metaQUAST/combined_reference/transposed_report.tsv" if config["rule_inclusion"]["all"]["metaquast"] else [],
    output:
        config["path"]["temp"] + "/finished_ASSEMBLY",
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["tiny"],
    message:
        "[ASSEMBLY] Assembly of all samples finished"
    shell:
        """
        touch {output}
        """


rule metaSpades:
    """
    Assembles all sequences with metaSpades
    """
    input:
        R1=lambda w: paired_assembly_reads(
            w.sample, sample_table, config["path"]["output"]
        )[0],
        R2=lambda w: paired_assembly_reads(
            w.sample, sample_table, config["path"]["output"]
        )[1],
    output:
        dir=directory(
            config["path"]["output"] + "/metaSpades/{sample}/",
        ),
        contigs=config["path"]["output"] + "/metaSpades/{sample}/contigs.fasta",
        scaffolds=config["path"]["output"] + "/metaSpades/{sample}/scaffolds.fasta",
    params:
        temp_dir=config["path"]["temp"] + "/metaSpades/",
    conda:
        config["path"]["envs"] + "/metaSpades.yaml"
    log:
        config["path"]["log"] + "/metaSpades/{sample}.log",
    benchmark:
        config["path"]["benchmark"] + "/metaSpades/{sample}.txt"
    threads: config["threads"]
    resources:
        mem_mb=lambda wc, attempt: _ladder(METASPADES_MEM, attempt),
        runtime=lambda wc, attempt: _ladder(METASPADES_TIME, attempt),
    shell:
        """
        # SPAdes -m is in GIGABYTES; snakemake resources.mem_mb is in megabytes
        mem_gb=$(( {resources.mem_mb} / 1024 ))
        if [ "$mem_gb" -lt 1 ]; then mem_gb=1; fi
        metaspades.py -1 {input.R1:q} -2 {input.R2:q} -o {output.dir:q} \
            --tmp-dir {params.temp_dir:q} -t {threads} -m "$mem_gb" \
            > {log:q} 2>&1
        """


rule run_megahit:
    input:
        reads=lambda w: paired_assembly_reads(
            w.sample, sample_table, config["path"]["output"]
        ),
    output:
        contigs=config["path"]["output"] + "/megahit/{sample}/contigs.fasta",
    benchmark:
        config["path"]["benchmark"] + "/megahit/{sample}.txt"
    params:
        # all parameters are optional
        extra="--min-count 10 --k-list 21,29,39,59,79,99,119,141",
    log:
        config["path"]["log"] + "/megahit/{sample}.log",
    threads: 8
    resources:
        mem_mb=250000,
        runtime=1440
    wrapper:
        "v7.4.0/bio/megahit"


rule get_contigs_for_metaquast:
    input:
        contigs=lambda w: get_assembly_loc(w, sample_table, config["assembler"], config["path"]["output"]),
    output:
        contigs=temp(config["path"]["output"]+"/assembly/tmp/{sample}.fasta")
    shell:
        "cp {input.contigs:q} {output.contigs:q}"


rule metaQUAST:
    """
    Performs quality control on all assembled contigs
    with the reference database RefSeq Viral
    """
    input:
        contigs=expand(
            config["path"]["output"] + "/assembly/tmp/{sample}.fasta",
            sample=SAMPLE,
        ),
        reference_path=(
            config["path"]["output"]
            + "/database_setup/refseq-viral-fasta.path"
        ),
    output:
        dir=directory(config["path"]["output"] + "/metaQUAST/"),
        report=config["path"]["output"] + "/metaQUAST/report.html",
        transposed_report=config["path"]["output"]+ "/metaQUAST/combined_reference/transposed_report.tsv",
    conda:
        config["path"]["envs"] + "/metaQUAST.yaml"
    log:
        config["path"]["log"] + "/metaQUAST.log",
    benchmark:
        config["path"]["benchmark"] + "/metaQUAST.txt"
    threads: config["threads"]
    resources:
        mem_mb=config["memory"]["enormous"],
        runtime=config["time"]["big"],
    params:
        min_contig=config["min_contig_size"],
    shell:
        r"""
        (
            IFS= read -r REFSEQ < {input.reference_path:q}
            test -n "$REFSEQ"

            if [ ! -f "$REFSEQ" ]; then
                echo "ERROR: configured RefSeq FASTA is missing: $REFSEQ" >&2
                echo "Run virmake db for this run directory to restore it." >&2
                exit 1
            fi

            mkdir -p {output.dir:q}

            metaquast.py {input.contigs:q} -o {output.dir:q} \
                -r "$REFSEQ" --threads {threads} --max-ref-number 0 \
                --min-contig {params.min_contig} \
                --no-icarus --space-efficient
        ) > {log:q} 2>&1
        """
