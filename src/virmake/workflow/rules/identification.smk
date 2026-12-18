import shlex

from scripts.workflow_utils import (
    get_samples,
    get_min_quality,
    get_assembly_loc,
    read_sample_ids,
)
from pathlib import Path

sample_table, SAMPLE = get_samples(config["path"]["samples"])

OUTPUT = Path(config["path"]["output"])

IDENTIFICATION_QC_INPUTS = (
    [str(OUTPUT / "qc_manifest.json")] if read_sample_ids(sample_table) else []
)

# Databases
VS2_DATA = str(Path(config["db_root"]).expanduser().resolve() / "virsorter2" / "data")
VS2_CHECK = str(OUTPUT / "database_checks" / "virsorter2.json")
GENOMAD_DATA = str(
    Path(config["db_root"]).expanduser().resolve() / "genomad" / "data" / "genomad_db"
)
GENOMAD_CHECK = str(OUTPUT / "database_checks" / "genomad.json")
CHECKV_DATA = str(
    Path(config["db_root"]).expanduser().resolve() / "checkv" / "data" / "checkv-db"
)
CHECKV_CHECK = str(OUTPUT / "database_checks" / "checkv.json")


# Helpers
def identifier_fasta(wildcards):
    if wildcards.id_tool not in {"virsorter", "genomad"}:
        raise ValueError(f"unsupported identification tool: {wildcards.id_tool!r}")
    return str(
        OUTPUT / "identification" / "viral_contigs" / f"{wildcards.sample}.fasta"
    )


def identifier_table_dependency(wildcards):
    table = Path(identifier_table(wildcards))
    if wildcards.id_tool == "genomad":
        return str(table.parent)
    return str(table)


def identifier_table(wildcards):
    if wildcards.id_tool == "virsorter":
        return str(
            OUTPUT
            / "identification"
            / "work"
            / "virsorter2_inputs"
            / wildcards.sample
            / "final-viral-boundary.tsv"
        )
    if wildcards.id_tool == "genomad":
        return str(
            OUTPUT
            / "identification"
            / "genomad"
            / wildcards.sample
            / "summary"
            / "virus_summary.tsv"
        )
    raise ValueError(f"unsupported identification tool: {wildcards.id_tool!r}")


# VIRAL IDENTIFICATION #
if config["identifier"] == "genomad":

    ruleorder: genomad > virsorter

elif config["identifier"] == "virsorter2":

    ruleorder: virsorter > genomad

else:
    raise ValueError(f"unsupported identifier: {config['identifier']!r}")


rule virsorter:
    """Run VirSorter2 and publish selected outputs from job-owned work."""
    input:
        assembly_output=lambda w: get_assembly_loc(
            w,
            sample_table,
            config["assembler"],
            config["path"]["output"],
        ),
        database_check=VS2_CHECK,
        publish=config["path"]["scripts"] + "/publish_identification.py",
    output:
        viral_scores=(
            config["path"]["output"]
            + "/identification/virsorter2/{sample}-final-viral-score.tsv"
        ),
        viral_boundary=temp(
            config["path"]["output"]
            + "/identification/work/virsorter2_inputs/{sample}"
            + "/final-viral-boundary.tsv"
        ),
        virus_predictions=(
            config["path"]["output"] + "/identification/viral_contigs/{sample}.fasta"
        ),
    log:
        config["path"]["log"] + "/virsorter/{sample}.log",
    benchmark:
        config["path"]["benchmark"] + "/virsorter/{sample}.txt"
    conda:
        config["path"]["envs"] + "/virsorter2.yaml"
    threads: 4
    resources:
        mem_mb=config["memory"]["tiny"],
        runtime=config["time"]["long"],
    params:
        workdir=(config["path"]["output"] + "/identification/work/virsorter2/{sample}"),
        cutoff_length=config["virsorter2"]["id"]["min_length"],
        cutoff_score=config["virsorter2"]["id"]["min_score"],
        groups=config["virsorter2"]["id"]["viral_groups"],
        db_dir=VS2_DATA,
    shell:
        r"""
        (
            set -euo pipefail

            # Clean only this producer's execution scratch.
            rm -rf -- {params.workdir:q}
            mkdir -p {params.workdir:q}

            virsorter run \
                -w {params.workdir:q} \
                -j {threads} \
                --include-groups {params.groups:q} \
                --min-length {params.cutoff_length} \
                --min-score {params.cutoff_score} \
                --db-dir {params.db_dir:q} \
                -i {input.assembly_output:q}

            python {input.publish:q} virsorter2 \
                --workdir {params.workdir:q} \
                --scores {output.viral_scores:q} \
                --boundary {output.viral_boundary:q} \
                --canonical-fasta {output.virus_predictions:q}

            rm -rf -- {params.workdir:q}
        ) >{log:q} 2>&1
        """


rule genomad:
    # Retain summary data, relocating the viral FASTA to its canonical path.
    input:
        assembly_output=lambda w: get_assembly_loc(
            w,
            sample_table,
            config["assembler"],
            config["path"]["output"],
        ),
        database_check=GENOMAD_CHECK,
        publish=config["path"]["scripts"] + "/publish_genomad.py",
    output:
        virus_predictions=(
            config["path"]["output"] + "/identification/viral_contigs/{sample}.fasta"
        ),
        summary=directory(
            config["path"]["output"] + "/identification/genomad/{sample}/summary"
        ),
    log:
        config["path"]["log"] + "/genomad/{sample}.log",
    benchmark:
        config["path"]["benchmark"] + "/genomad/{sample}.txt"
    conda:
        config["path"]["envs"] + "/genomad.yaml"
    threads: config["threads"]
    resources:
        mem_mb=config["memory"]["big"],
        runtime=config["time"]["normal"],
    params:
        workdir=(config["path"]["output"] + "/identification/work/genomad/{sample}"),
        db_dir=GENOMAD_DATA,
    shell:
        r"""
        (
            set -euo pipefail

            # Each attempt starts fresh; resume is not implemented.
            rm -rf -- {params.workdir:q}
            mkdir -p {params.workdir:q}

            genomad end-to-end \
                {input.assembly_output:q} \
                {params.workdir:q} \
                {params.db_dir:q} \
                --threads {threads}

            python {input.publish:q} \
                --workdir {params.workdir:q} \
                --fasta {output.virus_predictions:q} \
                --summary {output.summary:q}

            rm -rf -- {params.workdir:q}
        ) >{log:q} 2>&1
        """


rule checkv:
    """Evaluate identifier calls and publish explicit CheckV tables."""
    input:
        virus_predictions=(
            config["path"]["output"] + "/identification/viral_contigs/{sample}.fasta"
        ),
        database_check=CHECKV_CHECK,
        publish=config["path"]["scripts"] + "/publish_identification.py",
        empty_summary=(
            config["path"]["virmake"] + "/resources/dummy/quality_summary_dummy.tsv"
        ),
        empty_contamination=(
            config["path"]["virmake"] + "/resources/dummy/contamination_dummy.tsv"
        ),
    output:
        summary=(
            config["path"]["output"]
            + "/identification/checkv/{sample}_quality_summary.tsv"
        ),
        contamination=temp(
            config["path"]["output"]
            + "/identification/work/checkv_inputs/{sample}/contamination.tsv"
        ),
    log:
        config["path"]["log"] + "/checkv/{sample}.log",
    benchmark:
        config["path"]["benchmark"] + "/checkv/{sample}.txt"
    conda:
        config["path"]["envs"] + "/checkv.yaml"
    threads: config["threads"]
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["tiny"],
    params:
        workdir=(config["path"]["output"] + "/identification/work/checkv/{sample}"),
        db_dir=CHECKV_DATA,
    shell:
        r"""
        (
            set -euo pipefail

            # Clean only this producer's execution scratch.
            rm -rf -- {params.workdir:q}
            mkdir -p {params.workdir:q}

            if [ ! -s {input.virus_predictions:q} ]; then
                # A published zero-byte FASTA represents no identifier calls.
                # Use only the headers of the existing schema templates.
                echo "No identifier calls; CheckV not executed."
                head -n 1 {input.empty_summary:q} \
                    >{params.workdir:q}/quality_summary.tsv
                head -n 1 {input.empty_contamination:q} \
                    >{params.workdir:q}/contamination.tsv
            else
                checkv end_to_end \
                    {input.virus_predictions:q} \
                    {params.workdir:q} \
                    -t {threads} \
                    -d {params.db_dir:q}
            fi

            python {input.publish:q} checkv \
                --workdir {params.workdir:q} \
                --summary {output.summary:q} \
                --contamination {output.contamination:q}

            rm -rf -- {params.workdir:q}
        ) >{log:q} 2>&1
        """


rule reformat_virus_prediction:
    input:
        virus_id_table=identifier_table_dependency,
        checkv_contamination=(
            config["path"]["output"]
            + "/identification/work/checkv_inputs/{sample}/contamination.tsv"
        ),
        checkv_res=(
            config["path"]["output"]
            + "/identification/checkv/{sample}_quality_summary.tsv"
        ),
    output:
        reformatted_table=temp(
            config["path"]["output"]
            + "/identification/work/prediction_inputs/{sample}"
            + "/{id_tool}_checkv_reformat.tsv"
        ),
    conda:
        config["path"]["envs"] + "/tidyverse.yaml"
    threads: 1
    params:
        virus_id_table=identifier_table,
    script:
        "../scripts/process_viral_identification.R"


rule filter_predicted_viruses:
    """Select viral predictions using the existing scientific parameters."""
    input:
        virus_pred_tables=(
            config["path"]["output"]
            + "/identification/work/prediction_inputs/{sample}/"
            + {"virsorter2": "virsorter", "genomad": "genomad"}[config["identifier"]]
            + "_checkv_reformat.tsv"
        ),
    output:
        gathered_qual=(
            config["path"]["output"]
            + "/identification/predictions/{sample}/gathered_quality_tables.tsv"
        ),
        representative_selection=(
            config["path"]["output"]
            + "/identification/predictions/{sample}"
            + "/representative_virus_predictions.tsv"
        ),
        regions=temp(
            config["path"]["output"]
            + "/identification/work/prediction_regions/{sample}.bed"
        ),
    conda:
        config["path"]["envs"] + "/tidyverse.yaml"
    threads: 1
    params:
        checkv_quality=get_min_quality(config["quality_threshold"]),
        overlap_threshold=0.1,
        length_selection="min_length",
        tool_combination="all",
        remove_lt2gene=True,
    script:
        "../scripts/select_viral_predictions.R"


rule extract_predicted_viruses:
    """Extract selected regions from the sample's assembly."""
    input:
        contigs=lambda w: get_assembly_loc(
            w,
            sample_table,
            config["assembler"],
            config["path"]["output"],
        ),
        regions=(
            config["path"]["output"]
            + "/identification/work/prediction_regions/{sample}.bed"
        ),
        extract=config["path"]["scripts"] + "/extract_viral_regions.py",
    output:
        predicted_viruses=(
            config["path"]["output"]
            + "/identification/predicted_viruses/{sample}.fasta"
        ),
    conda:
        config["path"]["envs"] + "/DRAMv.yaml"
    threads: 1
    shell:
        """
        python {input.extract:q} \
            --fasta {input.contigs:q} \
            --bed {input.regions:q} \
            --output {output.predicted_viruses:q}
        """


rule gather_checkV_summaries:
    """Gather selected prediction quality and prepare Galah quality input."""
    input:
        gathered_qual=expand(
            config["path"]["output"]
            + "/identification/predictions/{sample}/gathered_quality_tables.tsv",
            sample=SAMPLE,
        ),
        helper=config["path"]["scripts"] + "/gather_checkv.py",
    output:
        checkV_gathered=(
            config["path"]["output"] + "/identification/galah/prediction_quality.tsv"
        ),
        checkM_format=temp(
            config["path"]["output"]
            + "/identification/work/galah_inputs/checkM_summary.tsv"
        ),
    conda:
        config["path"]["envs"] + "/checkv.yaml"
    threads: 1
    params:
        input_arguments=lambda wildcards, input: " ".join(
            "--input " + shlex.quote(str(path)) for path in input.gathered_qual
        ),
    shell:
        """
        python {input.helper:q} \
            {params.input_arguments} \
            --gathered {output.checkV_gathered:q} \
            --checkm {output.checkM_format:q}
        """


rule dereplication:
    """Run Galah and publish representatives, membership, and ID mapping."""
    input:
        predicted_viruses=expand(
            config["path"]["output"]
            + "/identification/predicted_viruses/{sample}.fasta",
            sample=SAMPLE,
        ),
        checkM_format=(
            config["path"]["output"]
            + "/identification/work/galah_inputs/checkM_summary.tsv"
        ),
        helper=config["path"]["scripts"] + "/run_galah.py",
        publisher=config["path"]["scripts"] + "/publish_identification.py",
    output:
        genomes=(config["path"]["output"] + "/identification/galah/vOTUs.fasta"),
        clusters=(config["path"]["output"] + "/identification/galah/clusters.tsv"),
        contig_id_file=(
            config["path"]["output"] + "/identification/galah/old_to_new_ids.tsv"
        ),
        summary=(config["path"]["output"] + "/identification/galah/summary.json"),
    log:
        config["path"]["log"] + "/dereplication/dereplication.log",
    benchmark:
        config["path"]["benchmark"] + "/dereplication.txt"
    conda:
        config["path"]["envs"] + "/galah.yaml"
    threads: config["threads"]
    resources:
        mem_mb=config["memory"]["big"],
        runtime=config["time"]["big"],
    params:
        input_arguments=lambda wildcards, input: " ".join(
            "--input " + shlex.quote(str(path)) for path in input.predicted_viruses
        ),
        workdir=(config["path"]["output"] + "/identification/work/galah"),
        qual_formula="completeness-5contamination",
        ani=config["dereplication"]["ani"],
        precluster_ani=config["dereplication"]["precluster_ani"],
        min_aligned_fraction=config["dereplication"]["min_aligned_fraction"],
        votu_start=config["dereplication"]["vOTU_num_start"],
        votu_prefix=str(config["dereplication"]["vOTU_prefix"]),
        votu_suffix=str(config["dereplication"]["vOTU_suffix"]),
        votu_width=config["dereplication"]["vOTU_num_len"],
    shell:
        r"""
        python {input.helper:q} \
            {params.input_arguments} \
            --quality {input.checkM_format:q} \
            --workdir {params.workdir:q} \
            --fasta {output.genomes:q} \
            --clusters {output.clusters:q} \
            --mapping {output.contig_id_file:q} \
            --summary {output.summary:q} \
            --ani {params.ani} \
            --precluster-ani {params.precluster_ani} \
            --min-aligned-fraction {params.min_aligned_fraction} \
            --quality-formula {params.qual_formula:q} \
            --threads {threads} \
            --prefix={params.votu_prefix:q} \
            --suffix={params.votu_suffix:q} \
            --start {params.votu_start} \
            --width {params.votu_width} \
            >{log:q} 2>&1
        """


rule virsorter_for_dram:
    """Prepare vOTUs for DRAMv and the post-VirSorter2 CheckV pass."""
    input:
        genomes=(config["path"]["output"] + "/identification/galah/vOTUs.fasta"),
        database_check=VS2_CHECK,
        publish=config["path"]["scripts"] + "/publish_identification.py",
    output:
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
        checkv_seqs=temp(
            config["path"]["output"]
            + "/identification/work/votu_checkv_inputs"
            + "/final-viral-combined.fa"
        ),
    log:
        config["path"]["log"] + "/virsorter_for_dram.log",
    benchmark:
        config["path"]["benchmark"] + "/virsorter_for_dram.txt"
    conda:
        config["path"]["envs"] + "/virsorter2.yaml"
    threads: 4
    resources:
        mem_mb=config["memory"]["normal"],
        runtime=config["time"]["big"],
    params:
        workdir=(config["path"]["output"] + "/identification/work/virsorter2_for_dram"),
        cutoff_length=config["virsorter2"]["for_dramv"]["min_length"],
        cutoff_score=config["virsorter2"]["for_dramv"]["min_score"],
        groups=config["virsorter2"]["for_dramv"]["viral_groups"],
        db_dir=VS2_DATA,
    shell:
        r"""
        (
            set -euo pipefail

            rm -rf -- {params.workdir:q}
            mkdir -p {params.workdir:q}

            virsorter run \
                -w {params.workdir:q} \
                -j {threads} \
                --include-groups {params.groups:q} \
                --seqname-suffix-off \
                --viral-gene-enrich-off \
                --prep-for-dramv \
                --min-length {params.cutoff_length} \
                --min-score {params.cutoff_score} \
                --keep-original-seq all \
                --db-dir {params.db_dir:q} \
                -i {input.genomes:q}

            python {input.publish:q} virsorter-for-dram \
                --workdir {params.workdir:q} \
                --annotations {output.vs_annotations:q} \
                --dram-fasta {output.vs_seqs:q} \
                --checkv-fasta {output.checkv_seqs:q}

            rm -rf -- {params.workdir:q}
        ) >{log:q} 2>&1
        """


rule checkv_vOTU_virsorter2:
    """Evaluate the explicit post-VirSorter2 vOTU FASTA."""
    input:
        genomes=rules.virsorter_for_dram.output.checkv_seqs,
        database_check=CHECKV_CHECK,
        publish=config["path"]["scripts"] + "/publish_identification.py",
        empty_summary=(
            config["path"]["virmake"] + "/resources/dummy/quality_summary_dummy.tsv"
        ),
        empty_contamination=(
            config["path"]["virmake"] + "/resources/dummy/contamination_dummy.tsv"
        ),
    output:
        summary=(
            config["path"]["output"]
            + "/identification/checkv/vOTU_quality_summary.tsv"
        ),
        contamination=temp(
            config["path"]["output"]
            + "/identification/work/votu_checkv_tables/contamination.tsv"
        ),
    log:
        config["path"]["log"] + "/checkv_virsorter_for_dram.log",
    benchmark:
        config["path"]["benchmark"] + "/checkv_virsorter_for_dram.txt"
    conda:
        config["path"]["envs"] + "/checkv.yaml"
    threads: config["threads"]
    resources:
        mem_mb=config["memory"]["normal"],
        runtime=config["time"]["normal"],
    params:
        workdir=(config["path"]["output"] + "/identification/work/checkv_votus"),
        db_dir=CHECKV_DATA,
    shell:
        r"""
        (
            set -euo pipefail

            rm -rf -- {params.workdir:q}
            mkdir -p {params.workdir:q}

            if [ ! -s {input.genomes:q} ]; then
                echo "No post-VirSorter2 sequences; CheckV not executed."
                head -n 1 {input.empty_summary:q} \
                    >{params.workdir:q}/quality_summary.tsv
                head -n 1 {input.empty_contamination:q} \
                    >{params.workdir:q}/contamination.tsv
            else
                checkv end_to_end \
                    {input.genomes:q} \
                    {params.workdir:q} \
                    -t {threads} \
                    -d {params.db_dir:q}
            fi

            python {input.publish:q} checkv \
                --workdir {params.workdir:q} \
                --summary {output.summary:q} \
                --contamination {output.contamination:q}

            rm -rf -- {params.workdir:q}
        ) >{log:q} 2>&1
        """


rule verify_identification:
    input:
        contig_ids=str(OUTPUT / "identification" / "galah" / "old_to_new_ids.tsv"),
        votus=str(OUTPUT / "identification" / "galah" / "vOTUs.fasta"),
        clusters=str(OUTPUT / "identification" / "galah" / "clusters.tsv"),
        galah_summary=str(OUTPUT / "identification" / "galah" / "summary.json"),
        prediction_quality=str(
            OUTPUT / "identification" / "galah" / "prediction_quality.tsv"
        ),
        qc=IDENTIFICATION_QC_INPUTS,
        assembly=str(OUTPUT / "assembly_manifest.json"),
    output:
        complete=config["path"]["temp"] + "/finished_IDENTIFICATION",
    shell:
        """
        touch {output.complete:q}
        """


rule IDENTIFICATION:
    input:
        rules.verify_identification.output.complete,
