"""
script to retrieve sample statistics
"""
import pandas as pd
import sys
from pathlib import Path


def publish_result(table, destination, evidence, *, key, producer):
    # Import helpers from the explicitly declared workflow scripts directory.
    helper_directory = str(
        Path(snakemake.input.publication_helper).parent
    )
    sys.path.insert(0, helper_directory)
    from stats_execution import publish_stats_table

    publish_stats_table(
        table,
        destination,
        evidence,
        key=key,
        producer=producer,
    )


def bind_sample_inputs(paths, sample_ids, context):
    """Bind declared inputs to sample identities without inspecting paths."""
    paths = list(paths)
    sample_ids = list(sample_ids)
    if len(paths) != len(sample_ids):
        raise ValueError(f"{context}: input/sample count mismatch")
    if any(
        not isinstance(sample_id, str) or not sample_id
        for sample_id in sample_ids
    ):
        raise ValueError(f"{context}: invalid sample identity")
    if len(sample_ids) != len(set(sample_ids)):
        raise ValueError(f"{context}: duplicate sample identity")
    return zip(paths, sample_ids, strict=True)


def calculate_n50(lengths):
    """Calculate the N50 for a sequence of lengths."""
    if len(lengths) > 0:
        lengths_sorted = sorted(lengths, reverse=True)
        csum = pd.Series(lengths_sorted).cumsum()
        half_total = csum.iloc[-1] / 2
        n50_index = csum[csum >= half_total].index[0]
        return lengths_sorted[n50_index]
    else:
        return 0

def get_virus_id_stats(virus_id_file, sample_id, provirus_mask):
    virus_id_stats = pd.read_csv(virus_id_file, sep="\t", index_col=False)
    stats = {
        'sample_id': sample_id,
        'n_genomes': len(virus_id_stats),
        'genome_median_length': virus_id_stats["length"].median(),
        'genome_min_length': virus_id_stats["length"].min(),
        'genome_max_length': virus_id_stats["length"].max(),
        'genomes_N50': calculate_n50(virus_id_stats["length"]),
        "n_provirus": int(provirus_mask(virus_id_stats).sum()),
        'checkv_complete': (virus_id_stats["checkv_quality"] == "Complete").sum(),
        'checkv_high_quality': (virus_id_stats["checkv_quality"] == "High-quality").sum(),
        'checkv_medium_quality': (virus_id_stats["checkv_quality"] == "Medium-quality").sum(),
        'checkv_low_quality': (virus_id_stats["checkv_quality"] == "Low-quality").sum(),
    }
    return pd.DataFrame([stats])

def summarize_virus_id_stats(stats_files, sample_ids, provirus_mask):
    virus_id_summaries = []

    for vir_id_file, sample_id in bind_sample_inputs(
        stats_files, sample_ids, "viral identification statistics"
    ):
        virus_id_summaries.append(
            get_virus_id_stats(
                vir_id_file,
                sample_id,
                provirus_mask,
            )
        )

    if not virus_id_summaries:
        raise ValueError("STATS requires at least one declared sample")
    virus_id_summary = pd.concat(virus_id_summaries, ignore_index=True)

    return virus_id_summary

def process_metaquast(mq_file):
    mq_cols = [
        "# contigs",
        "Largest contig",
        "Total length",
        "N50",
        "N90",
    ]

    # Metric rows become columns; explicitly supplied sample labels
    # become the sample_id index.
    mq_res = pd.read_csv(
        mq_file,
        sep="\t",
        index_col=0,
        dtype=str,
    ).transpose()

    mq_res.index.name = "sample_id"
    mq_res.columns.name = None
    mq_res = mq_res.reset_index()[["sample_id"] + mq_cols]

    for column in mq_cols:
        mq_res[column] = pd.to_numeric(
            mq_res[column], errors="raise"
        )

    return mq_res

def process_flagstat(stat_file, sample_id):
    colnames=["QC_reads","failed_reads","name"]
    flagstat = pd.read_csv(stat_file, sep="\t", index_col=False, header=None, names=colnames)
    stats = {
        'sample_id': sample_id,
        'total_reads': flagstat["QC_reads"][0],
        'mapped_reads': flagstat.loc[flagstat["name"]=="mapped", "QC_reads"].iloc[0],
        'mapped_percent': flagstat.loc[flagstat["name"]=="mapped %", "QC_reads"].iloc[0],
    }
    return pd.DataFrame([stats])


def process_abundance_data(abundance_file):
    abundance_data = pd.read_csv(abundance_file, sep="\t", index_col=0)

    presence = (abundance_data > 0)

    n_presence = presence.sum(axis=0)
    mean_present = abundance_data.where(presence).mean(axis=0)

    abundance_summary = pd.DataFrame({
        'sample_id': abundance_data.columns,
        'n_present': n_presence.values
    })

    return(abundance_summary)

def process_mapping_stats(flagstat_files, sample_ids):
    mapping_summaries = []

    for stat_file, sample_id in bind_sample_inputs(
        flagstat_files, sample_ids, "mapping statistics"
    ):
        mapping_summaries.append(process_flagstat(stat_file, sample_id))

    if not mapping_summaries:
        return pd.DataFrame(
            columns=[
                "sample_id",
                "total_reads",
                "mapped_reads",
                "mapped_percent",
            ]
        )
    mapping_summary = pd.concat(mapping_summaries, ignore_index=True)

    return mapping_summary

def main():
    sys.path.insert(
        0,
        str(Path(snakemake.input.provirus_helper).parent),
    )
    from stats_provirus import provirus_mask

    samplewise_summary = summarize_virus_id_stats(
        snakemake.input.virus_id_tables,
        snakemake.params.sample_ids,
        provirus_mask=provirus_mask,
    )

    if snakemake.input.mq_report:
        mq_stats = process_metaquast(mq_file=snakemake.input.mq_report)
        samplewise_summary = pd.merge(left=samplewise_summary, right=mq_stats, how="outer", on=["sample_id"])

    if snakemake.input.rel_abund:
        abundance_stats = process_abundance_data(abundance_file=snakemake.input.rel_abund)
        samplewise_summary = pd.merge(left=samplewise_summary, right=abundance_stats, how="outer", on=["sample_id"])

    if snakemake.input.mapping_cohort:
        helper_directory = str(
            Path(snakemake.input.cohort_helper).parent
        )
        sys.path.insert(0, helper_directory)
        from cohort_state import read_cohort_state

        cohort = read_cohort_state(
            snakemake.input.mapping_cohort[0]
        )

        if cohort["state"] == "empty":
            if snakemake.input.flagstat:
                raise ValueError(
                    "flagstat inputs supplied for an empty reference"
                )

            mapping_stats = process_mapping_stats([], [])
        else:
            mapping_stats = process_mapping_stats(
                flagstat_files=snakemake.input.flagstat,
                sample_ids=snakemake.params.mapping_sample_ids,
            )

        samplewise_summary = pd.merge(
            left=samplewise_summary,
            right=mapping_stats,
            how="outer",
            on=["sample_id"],
        )

    publish_result(
        samplewise_summary,
        snakemake.output.sample_stats,
        snakemake.output.execution,
        key="sample_id",
        producer="get_sample_stats.py",
    )

if __name__ == "__main__":
    main()
