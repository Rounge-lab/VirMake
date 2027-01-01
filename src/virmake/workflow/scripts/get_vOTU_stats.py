"""
script to retrieve statistics for the viral genomes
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


def process_taxonomy_info(taxonomy_file):
    # taxonomy_cols = ["Scaffold","Closer","Accession","Status","VC","Level",
    #                  "Host","BaltimoreGroup","Realm","Kingdom","Phylum","Class",
    #                  "Order","Family","Subfamily","Genus"]
    taxonomy_cols = ["Genome", "realm_prediction","kingdom_prediction",
                     "phylum_prediction","class_prediction",
                     "order_prediction","family_prediction",
                     "subfamily_prediction","genus_prediction"]

    taxonomy = pd.read_csv(taxonomy_file, index_col=False)
    taxonomy = taxonomy[taxonomy_cols]
    taxonomy = taxonomy.rename(columns={"Genome": "vOTU"})

    return taxonomy


def summarize_votu_group(grp, provirus_mask):
    representative_ids = grp["old_id"].dropna().unique()
    if len(representative_ids) != 1:
        raise ValueError("expected one representative ID per vOTU")

    representative = grp.loc[
        grp["virus_id"] == representative_ids[0]
    ]
    if len(representative) != 1:
        raise ValueError("expected exactly one representative quality row")

    row = representative.iloc[0]

    return pd.Series({
        "n_genomes": len(grp),
        "vOTU_length": row["length"],
        "vOTU_provirus": bool(provirus_mask(representative).iloc[0]),
        "vOTU_checkv_quality": row["checkv_quality"],
        "vOTU_checkv_completeness": row["completeness"],
        "pangenome_median_length": grp["length"].median(),
        "pangenome_min_length": grp["length"].min(),
        "pangenome_max_length": grp["length"].max(),
        "pangenome_n_provirus": int(provirus_mask(grp).sum()),
    })


def process_derep_virus_specs(
    specs_file, derep_file, id_file, provirus_mask
):
    specs_cols = ["virus_id","vir_id_tool","length",
                  "start","end","provirus","vir_id_provirus_assignment",
                  "checkv_quality","miuvig_quality","completeness"]

    specs = pd.read_csv(specs_file, sep='\t')
    specs = specs[specs_cols]

    derep = pd.read_csv(derep_file, sep="\t")
    derep = derep[
        ["representative_id", "member_id", "vOTU"]
    ].rename(
        columns={
            "representative_id": "old_id",
            "member_id": "virus_id",
        }
    )

    combined_virus_pred_data = pd.merge(left=specs, right=derep, how="left", on="virus_id")

    if derep.empty:
        return pd.DataFrame(columns=[
            "vOTU",
            "n_genomes",
            "vOTU_length",
            "vOTU_provirus",
            "vOTU_checkv_quality",
            "vOTU_checkv_completeness",
            "pangenome_median_length",
            "pangenome_min_length",
            "pangenome_max_length",
            "pangenome_n_provirus",
        ])

    derep_proc_specs = (
        combined_virus_pred_data
        .groupby("vOTU")
        .apply(
            lambda grp: summarize_votu_group(grp, provirus_mask)
        )
        .reset_index()
    )

    return derep_proc_specs

def process_abundance_data(abundance_file):
    abundance_data = pd.read_csv(abundance_file, sep="\t", index_col=0)

    presence = (abundance_data > 0)

    n_presence = presence.sum(axis=1)
    mean_present = abundance_data.where(presence).mean(axis=1)

    abundance_summary = pd.DataFrame({
        'vOTU': abundance_data.index,
        'n_present': n_presence.values,
        'mean_present': mean_present.values.round(2),
    })

    return(abundance_summary)

def get_dramv_summary(dramv_summary_file):
    dramv_cols = ["vOTU", "Gene count", "Strand switches", "potential AMG count",
                  "Transposase present", "Possible Non-Viral Contig"]#,
                #   "Viral genes with unknown function", "Viral hypothetical genes",
                #   "Viral genes with viral benefits", "Viral genes with host benefits",
                #   "Viral structure genes"]
    dramv_summary = pd.read_csv(dramv_summary_file, sep="\t", index_col=0)
    dramv_summary.index.name = "vOTU"
    dramv_summary.reset_index(inplace=True)
    dramv_summary["vOTU"] = dramv_summary["vOTU"].str.replace(
        r"-cat_\d+$",
        "",
        regex=True,
    )

    if dramv_summary["vOTU"].duplicated().any():
        raise ValueError(
            "DRAM statistics contain multiple rows for one canonical vOTU"
        )

    dramv_summary = dramv_summary[dramv_cols]

    return dramv_summary

def main():
    sys.path.insert(
        0,
        str(Path(snakemake.input.provirus_helper).parent),
    )
    from stats_provirus import provirus_mask

    taxonomy = process_taxonomy_info(taxonomy_file=snakemake.input.taxonomy)

    derep_viral_specs = process_derep_virus_specs(
        specs_file=snakemake.input.gathered_specs,
        derep_file=snakemake.input.derep_file,
        id_file=snakemake.input.contig_id_file,
        provirus_mask=provirus_mask,
    )

    combined_table = pd.merge(left=derep_viral_specs, right=taxonomy, how="outer", on=["vOTU"])

    if snakemake.input.rel_abund:
        abundance_stats = process_abundance_data(abundance_file=snakemake.input.rel_abund)
        combined_table = pd.merge(left=combined_table, right=abundance_stats, how="outer", on=["vOTU"])

    if snakemake.input.DRAM_distilled_stats:
        dram_stats_path = (
            Path(str(snakemake.input.DRAM_distilled_stats))
            / "vMAG_stats.tsv"
        )
        dram_stats = get_dramv_summary(
            dramv_summary_file=dram_stats_path,
        )
        combined_table = pd.merge(
            left=combined_table,
            right=dram_stats,
            how="outer",
            on=["vOTU"],
        )

    publish_result(
        combined_table,
        snakemake.output.vOTU_stats,
        snakemake.output.execution,
        key="vOTU",
        producer="get_vOTU_stats.py",
    )


if __name__ == "__main__":
    main()
