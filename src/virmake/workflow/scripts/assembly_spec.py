"""Assembly artifact paths and workflow-coda declarations."""

SUMMARY_TABLES = (
    "Duplication_ratio.tsv",
    "Genome_fraction.tsv",
    "Largest_alignment.tsv",
    "Largest_contig.tsv",
    "LGA50.tsv",
    "Misassembled_contigs_length.tsv",
    "NGA50.tsv",
    "num_contigs.tsv",
    "num_indels_per_100_kbp.tsv",
    "num_misassemblies.tsv",
    "num_mismatches_per_100_kbp.tsv",
    "num_Ns_per_100_kbp.tsv",
    "Total_aligned_length.tsv",
    "Total_length_(ge_10000_bp).tsv",
    "Total_length_(ge_1000_bp).tsv",
    "Total_length_(ge_50000_bp).tsv",
    "Total_length.tsv",
)

QUAST_SUMMARY_METRICS = {
    "Genome_fraction.tsv": "genome_fraction",
    "NGA50.tsv": "nga50",
    "num_misassemblies.tsv": "misassemblies",
    "num_mismatches_per_100_kbp.tsv": "mismatches_per_100_kbp",
}


def metaquast_artifact_paths():
    return [
        "assembly/metaquast/report.tsv",
        *(
            f"assembly/metaquast/summary/{name}"
            for name in SUMMARY_TABLES
        ),
    ]


def assembly_artifact_paths(metaquast):
    return [
        "assembly/provenance.json",
        *(metaquast_artifact_paths() if metaquast else []),
    ]


def build_assembly_spec(sample_ids, producer_version, metaquast):
    if not producer_version.strip():
        raise ValueError("producer_version must be non-blank")
    if len(sample_ids) != len(set(sample_ids)):
        raise ValueError("duplicate sample_id")
    if metaquast and not sample_ids:
        raise ValueError("MetaQUAST requires at least one sample")

    artifacts = [
        {
            "file": "assembly/provenance.json",
            "id": "assembly-provenance",
            "type": "virmake.assembly.provenance",
            "format": "json",
            "module_id": "assembly",
            "schema_version": "1.0",
            "criteria": {
                "keys": [
                    "schema_version",
                    "assemblies",
                    "metaquast",
                    "summary",
                ],
            },
        }
    ]

    if metaquast:
        for index, path in enumerate(metaquast_artifact_paths()):
            # Preserve existing artifact identities and ordering.
            identity = (
                "metaquast-report"
                if index == 0
                else f"metaquast-summary-{index:02d}"
            )

            if index == 0:
                artifact_format = "bio.quast_report"
                criteria = {
                    "required_metrics": ["# contigs", "Total length"],
                }
            else:
                filename = SUMMARY_TABLES[index - 1]
                metric = QUAST_SUMMARY_METRICS.get(filename)

                if metric is not None:
                    artifact_format = "bio.quast_summary"
                    criteria = {"metric": metric}
                else:
                    artifact_format = "core.tabular"
                    criteria = {
                        "sep": "\t",
                        "header": True,
                        "columns": list(sample_ids),
                        "min_rows": 1,
                    }

            artifacts.append(
                {
                    "file": path,
                    "id": identity,
                    "type": f"virmake.assembly.{identity}",
                    "format": artifact_format,
                    "module_id": "assembly",
                    "schema_version": "1.0",
                    "criteria": criteria,
                }
            )

    return {
        "producer": {
            "name": "virmake",
            "version": producer_version,
        },
        "artifacts": artifacts,
    }
