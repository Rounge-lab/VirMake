from pathlib import Path

REPORT_OUTPUT = Path(config["path"]["output"])
REPORT_LAYOUT = str(
    Path(config["path"]["samples"]).parent / "config" / "report_layout.yml"
)

# Explicit ordered registry. These are command arguments, not DAG inputs:
# optional entries must never schedule their producers.
REPORT_STAGE_MANIFESTS = [
    str(REPORT_OUTPUT / "qc_manifest.json"),
    str(REPORT_OUTPUT / "assembly_manifest.json"),
    str(REPORT_OUTPUT / "identification_manifest.json"),
    str(REPORT_OUTPUT / "taxonomy_manifest.json"),
    str(REPORT_OUTPUT / "mapping_manifest.json"),
    str(REPORT_OUTPUT / "function_manifest.json"),
    str(REPORT_OUTPUT / "stats_manifest.json"),
]

REPORT_TARGET = config.get("report_target", "all")
REPORT_TARGETS = (
    "qc",
    "assembly",
    "identification",
    "mapping",
    "taxonomy",
    "function",
    "stats",
)

if REPORT_TARGET not in ("all", *REPORT_TARGETS):
    raise ValueError(
        f"Invalid report_target {REPORT_TARGET!r}; expected all or "
        + ", ".join(REPORT_TARGETS)
    )


def report_stage_completion(stage):
    """Return each stage's completion contract, not its public target."""
    if stage == "qc":
        return [str(REPORT_OUTPUT / "qc_manifest.json")]
    if stage == "assembly":
        return [str(REPORT_OUTPUT / "assembly_manifest.json")]
    if stage == "identification":
        return [str(REPORT_OUTPUT / "identification_manifest.json")]
    if stage == "taxonomy":
        return [str(REPORT_OUTPUT / "taxonomy_manifest.json")]
    if stage == "mapping":
        completion = [str(REPORT_OUTPUT / "mapping_manifest.json")]
        if config["rule_inclusion"]["all"]["instrain"]:
            completion.append(
                str(
                    REPORT_OUTPUT
                    / "instrain/comparison/output/comparison_comparisonsTable.tsv"
                )
            )
        return completion
    if stage == "function":
        return [str(REPORT_OUTPUT / "function_manifest.json")]
    if stage == "stats":
        return [str(REPORT_OUTPUT / "stats_manifest.json")]
    return [config["path"]["temp"] + "/finished_" + stage.upper()]


def all_analysis_completion():
    """Preserve the original ALL analysis dependencies and their order."""
    return [
        path
        for stage in REPORT_TARGETS
        if config["rule_inclusion"]["all"][stage]
        for path in report_stage_completion(stage)
    ]


def selected_analysis_completion(wildcards):
    if REPORT_TARGET == "all":
        return all_analysis_completion()
    return report_stage_completion(REPORT_TARGET)


rule combine_report_manifest:
    input:
        completion=selected_analysis_completion,
    output:
        manifest=str(REPORT_OUTPUT / "manifest.json"),
    log:
        config["path"]["log"] + "/report_combine.log",
    benchmark:
        config["path"]["benchmark"] + "/report_combine.txt"
    conda:
        config["path"]["envs"] + "/coda.yaml"
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["tiny"],
    params:
        manifests=REPORT_STAGE_MANIFESTS,
    shell:
        """
        workflow-coda combine {output.manifest:q} \
            {params.manifests:q} \
            --on-missing notice \
            --on-missing-artifact fail \
            >{log:q} 2>&1
        """


rule build_report:
    input:
        manifest=rules.combine_report_manifest.output.manifest,
        layout=REPORT_LAYOUT,
    output:
        html=str(REPORT_OUTPUT / "report.html"),
    log:
        config["path"]["log"] + "/report_build.log",
    benchmark:
        config["path"]["benchmark"] + "/report_build.txt"
    conda:
        config["path"]["envs"] + "/coda.yaml"
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["tiny"],
    shell:
        """
        workflow-coda build {input.manifest:q} \
            {input.layout:q} \
            -o {output.html:q} \
            >{log:q} 2>&1
        """


rule REPORT:
    input:
        rules.build_report.output.html,
    threads: 1
    resources:
        mem_mb=config["memory"]["small"],
        runtime=config["time"]["tiny"],
    params:
        cleanup="yes" if REPORT_TARGET == "all" else "no",
        temp=config["path"]["temp"],
    shell:
        """
        if [ {params.cleanup:q} = yes ]; then
            rm -rdf -- {params.temp:q}
        fi
        """
