"""Integration tests: Snakemake dryruns over a synthetic run dir.

- the full `all` DAG closes without any downloaded database (db flags are
  rule outputs — review finding from setup_db.smk);
- `virmake db -n` builds the SETUP_DB sub-DAG under explicit deployment flags;
- the workflow profile is accepted by the pinned snakemake (strict key check);
- legacy `--until TARGET` is DAG-equivalent to explicit `TARGET`.
"""

import re
import subprocess
import sys
from pathlib import Path

import pytest
import yaml
from click.testing import CliRunner

from virmake import paths
from virmake.cli import cli

pytestmark = [
    pytest.mark.integration,
    pytest.mark.skipif(
        sys.platform != "linux",
        reason="snakemake workflow execution is Linux-only",
    ),
]


@pytest.fixture(scope="module")
def rundir(tmp_path_factory):
    base = tmp_path_factory.mktemp("integration")
    reads = base / "reads"
    reads.mkdir()
    for sample in ("A", "B"):
        for frac in ("1", "2"):
            (reads / f"{sample}_{frac}.fastq.gz").write_text("")
    run = base / "run"
    result = CliRunner().invoke(
        cli,
        [
            "prep",
            str(run),
            "--reads",
            str(reads),
            "--db-dir",
            str(base / "db"),
            "--envs-dir",
            str(base / "envs"),
        ],
    )
    assert result.exit_code == 0, result.output
    return run


def _snakemake_dryrun(rundir: Path, *args: str) -> subprocess.CompletedProcess:
    cmd = [
        sys.executable,
        "-m",
        "snakemake",
        "--snakefile",
        str(paths.snakefile()),
        "--directory",
        str(rundir),
        "--configfile",
        str(rundir / "config" / "params.yaml"),
        "--cores",
        "1",
        *args,
    ]
    return subprocess.run(cmd, capture_output=True, text=True, timeout=600)


def _job_rules(proc: subprocess.CompletedProcess) -> set[str]:
    """Rule names from Snakemake's dry-run Job stats table."""
    combined = proc.stdout + "\n" + proc.stderr
    lines = combined.splitlines()

    position = next(
        (index for index, line in enumerate(lines) if line.strip() == "Job stats:"),
        None,
    )
    if position is None:
        raise AssertionError(f"No Job stats table in dry-run output:\n{combined}")

    rules = set()
    started = False

    for line in lines[position + 1 :]:
        match = re.fullmatch(
            r"\s*([A-Za-z_][A-Za-z0-9_]*)\s+\d+(?:\s+\d+)*\s*",
            line,
        )
        if match:
            started = True
            name = match.group(1)
            if name == "total":
                break
            rules.add(name)
        elif started:
            break

    assert rules, f"Empty Job stats table in dry-run output:\n{combined}"
    return rules


class TestCliDryruns:
    def test_run_all_dryrun_closes_dag(self, rundir):
        result = CliRunner().invoke(cli, ["run", str(rundir), "all", "-n"])
        assert result.exit_code == 0, result.output

    def test_run_qc_dryrun_accepts_workflow_profile(self, rundir):
        result = CliRunner().invoke(cli, ["run", str(rundir), "qc", "-n"])
        assert result.exit_code == 0, result.output

    def test_db_dryrun_targets_setup_db(self, rundir):
        result = CliRunner().invoke(cli, ["db", str(rundir), "-n"])
        assert result.exit_code == 0, result.output


class TestUntilEquivalence:
    @pytest.mark.parametrize("target", ["QC", "MAPPING"])
    def test_explicit_target_matches_legacy_until(self, rundir, target):
        direct = _snakemake_dryrun(rundir, target, "-n")
        until = _snakemake_dryrun(rundir, "--until", target, "-n")
        assert direct.returncode == 0, direct.stdout + direct.stderr
        assert until.returncode == 0, until.stdout + until.stderr
        assert _job_rules(direct) == _job_rules(until), (
            f"--until {target} and target {target} DAGs differ:\n"
            f"only-target: {sorted(_job_rules(direct))}\n"
            f"only-until:  {sorted(_job_rules(until))}"
        )


class TestDeclaredTrimmingInputs:
    @pytest.mark.parametrize(
        ("filenames", "directory_name"),
        [
            (("A_1.fastq", "A_2.fastq"), "plain"),
            (("A_R1.fastq.gz", "A_R2.fastq.gz"), "r-suffix"),
            (("A_1.fastq", "A_2.fastq.gz"), "mixed"),
            (("A_R1.fastq.gz", "A_R2.fastq"), "reads with spaces"),
        ],
    )
    def test_fastp_uses_declared_paths(self, tmp_path, filenames, directory_name):
        reads = tmp_path / directory_name
        reads.mkdir()
        for filename in filenames:
            (reads / filename).write_text("")

        run = tmp_path / "run"
        prepared = CliRunner().invoke(
            cli,
            [
                "prep",
                str(run),
                "--reads",
                str(reads),
                "--db-dir",
                str(tmp_path / "db"),
                "--envs-dir",
                str(tmp_path / "envs"),
            ],
        )
        assert prepared.exit_code == 0, prepared.output

        outputs = [
            str(run / "results/output/reads/reads_qc/A_1.fastq.gz"),
            str(run / "results/output/reads/reads_qc/A_2.fastq.gz"),
            str(run / "results/output/qc/fastp/A.json"),
        ]
        proc = _snakemake_dryrun(run, *outputs, "-n", "--printshellcmds")
        combined = proc.stdout + proc.stderr
        assert proc.returncode == 0, combined
        assert _job_rules(proc) == {"fastp_pe"}

        for filename in filenames:
            assert str(reads / filename) in combined

        assert "--disable_html" not in combined
        workdir = run / "results/output/qc/work/fastp/A"
        assert f"--html {workdir}/fastp.html" in combined
        assert f"--json {workdir}/fastp.json" in combined
        assert f"rm -rf -- {workdir}" in combined
        assert "--html /dev/null" not in combined

        if " " in directory_name:
            for filename in filenames:
                assert f"'{reads / filename}'" in combined


class TestSuppliedAssemblyRouting:
    @pytest.mark.parametrize("with_reads", [False, True])
    def test_supplied_contigs_bypass_assembly(self, tmp_path, with_reads):
        contigs = tmp_path / "supplied contigs"
        contigs.mkdir()
        supplied = contigs / "A.fasta"
        original = b">A\nACGT\n"
        supplied.write_bytes(original)

        run = tmp_path / "run"
        args = [
            "prep",
            str(run),
            "--contigs",
            str(contigs),
            "--db-dir",
            str(tmp_path / "db"),
            "--envs-dir",
            str(tmp_path / "envs"),
        ]
        if with_reads:
            reads = tmp_path / "reads"
            reads.mkdir()
            for mate in ("1", "2"):
                (reads / f"A_{mate}.fastq").write_text("")
            args += ["--reads", str(reads)]

        prepared = CliRunner().invoke(cli, args)
        assert prepared.exit_code == 0, prepared.output

        # Isolate assembly completion from optional MetaQUAST/database work.
        params_path = run / "config/params.yaml"
        params = yaml.safe_load(params_path.read_text())
        params["rule_inclusion"]["all"]["metaquast"] = False
        params_path.write_text(
            yaml.safe_dump(params, sort_keys=False),
            encoding="utf-8",
        )

        proc = _snakemake_dryrun(run, "ASSEMBLY", "-n", "--printshellcmds")
        combined = proc.stdout + proc.stderr
        assert proc.returncode == 0, combined

        # External contigs always bypass assembler producers.
        # Read-bearing samples still require the full QC stage.
        rules = _job_rules(proc)
        assert "ASSEMBLY" in rules
        assert rules.isdisjoint({"metaSpades", "run_megahit"}), combined

        qc_rules = {
            "fastp_pe",
            "fastqc",
            "write_qc_spec",
            "verify_qc",
        }
        assert rules.isdisjoint({"stage_fastqc_read", "extract_fastqc"}), combined
        if with_reads:
            assert qc_rules <= rules, combined
        else:
            assert rules.isdisjoint(qc_rules | {"fastp_se"}), combined

        assert supplied.read_bytes() == original

        # Declaration loading must reject missing supplied contigs
        # rather than silently falling back to generated assembly.
        # This checks input validation, not DAG dependency membership.
        supplied.unlink()
        try:
            missing = _snakemake_dryrun(run, "ASSEMBLY", "-n", "--printshellcmds")
            missing_output = missing.stdout + missing.stderr

            assert missing.returncode != 0, missing_output
            assert "supplied input is not an existing file:" in missing_output, (
                missing_output
            )
            assert str(supplied) in missing_output, missing_output
        finally:
            supplied.write_bytes(original)

        assert supplied.read_bytes() == original


@pytest.mark.parametrize(
    ("assembler", "producer"),
    [
        ("metaSpades", "metaSpades"),
        ("megahit", "run_megahit"),
    ],
)
@pytest.mark.parametrize("keep_assembly", [False, True])
def test_canonical_contigs_select_one_producer(
    tmp_path, assembler, producer, keep_assembly
):
    reads = tmp_path / "reads"
    reads.mkdir()
    for mate in ("1", "2"):
        (reads / f"A_{mate}.fastq").write_text("")

    run = tmp_path / "run"
    prepared = CliRunner().invoke(
        cli,
        [
            "prep",
            str(run),
            "--reads",
            str(reads),
            "--db-dir",
            str(tmp_path / "db"),
            "--envs-dir",
            str(tmp_path / "envs"),
        ],
    )
    assert prepared.exit_code == 0, prepared.output

    params_path = run / "config/params.yaml"
    params = yaml.safe_load(params_path.read_text())
    params["assembler"] = assembler
    params["keep_assembly"] = keep_assembly
    params_path.write_text(
        yaml.safe_dump(params, sort_keys=False),
        encoding="utf-8",
    )

    target = run / "results/output/contigs/A_contigs.fasta"
    proc = _snakemake_dryrun(run, str(target), "-n", "--printshellcmds")
    combined = proc.stdout + proc.stderr
    assert proc.returncode == 0, combined
    assert _job_rules(proc) == {"fastp_pe", producer}
    assert str(target) in combined


def test_assembly_requires_full_qc_even_when_all_qc_is_disabled(tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    for mate in ("1", "2"):
        (reads / f"A_{mate}.fastq").write_text("")

    run = tmp_path / "run"
    prepared = CliRunner().invoke(
        cli,
        [
            "prep",
            str(run),
            "--reads",
            str(reads),
            "--db-dir",
            str(tmp_path / "db"),
            "--envs-dir",
            str(tmp_path / "envs"),
        ],
    )
    assert prepared.exit_code == 0, prepared.output

    params_path = run / "config/params.yaml"
    params = yaml.safe_load(params_path.read_text())
    params["rule_inclusion"]["all"]["qc"] = False
    params["rule_inclusion"]["all"]["metaquast"] = False
    params_path.write_text(
        yaml.safe_dump(params, sort_keys=False),
        encoding="utf-8",
    )

    proc = _snakemake_dryrun(run, "ASSEMBLY", "-n")
    combined = proc.stdout + proc.stderr
    assert proc.returncode == 0, combined
    assert {
        "ASSEMBLY",
        "metaSpades",
        "fastp_pe",
        "fastqc",
        "write_qc_spec",
        "verify_qc",
        "write_assembly_provenance",
        "write_assembly_spec",
        "verify_assembly",
    } <= _job_rules(proc), combined
    assert _job_rules(proc).isdisjoint({"stage_fastqc_read", "extract_fastqc"}), (
        combined
    )


class TestVcontact3DatabaseRouting:
    def test_taxonomy_requires_verification_and_resolved_metadata(self, tmp_path):
        run = tmp_path / "run"
        db = tmp_path / "db"
        contigs = tmp_path / "contigs"
        contigs.mkdir()
        (contigs / "A.fasta").write_text(">A\nACGT\n", encoding="utf-8")

        prepared = CliRunner().invoke(
            cli,
            [
                "prep",
                str(run),
                "--contigs",
                str(contigs),
                "--db-dir",
                str(db),
                "--envs-dir",
                str(tmp_path / "envs"),
            ],
        )
        assert prepared.exit_code == 0, prepared.output

        output = run / "results/output"
        identification = output / "identification_manifest.json"

        # Exercise taxonomy routing with a valid supplied-contigs sample,
        # including required upstream analysis dependencies.
        proc = _snakemake_dryrun(
            run,
            "TAXONOMY",
            "-n",
            "--printshellcmds",
        )
        combined = proc.stdout + proc.stderr

        required_rules = {
            "install_vcontact3",
            "verify_vcontact3",
            "vcontact3",
            "write_taxonomy_spec",
            "verify_taxonomy",
            "TAXONOMY",
        }

        assert proc.returncode == 0, combined
        assert required_rules <= _job_rules(proc), combined

        database_check = output / "database_checks/vcontact3.json"
        database_metadata = output / "database_setup/vcontact3.json"

        assert str(database_check) in combined
        assert str(database_metadata) in combined
        assert str(db / "vcontact3/data") in combined

        # Taxonomy delegates release consumption and execution to its runner.
        assert str(paths.scripts_dir() / "run_taxonomy.py") in combined
        assert f"--database-metadata {database_metadata}" in combined
        assert f"--database-check {database_check}" in combined
        assert f"--identification-manifest {identification}" in combined

        assert str(output / "taxonomy/provenance.json") in combined
        assert str(output / "taxonomy_manifest.json") in combined

        # A dry run must not acquire or publish a shared installation.
        assert not db.exists()


@pytest.mark.parametrize(
    ("install_rule", "verify_rule"),
    [
        ("install_refseq", "verify_refseq"),
        ("install_vs2", "verify_vs2"),
        ("install_genomad", "verify_genomad"),
        ("install_checkv", "verify_checkv"),
        ("install_vcontact3", "verify_vcontact3"),
        ("install_dram", "verify_dram"),
    ],
)
def test_explicit_database_verification_closes_only_database_dag(
    tmp_path, install_rule, verify_rule
):
    run = tmp_path / "run"
    prepared = CliRunner().invoke(
        cli,
        [
            "prep",
            str(run),
            "--db-dir",
            str(tmp_path / "db"),
            "--envs-dir",
            str(tmp_path / "envs"),
        ],
    )
    assert prepared.exit_code == 0, prepared.output

    # Explicit selection must work independently of stage inclusion.
    params_path = run / "config/params.yaml"
    params = yaml.safe_load(params_path.read_text())
    for stage in ("metaquast", "identification", "taxonomy", "function"):
        params["rule_inclusion"]["all"][stage] = False
    params_path.write_text(
        yaml.safe_dump(params, sort_keys=False),
        encoding="utf-8",
    )

    proc = _snakemake_dryrun(
        run,
        verify_rule,
        "-n",
        "--printshellcmds",
    )
    combined = proc.stdout + proc.stderr

    assert proc.returncode == 0, combined
    assert _job_rules(proc) == {
        install_rule,
        verify_rule,
    }, combined

    # A dry run must not acquire or publish a shared installation.
    assert not (tmp_path / "db").exists()


@pytest.mark.parametrize("empty_reference", [True, False])
def test_resolved_cohort_selects_mapping_dependencies(tmp_path, empty_reference):
    reads = tmp_path / "reads"
    reads.mkdir()
    for sample in ("A", "B"):
        for mate in ("1", "2"):
            (reads / f"{sample}_{mate}.fastq").write_text("")

    run = tmp_path / "run"
    prepared = CliRunner().invoke(
        cli,
        [
            "prep",
            str(run),
            "--reads",
            str(reads),
            "--db-dir",
            str(tmp_path / "db"),
            "--envs-dir",
            str(tmp_path / "envs"),
        ],
    )
    assert prepared.exit_code == 0, prepared.output

    output = run / "results/output"
    genomes = output / "identification/galah/vOTUs.fasta"
    genomes.parent.mkdir(parents=True, exist_ok=True)
    genomes.write_text(
        "" if empty_reference else ">vOTU00001\nACGT\n",
        encoding="utf-8",
    )

    # Supply QC files so this isolated mapping test does not schedule fastp.
    qc = output / "reads/reads_qc"
    qc.mkdir(parents=True, exist_ok=True)
    for sample in ("A", "B"):
        for mate in ("1", "2"):
            (qc / f"{sample}_{mate}.fastq.gz").write_bytes(b"")

    cohort = output / "identification/galah/cohort_state.json"

    # Execute the real checkpoint, but exclude upstream scientific producers.
    # The helper's name is historical: without "-n", it executes Snakemake.
    completed = _snakemake_dryrun(
        run,
        str(cohort),
        "--allowed-rules",
        "describe_votu_cohort",
        "--rerun-triggers",
        "mtime",
    )
    combined = completed.stdout + completed.stderr
    assert completed.returncode == 0, combined
    assert cohort.is_file(), combined

    from virmake.workflow.scripts.cohort_state import read_cohort_state

    assert read_cohort_state(cohort)["state"] == (
        "empty" if empty_reference else "nonempty"
    )

    # Leave coverage absent so Snakemake must evaluate its input functions.
    proc = _snakemake_dryrun(
        run,
        str(output / "mapping/rel_abundance_table.tsv"),
        "-n",
        "--allowed-rules",
        "describe_votu_cohort",
        "combine_coverage",
        "build_index",
        "read_mapping",
        "pileup",
        "--rerun-triggers",
        "mtime",
    )
    combined = proc.stdout + proc.stderr
    assert proc.returncode == 0, combined

    scheduled = _job_rules(proc)
    assert "combine_coverage" in scheduled, combined

    mapping_rules = {"build_index", "read_mapping", "pileup"}
    if empty_reference:
        assert scheduled.isdisjoint(mapping_rules), combined
    else:
        assert mapping_rules <= scheduled, combined

    # Coverage was only dry-run: no measurements or aggregates were produced.
    assert not (output / "mapping/rel_abundance_table.tsv").exists()
    assert not (tmp_path / "db").exists()

    if not empty_reference:
        return

    # Execute the real empty-reference coverage checkpoint.
    # No pileup/index/mapping rules are allowed or needed.
    coverage = _snakemake_dryrun(
        run,
        str(output / "mapping/rel_abundance_table.tsv"),
        "--allowed-rules",
        "describe_votu_cohort",
        "combine_coverage",
        "--rerun-triggers",
        "mtime",
    )
    combined = coverage.stdout + coverage.stderr
    assert coverage.returncode == 0, combined

    abundance = output / "mapping/rel_abundance_table.tsv"
    assert abundance.read_text(encoding="utf-8").splitlines() == ["vOTU\tA\tB"]

    import json

    evidence_path = output / "mapping/work/evidence/combine_coverage.json"
    evidence = json.loads(evidence_path.read_text(encoding="utf-8"))
    assert evidence["status"] == "skipped_empty"
    assert evidence["inputs"]["sample_ids"] == ["A", "B"]
    assert evidence["inputs"]["covstats"] == []
    assert evidence["inputs"]["binned_coverage"] == []

    comparison = output / "mapping/instrain/comparison"

    # Resolve the completed coverage checkpoint through the real
    # samples_for_instrain() input function.
    selection = _snakemake_dryrun(
        run,
        str(comparison),
        "-n",
        "--printshellcmds",
        "--allowed-rules",
        "describe_votu_cohort",
        "combine_coverage",
        "instrain_compare",
        "instrain_profile",
        "read_mapping",
        "build_index",
        "--rerun-triggers",
        "mtime",
    )
    combined = selection.stdout + selection.stderr
    assert selection.returncode == 0, combined

    scheduled = _job_rules(selection)
    assert "instrain_compare" in scheduled, combined
    assert scheduled.isdisjoint(
        {
            "instrain_profile",
            "read_mapping",
            "build_index",
            "pileup",
            "flagstat",
        }
    ), combined

    assert str(paths.scripts_dir() / "run_instrain_compare.py") in combined
    assert "--profile " not in combined

    # Actually execute the comparison skip publisher through Snakemake.
    # Excluding scientific producers makes accidental profile selection fail.
    published = _snakemake_dryrun(
        run,
        str(comparison),
        "--allowed-rules",
        "describe_votu_cohort",
        "combine_coverage",
        "instrain_compare",
        "--rerun-triggers",
        "mtime",
    )
    combined = published.stdout + published.stderr
    assert published.returncode == 0, combined

    document = json.loads((comparison / "execution.json").read_text(encoding="utf-8"))
    assert document["execution"] == {
        "status": "skipped_empty",
        "reason": "no_profiles_selected",
        "command": None,
        "returncode": None,
    }
    assert document["inputs"]["profiles"] == []
    assert document["artifacts"] == []

    assert not (comparison / "output").exists()
    assert not (output / "mapping/instrain/profiles/A").exists()
    assert not (output / "mapping/instrain/profiles/B").exists()
    assert not (output / "mapping/index").exists()
    assert not (output / "mapping/pileup").exists()
    assert not (output / "mapping/work/instrain_compare/cohort").exists()
    assert not (tmp_path / "db").exists()
