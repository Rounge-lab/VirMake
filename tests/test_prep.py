from pathlib import Path
from uuid import UUID

import pandas as pd
import platformdirs
import pytest
import yaml
from click.testing import CliRunner

from virmake.cli import cli


@pytest.fixture
def patched_defaults(monkeypatch, tmp_path):
    """Point per-user resource defaults at tmp_path/'appdata'."""
    appdata = tmp_path / "appdata"
    monkeypatch.setattr(
        platformdirs, "user_data_dir", lambda appname, **kw: str(appdata)
    )
    return appdata


@pytest.fixture
def reads_dir(tmp_path):
    d = tmp_path / "reads"
    d.mkdir()
    for name in ("A_1.fastq", "A_2.fastq"):
        (d / name).write_text("")
    return d


@pytest.fixture
def contigs_dir(tmp_path):
    d = tmp_path / "contigs"
    d.mkdir()
    (d / "A.fasta").write_text("")
    return d


class TestPrepTree:
    def test_creates_full_tree(self, tmp_path, patched_defaults):
        rundir = tmp_path / "run"
        result = CliRunner().invoke(cli, ["prep", str(rundir), "--yes"])
        assert result.exit_code == 0, result.output
        assert (rundir / "samples.tsv").is_file()
        assert (rundir / "config" / "params.yaml").is_file()
        assert (rundir / "config" / "config.yaml").is_file()
        assert (rundir / "config" / "slurm" / "config.yaml").is_file()
        for sub in ("output", "log", "benchmark", "temp"):
            assert (rundir / "results" / sub).is_dir()
        # defaults recorded (D5)
        params = yaml.safe_load((rundir / "config" / "params.yaml").read_text())
        assert params["path"]["database"]["checkv"] == str(
            patched_defaults / "databases" / "checkv"
        )
        profile = yaml.safe_load((rundir / "config" / "config.yaml").read_text())
        assert profile["conda-prefix"] == str(patched_defaults / "envs")
        # Environment storage is created eagerly; database storage is managed later.
        assert not (patched_defaults / "databases").exists()
        assert (patched_defaults / "envs").is_dir()
        assert params["path"]["output"] == str(rundir / "results" / "output")
        # run_id
        assert str(UUID(params["run_id"])) == params["run_id"]
        assert UUID(params["run_id"]).version == 4
        # assembly rules
        assert params["keep_assembly"] is True
        assert params["db_root"] == str(patched_defaults / "databases")
        assert "databases" not in params
        assert "RefSeq" not in params["path"]["database"]

    def test_hints_printed(self, tmp_path, patched_defaults):
        result = CliRunner().invoke(cli, ["prep", str(tmp_path / "run"), "--yes"])
        assert "virmake envs" in result.output
        assert "virmake db" in result.output
        assert "virmake run" in result.output

    def test_new_runs_receive_distinct_run_ids(self, tmp_path, patched_defaults):
        run_ids = []
        runner = CliRunner()

        for name in ("run_a", "run_b"):
            rundir = tmp_path / name
            result = runner.invoke(cli, ["prep", str(rundir), "--yes"])
            assert result.exit_code == 0, result.output
            params = yaml.safe_load((rundir / "config" / "params.yaml").read_text())
            run_ids.append(params["run_id"])

        assert run_ids[0] != run_ids[1]


class TestPrepForce:
    def test_refuses_existing_nonempty(self, tmp_path, patched_defaults):
        rundir = tmp_path / "run"
        rundir.mkdir()
        (rundir / "config").mkdir()
        result = CliRunner().invoke(cli, ["prep", str(rundir), "--yes"])
        assert result.exit_code != 0
        assert "already exists" in result.output

    def test_force_regenerates_and_never_touches_results(
        self, tmp_path, patched_defaults
    ):
        rundir = tmp_path / "run"
        runner = CliRunner()
        prepared = runner.invoke(cli, ["prep", str(rundir), "--yes"])
        assert prepared.exit_code == 0, prepared.output

        # User edits a parameter and produces a result file.
        params_path = rundir / "config" / "params.yaml"
        params = yaml.safe_load(params_path.read_text())
        original_run_id = params["run_id"]
        params["threads"] = 99
        params_path.write_text(yaml.safe_dump(params))

        marker = rundir / "results" / "output" / "precious.txt"
        marker.write_text("do not delete")

        result = runner.invoke(cli, ["prep", str(rundir), "--yes", "--force"])
        assert result.exit_code == 0, result.output

        regenerated = yaml.safe_load(params_path.read_text())
        assert regenerated["threads"] == 24
        assert regenerated["run_id"] == original_run_id
        assert marker.read_text() == "do not delete"


class TestPrepResourceDirs:
    def test_explicit_dirs_no_interaction(self, tmp_path, patched_defaults, reads_dir):
        db, envs = tmp_path / "db", tmp_path / "envs"
        result = CliRunner().invoke(
            cli,
            [
                "prep",
                str(tmp_path / "run"),
                "--reads",
                str(reads_dir),
                "--db-dir",
                str(db),
                "--envs-dir",
                str(envs),
            ],
        )
        assert result.exit_code == 0, result.output
        params = yaml.safe_load(
            (tmp_path / "run" / "config" / "params.yaml").read_text()
        )
        assert params["path"]["database"]["checkv"] == str(db / "checkv")

    def test_interactive_confirm_defaults(self, tmp_path, patched_defaults):
        result = CliRunner().invoke(
            cli, ["prep", str(tmp_path / "run")], input="y\ny\n"
        )
        assert result.exit_code == 0, result.output
        params = yaml.safe_load(
            (tmp_path / "run" / "config" / "params.yaml").read_text()
        )
        assert params["path"]["database"]["checkv"].startswith(
            str(patched_defaults / "databases")
        )

    def test_interactive_decline_prompts_for_paths(self, tmp_path, patched_defaults):
        db, envs = tmp_path / "db", tmp_path / "envs"
        result = CliRunner().invoke(
            cli,
            ["prep", str(tmp_path / "run")],
            input=f"n\n{db}\nn\n{envs}\n",
        )
        assert result.exit_code == 0, result.output
        assert not db.exists()
        assert envs.is_dir()

        params = yaml.safe_load(
            (tmp_path / "run" / "config" / "params.yaml").read_text()
        )
        assert params["db_root"] == str(db)
        profile = yaml.safe_load(
            (tmp_path / "run" / "config" / "config.yaml").read_text()
        )
        assert profile["conda-prefix"] == str(envs)


class TestPrepInputs:
    def test_reads_and_contigs_populate_samples(
        self, tmp_path, patched_defaults, reads_dir, contigs_dir
    ):
        result = CliRunner().invoke(
            cli,
            [
                "prep",
                str(tmp_path / "run"),
                "--reads",
                str(reads_dir),
                "--contigs",
                str(contigs_dir),
                "--db-dir",
                str(tmp_path / "db"),
                "--envs-dir",
                str(tmp_path / "envs"),
            ],
        )
        assert result.exit_code == 0, result.output
        table = pd.read_csv(tmp_path / "run" / "samples.tsv", sep="\t")
        assert table["sample_id"].tolist() == ["A"]
        assert Path(table["r1"].iloc[0]).name == "A_1.fastq"
        assert Path(table["r2"].iloc[0]).name == "A_2.fastq"
        assert table["read_stage"].tolist() == ["raw"]
        assert table["read_type"].tolist() == ["short"]
        assert table["read_layout"].tolist() == ["paired"]
        assert Path(table["contigs"].iloc[0]).name == "A.fasta"

    def test_missing_reads_dir_rejected(self, tmp_path, patched_defaults):
        result = CliRunner().invoke(
            cli,
            [
                "prep",
                str(tmp_path / "run"),
                "--reads",
                str(tmp_path / "nope"),
                "--db-dir",
                str(tmp_path / "db"),
                "--envs-dir",
                str(tmp_path / "envs"),
            ],
        )
        assert result.exit_code != 0

    def test_empty_table_warns(self, tmp_path, patched_defaults):
        result = CliRunner().invoke(
            cli,
            [
                "prep",
                str(tmp_path / "run"),
                "--db-dir",
                str(tmp_path / "db"),
                "--envs-dir",
                str(tmp_path / "envs"),
            ],
        )
        assert result.exit_code == 0
        assert "header-only" in result.output

    def test_plain_fastq_reads_do_not_warn(self, tmp_path, patched_defaults):
        plain = tmp_path / "plain"
        plain.mkdir()
        (plain / "A_1.fastq").write_text("")
        (plain / "A_2.fastq").write_text("")
        result = CliRunner().invoke(
            cli,
            [
                "prep",
                str(tmp_path / "run"),
                "--reads",
                str(plain),
                "--db-dir",
                str(tmp_path / "db"),
                "--envs-dir",
                str(tmp_path / "envs"),
            ],
        )
        assert result.exit_code == 0, result.output
        assert "not gzipped" not in result.output
        assert "requires gzipped" not in result.output

    def test_gzipped_reads_do_not_warn(self, tmp_path, patched_defaults, reads_dir):
        # fixture writes plain .fastq; gz variant here
        gz = tmp_path / "gz"
        gz.mkdir()
        (gz / "A_1.fastq.gz").write_text("")
        (gz / "A_2.fastq.gz").write_text("")
        result = CliRunner().invoke(
            cli,
            [
                "prep",
                str(tmp_path / "run"),
                "--reads",
                str(gz),
                "--db-dir",
                str(tmp_path / "db"),
                "--envs-dir",
                str(tmp_path / "envs"),
            ],
        )
        assert result.exit_code == 0
        assert "not gzipped" not in result.output


class TestPrepTestData:
    @pytest.fixture
    def fake_download(self, monkeypatch):
        def _fake(destination):
            destination = destination  # Path from cli
            destination.mkdir(parents=True, exist_ok=True)
            for frac in ("1", "2"):
                (destination / f"synthetic_{frac}.fastq.gz").write_text("")
            return []

        monkeypatch.setattr("virmake.cli.download_test_data", _fake)
        return _fake

    def test_test_data_populates_qc_reads(
        self, tmp_path, patched_defaults, fake_download
    ):
        rundir = tmp_path / "run"
        result = CliRunner().invoke(cli, ["prep", str(rundir), "--test-data", "--yes"])
        assert result.exit_code == 0, result.output
        assert (rundir / "test_data").is_dir()
        # qc reads recorded; header check via pandas
        table = pd.read_csv(rundir / "samples.tsv", sep="\t")
        assert table["sample_id"].tolist() == ["synthetic"]
        assert table["r1"].iloc[0].endswith("synthetic_1.fastq.gz")
        assert table["read_stage"].tolist() == ["qc"]
        assert table["read_type"].tolist() == ["short"]
        assert table["read_layout"].tolist() == ["paired"]

    def test_test_data_conflicts_with_reads(
        self, tmp_path, patched_defaults, reads_dir, fake_download
    ):
        result = CliRunner().invoke(
            cli,
            ["prep", str(tmp_path / "run"), "--test-data", "--reads", str(reads_dir)],
        )
        assert result.exit_code != 0
        assert "cannot be combined" in result.output

    def test_test_data_paths_absolute(
        self, tmp_path, patched_defaults, monkeypatch, fake_download
    ):
        monkeypatch.chdir(tmp_path)
        result = CliRunner().invoke(cli, ["prep", "run", "--test-data", "--yes"])
        assert result.exit_code == 0, result.output
        table = pd.read_csv(tmp_path / "run" / "samples.tsv", sep="\t")
        assert table["r1"].iloc[0] == str(
            tmp_path / "run" / "test_data" / "synthetic_1.fastq.gz"
        )


class TestPrepAbsolutePathContract:
    """Regression (smoke finding): all recorded paths are absolute.

    Snakemake resolves samples.tsv paths against the run directory
    (--directory), so a relative r1 of ".smoke/test_data/x.fastq.gz"
    is sought at <RUNDIR>/.smoke/test_data/... and misses.
    """

    def test_relative_cli_args_recorded_absolute(
        self, tmp_path, patched_defaults, monkeypatch
    ):
        monkeypatch.chdir(tmp_path)
        reads = tmp_path / "reads"
        reads.mkdir()
        for frac in ("1", "2"):
            (reads / f"A_{frac}.fastq.gz").write_text("")
        result = CliRunner().invoke(
            cli,
            ["prep", "run", "--reads", "reads", "--db-dir", "db", "--envs-dir", "envs"],
        )
        assert result.exit_code == 0, result.output
        table = pd.read_csv(tmp_path / "run" / "samples.tsv", sep="\t")
        assert table["r1"].iloc[0] == str(reads / "A_1.fastq.gz")
        params = yaml.safe_load(
            (tmp_path / "run" / "config" / "params.yaml").read_text()
        )
        assert params["path"]["input_reads"] == str(reads)


class TestPrepDeclarationValidation:
    def test_raw_and_qc_overlap_rejected(self, tmp_path, patched_defaults):
        reads = tmp_path / "reads"
        qc = tmp_path / "qc"
        reads.mkdir()
        qc.mkdir()
        for name in ("A_1.fastq", "A_2.fastq"):
            (reads / name).write_text("")
        for name in ("A_R1.fastq.gz", "A_R2.fastq.gz"):
            (qc / name).write_text("")

        run = tmp_path / "run"
        result = CliRunner().invoke(
            cli,
            [
                "prep",
                str(run),
                "--reads",
                str(reads),
                "--qc-reads",
                str(qc),
                "--yes",
            ],
        )

        assert result.exit_code != 0
        assert "both raw and QC reads" in result.output
        assert not (run / "samples.tsv").exists()
        assert not (run / "config/params.yaml").exists()

    def test_invalid_discovered_id_rejected(self, tmp_path, patched_defaults):
        contigs = tmp_path / "contigs"
        contigs.mkdir()
        (contigs / "bad name.fasta").write_text("")

        result = CliRunner().invoke(
            cli,
            [
                "prep",
                str(tmp_path / "run"),
                "--contigs",
                str(contigs),
                "--yes",
            ],
        )

        assert result.exit_code != 0
        assert "sample_id must match" in result.output

    def test_failed_force_preserves_existing_declarations_and_config(
        self, tmp_path, patched_defaults
    ):
        run = tmp_path / "run"
        prepared = CliRunner().invoke(cli, ["prep", str(run), "--yes"])
        assert prepared.exit_code == 0, prepared.output

        files = [
            run / "samples.tsv",
            run / "config/params.yaml",
            run / "config/config.yaml",
            run / "config/slurm/config.yaml",
        ]
        originals = {path: path.read_bytes() for path in files}

        reads = tmp_path / "reads"
        reads.mkdir()
        (reads / "A_1.fastq").write_text("")

        result = CliRunner().invoke(
            cli,
            [
                "prep",
                str(run),
                "--reads",
                str(reads),
                "--force",
                "--yes",
            ],
        )

        assert result.exit_code != 0
        assert "Missing mate 2" in result.output
        for path, original in originals.items():
            assert path.read_bytes() == original

    def test_disjoint_raw_and_qc_samples_allowed(self, tmp_path, patched_defaults):
        reads = tmp_path / "reads"
        qc = tmp_path / "qc"
        reads.mkdir()
        qc.mkdir()
        for name in ("A_1.fastq", "A_2.fastq"):
            (reads / name).write_text("")
        for name in ("B_R1.fastq.gz", "B_R2.fastq.gz"):
            (qc / name).write_text("")

        run = tmp_path / "run"
        result = CliRunner().invoke(
            cli,
            [
                "prep",
                str(run),
                "--reads",
                str(reads),
                "--qc-reads",
                str(qc),
                "--yes",
            ],
        )

        assert result.exit_code == 0, result.output
        table = pd.read_csv(run / "samples.tsv", sep="\t")
        assert set(table["sample_id"]) == {"A", "B"}
        assert table.set_index("sample_id")["read_stage"].to_dict() == {
            "A": "raw",
            "B": "qc",
        }
