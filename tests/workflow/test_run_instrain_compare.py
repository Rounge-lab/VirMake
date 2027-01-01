"""inStrain comparison execution and empty-selection publication.

No scientific tools are executed.
"""

import gzip
import importlib.util
import json
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

from virmake import paths
from virmake.workflow.scripts.cohort_state import write_cohort_state
from virmake.workflow.scripts.get_sample_stats import process_abundance_data


@pytest.fixture
def runner(monkeypatch):
    # The CLI script uses sibling imports rather than package imports.
    scripts = paths.scripts_dir()
    monkeypatch.syspath_prepend(str(scripts))

    spec = importlib.util.spec_from_file_location(
        "_test_run_instrain_compare",
        scripts / "run_instrain_compare.py",
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _args(tmp_path, *, empty_reference=True, profiles=()):
    genomes = tmp_path / "reference.fasta"
    genomes.write_text(
        "" if empty_reference else ">vOTU1\nACGT\n",
        encoding="utf-8",
    )

    cohort = tmp_path / "cohort_state.json"
    write_cohort_state(genomes, cohort)

    selection = tmp_path / "combine_coverage.json"
    selection.write_text(
        json.dumps(
            {
                "schema_version": "1.0",
                "status": ("skipped_empty" if empty_reference else "completed"),
                "reason": ("empty_votu_reference" if empty_reference else None),
                "inputs": {
                    "sample_ids": ["B", "A"],
                    "cohort_state": str(cohort),
                    "genome_count": 0 if empty_reference else 1,
                },
            }
        ),
        encoding="utf-8",
    )

    return SimpleNamespace(
        workdir=tmp_path / "mapping/work/instrain_compare/cohort",
        destination=tmp_path / "mapping/instrain/comparison",
        profile=list(profiles),
        selection_record=selection,
        cohort_state=cohort,
        threads=2,
    )


def _seed_previous(args):
    args.destination.mkdir(parents=True)
    (args.destination / "execution.json").write_text(
        '{"execution": {"status": "completed"}}\n',
        encoding="utf-8",
    )
    table = args.destination / "output/obsolete.tsv"
    table.parent.mkdir()
    table.write_bytes(b"historical comparison\n")
    return table


def _evidence(args):
    return json.loads((args.destination / "execution.json").read_text(encoding="utf-8"))


def _forbid_execution(monkeypatch, runner):
    def unexpected(*arguments, **kwargs):
        pytest.fail("inStrain must not execute for an empty selection")

    monkeypatch.setattr(runner.subprocess, "run", unexpected)


@pytest.mark.parametrize("empty_reference", [True, False])
def test_no_profiles_publishes_skip(tmp_path, monkeypatch, runner, empty_reference):
    # A nonempty reference can also have no samples with positive abundance.
    args = _args(tmp_path, empty_reference=empty_reference)
    _forbid_execution(monkeypatch, runner)

    runner.run(args)

    document = _evidence(args)
    assert document["operation"] == "instrain_compare"
    assert document["execution"] == {
        "status": "skipped_empty",
        "reason": "no_profiles_selected",
        "command": None,
        "returncode": None,
    }
    assert document["inputs"]["profiles"] == []
    assert document["inputs"]["selection_record"] == str(
        args.selection_record.absolute()
    )
    assert document["inputs"]["cohort_state"] == str(args.cohort_state.absolute())
    assert document["artifacts"] == []
    assert document["selection_policy"] == "n_present > 0"
    assert not (args.destination / runner.TABLE).exists()
    assert not args.workdir.exists()


def test_empty_selection_replaces_old_collection(tmp_path, monkeypatch, runner):
    args = _args(tmp_path)
    obsolete = _seed_previous(args)
    _forbid_execution(monkeypatch, runner)

    runner.run(args)

    assert not obsolete.exists()
    assert _evidence(args)["execution"]["status"] == "skipped_empty"
    assert not (args.destination / "output").exists()
    assert not args.workdir.exists()


def test_completed_comparison_preserves_profile_order(tmp_path, monkeypatch, runner):
    profiles = [
        tmp_path / "profiles/B",
        tmp_path / "profiles/A",
    ]
    for profile in profiles:
        profile.mkdir(parents=True)

    args = _args(
        tmp_path,
        empty_reference=False,
        profiles=profiles,
    )
    calls = []
    content = b"sample1\tsample2\nB\tA\n"

    def execute(command, **kwargs):
        calls.append(command)
        assert kwargs == {"check": True}
        assert command[:3] == [
            "inStrain",
            "compare",
            "--force_compress",
        ]
        start = command.index("-i") + 1
        end = command.index("-o")
        assert command[start:end] == [str(profile.absolute()) for profile in profiles]

        native = Path(command[end + 1])
        compressed = Path(str(native / runner.TABLE) + ".gz")
        compressed.parent.mkdir(parents=True)
        with gzip.open(compressed, "wb") as handle:
            handle.write(content)

        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(runner.subprocess, "run", execute)

    runner.run(args)

    assert len(calls) == 1
    assert (args.destination / runner.TABLE).read_bytes() == content
    assert not Path(str(args.destination / runner.TABLE) + ".gz").exists()

    document = _evidence(args)
    assert document["execution"]["status"] == "completed"
    assert document["execution"]["returncode"] == 0
    assert document["inputs"]["profiles"] == [
        str(profile.absolute()) for profile in profiles
    ]
    assert document["artifacts"] == [{"path": runner.TABLE}]
    assert not args.workdir.exists()


@pytest.mark.parametrize(
    ("damage", "message"),
    [
        ("status", "coverage evidence disagrees"),
        ("identity", "coverage cohort identity mismatch"),
        ("reason", "invalid empty-reference coverage evidence"),
        ("profiles", "profiles supplied for an empty reference"),
    ],
)
def test_invalid_inputs_preserve_previous_collection(
    tmp_path, monkeypatch, runner, damage, message
):
    args = _args(tmp_path)
    obsolete = _seed_previous(args)
    old_evidence = (args.destination / "execution.json").read_bytes()
    _forbid_execution(monkeypatch, runner)

    selection = json.loads(args.selection_record.read_text())
    if damage == "status":
        selection["status"] = "completed"
    elif damage == "identity":
        selection["inputs"]["cohort_state"] = str(tmp_path / "another_cohort.json")
    elif damage == "reason":
        selection["reason"] = "another_reason"
    else:
        profile = tmp_path / "profiles/B"
        profile.mkdir(parents=True)
        args.profile = [profile]

    args.selection_record.write_text(
        json.dumps(selection),
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match=message):
        runner.run(args)

    assert (args.destination / "execution.json").read_bytes() == (old_evidence)
    assert obsolete.read_bytes() == b"historical comparison\n"
    assert not args.workdir.exists()


def test_publication_failure_invalidates_old_completion_evidence(
    tmp_path, monkeypatch, runner
):
    args = _args(tmp_path)
    obsolete = _seed_previous(args)
    _forbid_execution(monkeypatch, runner)

    def failed_publication(source, destination):
        raise OSError("injected publication failure")

    monkeypatch.setattr(runner, "publish_directory", failed_publication)

    with pytest.raises(OSError, match="injected publication failure"):
        runner.run(args)

    # Historical data can remain, but must not claim current completion.
    assert obsolete.read_bytes() == b"historical comparison\n"
    assert not (args.destination / "execution.json").exists()

    # Failed scratch remains available for diagnosis.
    assert args.workdir.is_dir()
    candidate = args.workdir / "comparison/execution.json"
    assert json.loads(candidate.read_text())["execution"]["status"] == ("skipped_empty")


def test_header_only_abundance_selects_no_samples(tmp_path):
    abundance = tmp_path / "abundance.tsv"
    abundance.write_text("vOTU\tB\tA\n", encoding="utf-8")

    summary = process_abundance_data(abundance)

    assert summary["sample_id"].tolist() == ["B", "A"]
    assert summary["n_present"].tolist() == [0, 0]
    assert summary.loc[summary["n_present"] > 0, "sample_id"].tolist() == []


def test_abundance_presence_counts_positive_values_only(tmp_path):
    abundance = tmp_path / "abundance.tsv"
    abundance.write_text(
        "vOTU\tB\tA\tC\nvOTU1\t0.5\t0\tNA\nvOTU2\t0.5\t0\t0\n",
        encoding="utf-8",
    )

    summary = process_abundance_data(abundance)

    assert summary["sample_id"].tolist() == ["B", "A", "C"]
    assert summary["n_present"].tolist() == [2, 0, 0]
    assert summary.loc[summary["n_present"] > 0, "sample_id"].tolist() == ["B"]


def test_mapping_report_waits_for_comparison_collection(tmp_path):
    namespace = {
        "config": {
            "path": {
                "output": str(tmp_path / "output"),
                "samples": str(tmp_path / "samples.tsv"),
                "temp": str(tmp_path / "temp"),
            },
            "rule_inclusion": {"all": {"instrain": True}},
        }
    }
    report = paths.snakefile().parent / "rules/report.smk"
    helpers = report.read_text(encoding="utf-8").split(
        "\nrule combine_report_manifest:", 1
    )[0]
    exec(compile(helpers, str(report), "exec"), namespace)

    completion = namespace["report_stage_completion"]("mapping")
    assert completion == [
        str(tmp_path / "output/mapping_manifest.json"),
        str(tmp_path / "output/mapping/instrain/comparison"),
    ]
