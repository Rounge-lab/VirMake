"""Core mapping provenance validation without scientific tools."""

import copy
import json

import pytest

from virmake.workflow.scripts import mapping_provenance as provenance
from virmake.workflow.scripts.cohort_state import write_cohort_state


def _write(path, document):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(document), encoding="utf-8")
    return path


def _tool(name, version):
    return {
        "name": name,
        "version": version,
        "version_output": f"{name} {version}",
    }


def _builder_inputs(tmp_path, *, extension=".bt2"):
    output = tmp_path / "output"
    sample_ids = ["B", "A"]

    genomes = tmp_path / "reference.fasta"
    genomes.write_text(
        ">vOTU2\nACGT\n>vOTU1\nTGCA\n",
        encoding="utf-8",
    )
    cohort_path = tmp_path / "cohort_state.json"
    write_cohort_state(genomes, cohort_path)

    for relative in provenance.mapping_artifact_paths(sample_ids):
        if relative == provenance.PROVENANCE_PATH:
            continue
        path = output / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"synthetic retained artifact\n")

    evidence = output / "mapping/work/evidence"
    records = {}

    for key, name in (
        ("bowtie2_records", "bowtie2"),
        ("mapping_samtools_records", "samtools"),
        ("flagstat_records", "samtools"),
        ("pileup_records", "bbtools"),
    ):
        records[key] = {
            sample_id: _write(
                evidence / key / f"{sample_id}.json",
                _tool(name, version),
            )
            for sample_id, version in zip(sample_ids, ["1.2.3", "2.3.4"], strict=True)
        }

    index = output / "mapping/index"
    index.mkdir(parents=True)
    files = []

    for part in ("1", "2", "3", "4", "rev.1", "rev.2"):
        path = index / f"mapping_index.{part}{extension}"
        path.write_bytes(b"synthetic index bytes\n")
        files.append(
            {
                "path": path.name,
                "size_bytes": path.stat().st_size,
            }
        )

    index_inventory = _write(
        index / "inventory.json",
        {
            "schema_version": "1.0",
            "index_prefix": "mapping_index",
            "index_extension": extension,
            "files": files,
        },
    )
    index_execution = _write(
        index / "execution.json",
        {
            "schema_version": "1.0",
            "producer": {"name": "virmake", "version": "1.2.3"},
            "inputs": {"genomes": str(genomes)},
            "parameters": {"threads": 4},
            "execution": {
                "status": "completed",
                "command": [
                    "bowtie2-build",
                    "--threads",
                    "4",
                    str(genomes),
                    "scratch/native/mapping_index",
                ],
                "returncode": 0,
                "tool": _tool("bowtie2-build", "2.5.1"),
            },
        },
    )

    return {
        "sample_ids": sample_ids,
        "producer_version": " 1.2.3 ",
        "output_dir": output,
        **records,
        "index_execution": index_execution,
        "index_inventory": index_inventory,
        "coverage_record": _write(
            evidence / "combine_coverage.json",
            _coverage_document(),
        ),
        "upstream_manifests": {
            name: _write(tmp_path / f"{name}_manifest.json", {})
            for name in ("identification", "taxonomy")
        },
        "cohort_state": cohort_path,
    }


def _coverage_document():
    return {
        "schema_version": "1.0",
        "status": "completed",
        "tools": {
            "R": {
                "name": "R",
                "version": "4.3.3",
                "version_output": "R version 4.3.3",
            },
            "packages": {
                name: "1.0.0"
                for name in (
                    "dplyr",
                    "readr",
                    "tidyr",
                    "tibble",
                    "jsonlite",
                )
            },
        },
        "inputs": {
            "sample_ids": ["B", "A"],
            "covstats": ["B.stats.tsv", "A.stats.tsv"],
            "binned_coverage": ["B.bins.tsv", "A.bins.tsv"],
        },
        "parameters": {"min_coverage": 75},
        "calculation": {
            "breadth_filter": "Covered_percent >= min_coverage",
            "mapped_reads": "Plus_reads + Minus_reads after breadth filtering",
            "binned_statistic": "median(Cov) per sample_id/vOTU",
            "denominator": (
                "sum_of_breadth_filtered_median_binned_coverage_over_votu_reference"
            ),
            "denominator_na_rm": False,
            "rounding_digits": 5,
            "missing_bins": "preserved as unavailable by left join",
            "zero_denominator": "unavailable; not replaced with zero",
        },
    }


def _empty_builder_inputs(tmp_path):
    kwargs = _builder_inputs(tmp_path)

    # Replace the selected reference and regenerate its scheduling record.
    genomes = tmp_path / "reference.fasta"
    genomes.write_bytes(b"")
    write_cohort_state(genomes, kwargs["cohort_state"])

    for key in (
        "bowtie2_records",
        "mapping_samtools_records",
        "flagstat_records",
        "pileup_records",
    ):
        kwargs[key] = {}

    kwargs["index_execution"] = None
    kwargs["index_inventory"] = None

    coverage = _coverage_document()
    coverage["status"] = "skipped_empty"
    coverage["reason"] = "empty_votu_reference"
    coverage["inputs"] = {
        "sample_ids": kwargs["sample_ids"],
        "covstats": [],
        "binned_coverage": [],
        "cohort_state": str(kwargs["cohort_state"]),
        "genome_count": 0,
    }
    _write(kwargs["coverage_record"], coverage)

    # Remove historical mapping outputs to prove the empty branch does not
    # require flagstat, pileup, or an index.
    completed_paths = provenance.mapping_artifact_paths(kwargs["sample_ids"])
    empty_paths = provenance.mapping_artifact_paths(
        kwargs["sample_ids"],
        empty_reference=True,
    )

    for relative in set(completed_paths) - set(empty_paths):
        (kwargs["output_dir"] / relative).unlink()

    # Publish realistic header-only empty-contract tables.
    for relative in empty_paths:
        if relative == provenance.PROVENANCE_PATH:
            continue

        path = kwargs["output_dir"] / relative
        if relative == "mapping/covstats.tsv":
            text = "sample_id\tvOTU\n"
        elif relative in {
            "mapping/mapped_reads_table.tsv",
            "mapping/rel_abundance_table.tsv",
        }:
            text = "vOTU\tB\tA\n"
        else:
            # The provenance builder checks existence, not table content.
            text = "taxonomy\tabundance\n"

        path.write_text(text, encoding="utf-8")

    return kwargs


def test_coverage_evidence_is_preserved(tmp_path):
    document = _coverage_document()
    path = _write(tmp_path / "coverage.json", document)

    assert provenance.validate_coverage(path, ["B", "A"]) == document


def test_coverage_sample_order_mismatch_is_rejected(tmp_path):
    path = _write(tmp_path / "coverage.json", _coverage_document())

    with pytest.raises(ValueError, match="sample order mismatch"):
        provenance.validate_coverage(path, ["A", "B"])


@pytest.mark.parametrize(
    ("section", "key", "value", "message"),
    [
        (None, "schema_version", "2.0", "unsupported coverage evidence schema"),
        (None, "status", "failed", "must be completed"),
        ("inputs", "covstats", ["B.stats.tsv"], "input inventory"),
        ("inputs", "binned_coverage", "bins.tsv", "input inventory"),
        ("parameters", "min_coverage", True, "breadth threshold"),
        ("parameters", "min_coverage", -1, "breadth threshold"),
        ("parameters", "min_coverage", 101, "breadth threshold"),
        ("parameters", "min_coverage", float("inf"), "breadth threshold"),
        ("parameters", "min_coverage", float("nan"), "breadth threshold"),
        ("calculation", "rounding_digits", 4, "calculation policy"),
        ("calculation", "denominator_na_rm", True, "calculation policy"),
        ("calculation", "denominator_na_rm", 0, "calculation policy"),
        ("calculation", "rounding_digits", 5.0, "calculation policy"),
    ],
)
def test_invalid_coverage_evidence_is_rejected(tmp_path, section, key, value, message):
    document = copy.deepcopy(_coverage_document())
    target = document if section is None else document[section]
    target[key] = value
    path = _write(tmp_path / "coverage.json", document)

    with pytest.raises(ValueError, match=message):
        provenance.validate_coverage(path, ["B", "A"])


def test_missing_package_version_is_rejected(tmp_path):
    document = _coverage_document()
    del document["tools"]["packages"]["readr"]
    path = _write(tmp_path / "coverage.json", document)

    with pytest.raises(ValueError, match="missing coverage package versions"):
        provenance.validate_coverage(path, ["B", "A"])


def test_wrong_r_identity_is_rejected(tmp_path):
    document = _coverage_document()
    document["tools"]["R"]["name"] = "other"
    path = _write(tmp_path / "coverage.json", document)

    with pytest.raises(ValueError, match="unexpected tool name"):
        provenance.validate_coverage(path, ["B", "A"])


@pytest.mark.parametrize(
    "records",
    [
        {"B": "B.json"},
        {"B": "B.json", "A": "A.json", "extra": "extra.json"},
    ],
)
def test_record_membership_mismatch_is_rejected(records):
    with pytest.raises(ValueError, match="record sample mismatch"):
        provenance.require_record_samples(records, ["B", "A"], "mapping")


def test_failed_build_preserves_existing_provenance(tmp_path, monkeypatch):
    destination = tmp_path / "mapping/provenance.json"
    destination.parent.mkdir()
    original = b"previous provenance\n"
    destination.write_bytes(original)

    def failed_build(**kwargs):
        raise ValueError("invalid producer evidence")

    monkeypatch.setattr(
        provenance,
        "build_mapping_provenance",
        failed_build,
    )

    with pytest.raises(ValueError, match="invalid producer evidence"):
        provenance.write_mapping_provenance(destination)

    assert destination.read_bytes() == original


def test_writer_persists_completed_document(tmp_path, monkeypatch):
    destination = tmp_path / "mapping/provenance.json"
    document = {"schema_version": "1.0", "summary": {"sample_count": 2}}

    monkeypatch.setattr(
        provenance,
        "build_mapping_provenance",
        lambda **kwargs: document,
    )

    provenance.write_mapping_provenance(destination)

    assert json.loads(destination.read_text(encoding="utf-8")) == document
    assert list(destination.parent.glob(f".{destination.name}.*")) == []


@pytest.mark.parametrize("extension", [".bt2", ".bt2l"])
def test_full_builder_preserves_order_evidence_and_inventory(tmp_path, extension):
    kwargs = _builder_inputs(tmp_path, extension=extension)

    document = provenance.build_mapping_provenance(**kwargs)

    assert document["producer"] == {
        "name": "virmake",
        "version": "1.2.3",
    }
    assert document["inputs"]["sample_ids"] == ["B", "A"]
    assert [sample["sample_id"] for sample in document["samples"]] == ["B", "A"]
    assert [
        sample["read_mapping"]["bowtie2"]["tool"]["version"]
        for sample in document["samples"]
    ] == ["1.2.3", "2.3.4"]

    assert document["summary"] == {
        "sample_count": 2,
        "index_extension": extension,
        "index_file_count": 6,
        "coverage_status": "completed",
    }
    assert document["coverage_combination"]["evidence"] == (_coverage_document())
    assert document["inputs"]["upstream_manifests"] == {
        name: str(path) for name, path in kwargs["upstream_manifests"].items()
    }
    assert [artifact["path"] for artifact in document["artifacts"]] == (
        provenance.mapping_artifact_paths(["B", "A"])
    )
    assert document["scope"]["optional_instrain_included"] is False

    # Building provenance must not require or create its own output.
    destination = kwargs["output_dir"] / provenance.PROVENANCE_PATH
    assert not destination.exists()


def test_full_builder_rejects_missing_retained_artifact(tmp_path):
    kwargs = _builder_inputs(tmp_path)
    missing = kwargs["output_dir"] / "mapping/covstats.tsv"
    missing.unlink()

    with pytest.raises(ValueError, match="missing retained mapping artifact"):
        provenance.build_mapping_provenance(**kwargs)


@pytest.mark.parametrize(
    "key",
    [
        "bowtie2_records",
        "mapping_samtools_records",
        "flagstat_records",
        "pileup_records",
    ],
)
@pytest.mark.parametrize("change", ["missing", "extra"])
def test_full_builder_rejects_record_membership(tmp_path, key, change):
    kwargs = _builder_inputs(tmp_path)

    if change == "missing":
        del kwargs[key]["A"]
    else:
        kwargs[key]["extra"] = kwargs[key]["B"]

    with pytest.raises(ValueError, match="record sample mismatch"):
        provenance.build_mapping_provenance(**kwargs)


def test_full_builder_rejects_wrong_tool(tmp_path):
    kwargs = _builder_inputs(tmp_path)
    _write(kwargs["pileup_records"]["B"], _tool("other", "39.01"))

    with pytest.raises(ValueError, match="unexpected tool name"):
        provenance.build_mapping_provenance(**kwargs)


def test_full_builder_rejects_changed_index_size(tmp_path):
    kwargs = _builder_inputs(tmp_path)
    path = kwargs["index_inventory"].parent / "mapping_index.1.bt2"
    path.write_bytes(b"changed\n")

    with pytest.raises(ValueError, match="index artifact size mismatch"):
        provenance.build_mapping_provenance(**kwargs)


def test_full_builder_rejects_missing_index_file(tmp_path):
    kwargs = _builder_inputs(tmp_path)
    path = kwargs["index_inventory"].parent / "mapping_index.rev.2.bt2"
    path.unlink()

    with pytest.raises(ValueError, match="missing regular index artifact"):
        provenance.build_mapping_provenance(**kwargs)


def test_full_builder_rejects_coverage_order_mismatch(tmp_path):
    kwargs = _builder_inputs(tmp_path)
    document = _coverage_document()
    document["inputs"]["sample_ids"] = ["A", "B"]
    _write(kwargs["coverage_record"], document)

    with pytest.raises(ValueError, match="sample order mismatch"):
        provenance.build_mapping_provenance(**kwargs)


def test_full_builder_requires_both_upstream_manifests(tmp_path):
    kwargs = _builder_inputs(tmp_path)
    del kwargs["upstream_manifests"]["taxonomy"]

    with pytest.raises(ValueError, match="upstream manifest set mismatch"):
        provenance.build_mapping_provenance(**kwargs)


def test_full_writer_persists_document(tmp_path):
    kwargs = _builder_inputs(tmp_path)
    destination = kwargs["output_dir"] / provenance.PROVENANCE_PATH
    expected = provenance.build_mapping_provenance(**kwargs)

    provenance.write_mapping_provenance(destination, **kwargs)

    assert json.loads(destination.read_text(encoding="utf-8")) == expected
    assert list(destination.parent.glob(f".{destination.name}.*")) == []


def test_invalid_evidence_preserves_existing_document(tmp_path):
    kwargs = _builder_inputs(tmp_path)
    destination = kwargs["output_dir"] / provenance.PROVENANCE_PATH
    original = b"previous provenance\n"
    destination.write_bytes(original)

    document = _coverage_document()
    document["calculation"]["rounding_digits"] = 4
    _write(kwargs["coverage_record"], document)

    with pytest.raises(ValueError, match="calculation policy"):
        provenance.write_mapping_provenance(destination, **kwargs)

    assert destination.read_bytes() == original


def test_empty_builder_preserves_skip_evidence_and_inventory(tmp_path):
    kwargs = _empty_builder_inputs(tmp_path)

    document = provenance.build_mapping_provenance(**kwargs)

    assert document["producer"] == {
        "name": "virmake",
        "version": "1.2.3",
    }
    assert document["inputs"]["sample_ids"] == ["B", "A"]
    assert document["inputs"]["cohort_state"]["record"] == str(kwargs["cohort_state"])
    assert document["inputs"]["cohort_state"]["assessment"]["state"] == "empty"

    assert [sample["sample_id"] for sample in document["samples"]] == [
        "B",
        "A",
    ]
    for sample in document["samples"]:
        for operation in ("read_mapping", "flagstat", "pileup"):
            assert sample[operation]["status"] == "skipped_empty"

    assert document["index"]["execution"] == {
        "status": "skipped_empty",
        "reason": "empty_votu_reference",
    }
    assert document["index"]["inventory"] == {
        "index_extension": None,
        "files": [],
    }
    assert document["summary"] == {
        "sample_count": 2,
        "genome_count": 0,
        "index_extension": None,
        "index_file_count": 0,
        "coverage_status": "skipped_empty",
    }

    expected_paths = provenance.mapping_artifact_paths(
        ["B", "A"],
        empty_reference=True,
    )
    assert [artifact["path"] for artifact in document["artifacts"]] == expected_paths
    assert not any(
        path.startswith(("mapping/flagstat/", "mapping/pileup/"))
        for path in expected_paths
    )

    coverage = json.loads(kwargs["coverage_record"].read_text(encoding="utf-8"))
    assert document["coverage_combination"]["evidence"] == coverage
    assert document["scope"]["optional_instrain_included"] is False

    assert not (kwargs["output_dir"] / provenance.PROVENANCE_PATH).exists()


@pytest.mark.parametrize(
    "relative",
    [
        "mapping/covstats.tsv",
        "mapping/mapped_reads_table.tsv",
        "mapping/rel_abundance_table.tsv",
        "mapping/abundance/B.taxonomy.tsv",
    ],
)
def test_empty_builder_rejects_missing_retained_artifact(tmp_path, relative):
    kwargs = _empty_builder_inputs(tmp_path)
    (kwargs["output_dir"] / relative).unlink()

    with pytest.raises(
        ValueError,
        match="missing retained mapping artifact",
    ):
        provenance.build_mapping_provenance(**kwargs)


@pytest.mark.parametrize(
    "key",
    [
        "bowtie2_records",
        "mapping_samtools_records",
        "flagstat_records",
        "pileup_records",
    ],
)
def test_empty_builder_rejects_tool_execution_records(tmp_path, key):
    kwargs = _empty_builder_inputs(tmp_path)
    kwargs[key] = {"B": tmp_path / "unexpected_execution.json"}

    with pytest.raises(
        ValueError,
        match="tool execution records supplied for empty reference",
    ):
        provenance.build_mapping_provenance(**kwargs)


@pytest.mark.parametrize("key", ["index_execution", "index_inventory"])
def test_empty_builder_rejects_index_records(tmp_path, key):
    kwargs = _empty_builder_inputs(tmp_path)
    kwargs[key] = tmp_path / "unexpected_index.json"

    with pytest.raises(
        ValueError,
        match="index records supplied for empty reference",
    ):
        provenance.build_mapping_provenance(**kwargs)


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("sample_ids", ["A", "B"]),
        ("covstats", ["unexpected.stats.tsv"]),
        ("binned_coverage", ["unexpected.bins.tsv"]),
        ("genome_count", 1),
        ("cohort_state", "another_cohort.json"),
    ],
)
def test_empty_builder_rejects_coverage_input_mismatch(tmp_path, key, value):
    kwargs = _empty_builder_inputs(tmp_path)
    coverage = json.loads(kwargs["coverage_record"].read_text(encoding="utf-8"))
    coverage["inputs"][key] = value
    _write(kwargs["coverage_record"], coverage)

    with pytest.raises(
        ValueError,
        match="empty coverage input evidence mismatch",
    ):
        provenance.build_mapping_provenance(**kwargs)


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("schema_version", "2.0"),
        ("status", "completed"),
        ("reason", "another_reason"),
    ],
)
def test_empty_builder_requires_explicit_skip_evidence(tmp_path, key, value):
    kwargs = _empty_builder_inputs(tmp_path)
    coverage = json.loads(kwargs["coverage_record"].read_text(encoding="utf-8"))
    coverage[key] = value
    _write(kwargs["coverage_record"], coverage)

    with pytest.raises(
        ValueError,
        match="expected explicit empty-reference coverage evidence",
    ):
        provenance.build_mapping_provenance(**kwargs)


def test_invalid_empty_evidence_preserves_existing_provenance(tmp_path):
    kwargs = _empty_builder_inputs(tmp_path)
    destination = kwargs["output_dir"] / provenance.PROVENANCE_PATH
    original = b"previous provenance\n"
    destination.write_bytes(original)

    coverage = json.loads(kwargs["coverage_record"].read_text(encoding="utf-8"))
    coverage["inputs"]["sample_ids"] = ["A", "B"]
    _write(kwargs["coverage_record"], coverage)

    with pytest.raises(
        ValueError,
        match="empty coverage input evidence mismatch",
    ):
        provenance.write_mapping_provenance(destination, **kwargs)

    assert destination.read_bytes() == original
