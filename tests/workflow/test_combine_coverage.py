"""Exercise real R coverage combination and Python publication.

Requires Rscript with dplyr, readr, tidyr, tibble, and jsonlite installed.
No scientific tools are executed.
"""

import csv
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import pytest

from virmake import paths
from virmake.workflow.scripts.cohort_state import write_cohort_state

COVERAGE_HEADER = [
    "#ID",
    "Avg_fold",
    "Length",
    "Ref_GC",
    "Covered_percent",
    "Covered_bases",
    "Plus_reads",
    "Minus_reads",
    "Read_GC",
    "Median_fold",
    "Std_Dev",
]

OUTPUT_NAMES = [
    "covstats.tsv",
    "mapped_reads_table.tsv",
    "rel_abundance_table.tsv",
    "combine_coverage.json",
]

# Allow extra headroom on slower CI machines.
R_TIMEOUT_SECONDS = 120


def _run_rscript(executable, arguments, *, env=None):
    """Run R without startup profiles, with a bounded execution time."""
    command = [executable, "--vanilla", *arguments]
    started = time.perf_counter()

    try:
        return subprocess.run(
            command,
            capture_output=True,
            text=True,
            env=env,
            timeout=R_TIMEOUT_SECONDS,
        )
    except subprocess.TimeoutExpired as error:

        def decode(value):
            if isinstance(value, bytes):
                return value.decode("utf-8", errors="replace")
            return value or ""

        pytest.fail(
            f"Rscript exceeded {R_TIMEOUT_SECONDS}s.\n"
            f"Command: {command!r}\n"
            f"stdout:\n{decode(error.stdout)}\n"
            f"stderr:\n{decode(error.stderr)}",
            pytrace=False,
        )
    finally:
        if os.environ.get("VIRMAKE_TEST_TIMINGS") == "1":
            elapsed = time.perf_counter() - started
            print(
                f"Rscript {arguments!r}: {elapsed:.2f}s",
                file=sys.stderr,
            )


@pytest.fixture(scope="module")
def rscript():
    executable = shutil.which("Rscript")
    if executable is None:
        pytest.fail("Rscript is required for coverage integration tests")

    result = _run_rscript(
        executable,
        [
            "-e",
            """
packages <- c("dplyr", "readr", "tidyr", "tibble", "jsonlite")
installed <- rownames(installed.packages())
missing <- setdiff(packages, installed)

if (length(missing) > 0L) {
  cat(
    "Missing R packages:",
    paste(missing, collapse = ", "),
    "\\n",
    file = stderr()
  )
  quit(status = 1L)
}
""",
        ],
    )

    if result.returncode != 0:
        pytest.fail(
            "R coverage-test dependencies are required:\n"
            + result.stdout
            + result.stderr
        )

    return executable


def _r_string(value):
    # Forward slashes avoid Windows path-escape ambiguity in generated R.
    if isinstance(value, Path):
        value = value.as_posix()
    return json.dumps(str(value), ensure_ascii=True)


def _r_vector(values):
    return "c(" + ", ".join(_r_string(value) for value in values) + ")"


def _coverage(path, rows):
    """Rows contain ID, breadth, plus reads, and minus reads."""
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(COVERAGE_HEADER)
        for identifier, breadth, plus, minus in rows:
            writer.writerow(
                [
                    identifier,
                    1,
                    100,
                    0.5,
                    breadth,
                    breadth,
                    plus,
                    minus,
                    0.5,
                    1,
                    0,
                ]
            )
    return path


def _bins(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        handle.write("#Mean\t1\n#STDev\t0\n")
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["#RefName", "Cov", "Pos", "RunningPos"])
        for index, (identifier, coverage) in enumerate(rows):
            writer.writerow([identifier, coverage, index, index])
    return path


def _inputs(tmp_path):
    # Deliberately contain neither sample IDs nor the historical pileup layout.
    source = tmp_path / "arbitrary inputs"
    source.mkdir()

    coverage = [
        _coverage(
            source / "first.tsv",
            [("vOTU2", 90, 2, 3), ("vOTU1", 90, 7, 8)],
        ),
        _coverage(
            source / "second.tsv",
            [("vOTU2", 10, 4, 5), ("vOTU1", 90, 9, 10)],
        ),
    ]
    bins = [
        _bins(source / "third.tsv", [("vOTU2", 1), ("vOTU1", 3)]),
        _bins(source / "fourth.tsv", [("vOTU2", 2), ("vOTU1", 4)]),
    ]
    return coverage, bins


def _run(
    rscript,
    tmp_path,
    coverage,
    bins,
    *,
    samples=("B", "A"),
    empty_reference=False,
):
    output = tmp_path / "published outputs"
    output.mkdir(exist_ok=True)
    work = tmp_path / "mapping/work/combine_coverage/cohort"
    log = tmp_path / "logs/combine_coverage.log"

    genomes = tmp_path / "selected_votus.fasta"
    genomes.write_text(
        "" if empty_reference else ">vOTU2\nACGT\n>vOTU1\nTGCA\n",
        encoding="utf-8",
    )
    cohort_path = tmp_path / "cohort_state.json"
    write_cohort_state(genomes, cohort_path)

    scripts = paths.scripts_dir()
    harness = tmp_path / "run_coverage.R"
    harness.write_text(
        f"""
setClass(
  "CoverageTest",
  slots = c(
    input = "list",
    output = "list",
    params = "list",
    log = "list"
  )
)

snakemake <- new(
  "CoverageTest",
  input = list(
    covstats = {_r_vector(coverage)},
    binned_coverage = {_r_vector(bins)},
    publisher = {_r_string(scripts / "publish_mapping.py")},
    cohort_state = {_r_string(cohort_path)}
  ),
  output = list(
    covstats = {_r_string(output / OUTPUT_NAMES[0])},
    mapped_reads = {_r_string(output / OUTPUT_NAMES[1])},
    rel_abundance = {_r_string(output / OUTPUT_NAMES[2])},
    evidence = {_r_string(output / OUTPUT_NAMES[3])}
  ),
  params = list(
    sample_ids = {_r_vector(samples)},
    min_coverage = 75,
    workdir = {_r_string(work)}
  ),
  log = list({_r_string(log)})
)

source({_r_string(scripts / "combine_coverage.R")})
""",
        encoding="utf-8",
    )

    environment = os.environ.copy()
    environment["PATH"] = (
        str(Path(sys.executable).parent) + os.pathsep + environment.get("PATH", "")
    )

    result = _run_rscript(
        rscript,
        [str(harness)],
        env=environment,
    )
    return result, output, work


def _read(path):
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames, list(reader)


def _assert_success(result):
    assert result.returncode == 0, result.stdout + result.stderr


def _seed_outputs(tmp_path):
    output = tmp_path / "published outputs"
    output.mkdir()
    for name in OUTPUT_NAMES:
        (output / name).write_bytes(b"previous publication\n")
    return output


def _assert_preserved(output):
    for name in OUTPUT_NAMES:
        assert (output / name).read_bytes() == b"previous publication\n"


def test_declared_samples_calculations_and_cleanup(rscript, tmp_path):
    coverage, bins = _inputs(tmp_path)
    result, output, work = _run(rscript, tmp_path, coverage, bins)
    _assert_success(result)

    header, rows = _read(output / "rel_abundance_table.tsv")
    assert header == ["vOTU", "B", "A"]
    assert [row["vOTU"] for row in rows] == ["vOTU2", "vOTU1"]
    assert [float(row["B"]) for row in rows] == [0.25, 0.75]
    assert [float(row["A"]) for row in rows] == [0, 1]

    header, rows = _read(output / "mapped_reads_table.tsv")
    assert header == ["vOTU", "B", "A"]
    assert [int(row["B"]) for row in rows] == [5, 15]
    assert [int(row["A"]) for row in rows] == [0, 19]

    header, rows = _read(output / "covstats.tsv")
    assert header[0] == "sample_id"
    assert [row["sample_id"] for row in rows] == ["B", "B", "A", "A"]
    assert not work.exists()
    assert list(output.glob(".*")) == []
    document = json.loads(
        (output / "combine_coverage.json").read_text(encoding="utf-8")
    )

    assert document["schema_version"] == "1.0"
    assert document["status"] == "completed"
    assert document["inputs"]["sample_ids"] == ["B", "A"]
    assert document["inputs"]["covstats"] == [path.as_posix() for path in coverage]
    assert document["inputs"]["binned_coverage"] == [path.as_posix() for path in bins]
    assert document["parameters"]["min_coverage"] == 75
    assert document["calculation"]["rounding_digits"] == 5
    assert document["calculation"]["denominator_na_rm"] is False
    assert document["tools"]["R"]["version"]
    assert document["tools"]["R"]["version_output"]
    assert set(document["tools"]["packages"]) == {
        "dplyr",
        "readr",
        "tidyr",
        "tibble",
        "jsonlite",
    }
    assert all(document["tools"]["packages"].values())


def test_five_decimal_rounding(rscript, tmp_path):
    coverage, bins = _inputs(tmp_path)
    _bins(bins[0], [("vOTU2", 1), ("vOTU1", 2)])

    result, output, _ = _run(rscript, tmp_path, coverage, bins)
    _assert_success(result)

    _, rows = _read(output / "rel_abundance_table.tsv")
    assert [float(row["B"]) for row in rows] == [0.33333, 0.66667]


def test_missing_bins_preserve_unavailable_values(rscript, tmp_path):
    coverage, bins = _inputs(tmp_path)
    _bins(bins[0], [("vOTU2", 1)])

    result, output, _ = _run(rscript, tmp_path, coverage, bins)
    _assert_success(result)

    _, rows = _read(output / "covstats.tsv")
    missing = [
        row for row in rows if row["sample_id"] == "B" and row["vOTU"] == "vOTU1"
    ]
    assert missing[0]["median_binned"] == "NA"

    # sum() deliberately does not use na.rm=TRUE.
    _, rows = _read(output / "rel_abundance_table.tsv")
    assert all(row["B"] in {"NA", "NaN"} for row in rows)


def test_zero_denominator_remains_unavailable(rscript, tmp_path):
    coverage, bins = _inputs(tmp_path)
    _coverage(
        coverage[0],
        [("vOTU2", 10, 2, 3), ("vOTU1", 10, 7, 8)],
    )

    result, output, _ = _run(rscript, tmp_path, coverage, bins)
    _assert_success(result)

    _, rows = _read(output / "mapped_reads_table.tsv")
    assert all(float(row["B"]) == 0 for row in rows)

    _, rows = _read(output / "rel_abundance_table.tsv")
    assert all(row["B"] in {"NA", "NaN"} for row in rows)


@pytest.mark.parametrize("failure", ["duplicate", "unknown-bin", "missing-column"])
def test_validation_failure_preserves_outputs(rscript, tmp_path, failure):
    coverage, bins = _inputs(tmp_path)
    _seed_outputs(tmp_path)

    if failure == "duplicate":
        _coverage(
            coverage[0],
            [("vOTU2", 90, 2, 3), ("vOTU2", 90, 7, 8)],
        )
        expected = "Duplicate sample_id/vOTU"
    elif failure == "unknown-bin":
        _bins(bins[0], [("unknown", 1)])
        expected = "unknown sample_id/vOTU"
    else:
        coverage[0].write_text("ID\tOther\nvOTU2\t1\n", encoding="utf-8")
        expected = "missing required columns"

    result, output, work = _run(rscript, tmp_path, coverage, bins)

    assert result.returncode != 0
    assert expected in result.stdout + result.stderr
    _assert_preserved(output)
    assert work.is_dir()
    assert list(output.glob(".*")) == []


def test_input_count_mismatch_preserves_outputs(rscript, tmp_path):
    coverage, bins = _inputs(tmp_path)
    _seed_outputs(tmp_path)

    result, output, _ = _run(rscript, tmp_path, coverage[:1], bins)

    assert result.returncode != 0
    assert (
        "Coverage input counts disagree with selected-vOTU cohort state"
        in result.stdout + result.stderr
    )
    _assert_preserved(output)


def test_empty_reference_preserves_declared_columns(rscript, tmp_path):
    result, output, work = _run(
        rscript,
        tmp_path,
        [],
        [],
        empty_reference=True,
    )
    _assert_success(result)

    for name in (
        "mapped_reads_table.tsv",
        "rel_abundance_table.tsv",
    ):
        header, rows = _read(output / name)
        assert header == ["vOTU", "B", "A"]
        assert rows == []

    header, rows = _read(output / "covstats.tsv")
    assert header[:2] == ["sample_id", "vOTU"]
    assert rows == []

    document = json.loads(
        (output / "combine_coverage.json").read_text(encoding="utf-8")
    )
    assert document["status"] == "skipped_empty"
    assert document["reason"] == "empty_votu_reference"
    assert document["inputs"]["sample_ids"] == ["B", "A"]
    assert document["inputs"]["covstats"] == []
    assert document["inputs"]["binned_coverage"] == []
    assert document["inputs"]["genome_count"] == 0
    assert not work.exists()
    assert list(output.glob(".*")) == []


def test_single_sample_evidence_preserves_arrays(rscript, tmp_path):
    coverage, bins = _inputs(tmp_path)

    result, output, work = _run(
        rscript,
        tmp_path,
        coverage[:1],
        bins[:1],
        samples=("B",),
    )
    _assert_success(result)

    document = json.loads(
        (output / "combine_coverage.json").read_text(encoding="utf-8")
    )

    assert document["inputs"]["sample_ids"] == ["B"]
    assert document["inputs"]["covstats"] == [coverage[0].as_posix()]
    assert document["inputs"]["binned_coverage"] == [bins[0].as_posix()]
    assert not work.exists()
