import subprocess
import sys

import pytest

from virmake.workflow.scripts import extract_viral_regions as extraction


def test_order_duplicates_boundaries_and_unchanged_inputs(tmp_path):
    fasta = tmp_path / "supplied assembly.fasta"
    bed = tmp_path / "regions.bed"
    index = tmp_path / "supplied assembly.fasta.fai"
    output = tmp_path / "output/viruses.fasta"

    fasta.write_bytes(b">A description\nACGT\nACGT\n>B\nTTAA\n")
    index.write_bytes(b"user-owned index\n")
    bed.write_text(
        "B\t0\t4\tvirus_b\n"
        "A\t1\t5\tvirus_a\n"
        "A\t1\t5\tvirus_duplicate\n"
        "A\t7\t8\tvirus_last_base\n",
        encoding="utf-8",
    )
    original = fasta.read_bytes()

    extraction.extract_viral_regions(fasta, bed, output)

    assert output.read_text() == (
        ">virus_b\nTTAA\n>virus_a\nCGTA\n>virus_duplicate\nCGTA\n>virus_last_base\nT\n"
    )
    assert fasta.read_bytes() == original
    assert index.read_bytes() == b"user-owned index\n"


def test_empty_bed_produces_empty_fasta_without_index(tmp_path):
    fasta = tmp_path / "supplied.fasta"
    fasta.write_text(">A\nACGT\n")
    bed = tmp_path / "regions.bed"
    bed.write_text("")
    output = tmp_path / "viruses.fasta"

    extraction.extract_viral_regions(fasta, bed, output)

    assert output.read_bytes() == b""
    assert not fasta.with_suffix(".fasta.fai").exists()


@pytest.mark.parametrize(
    "bed_contents",
    [
        "missing\t0\t1\tvirus\n",
        "A\t0\t5\tvirus\n",
        "A\t-1\t2\tvirus\n",
        "A\t2\t2\tvirus\n",
        "A\tbad\t2\tvirus\n",
        "A\t0\t2\n",
    ],
)
def test_invalid_regions_preserve_destination(tmp_path, bed_contents):
    fasta = tmp_path / "supplied.fasta"
    fasta.write_text(">A\nACGT\n")
    bed = tmp_path / "regions.bed"
    bed.write_text(bed_contents)
    output = tmp_path / "viruses.fasta"
    output.write_bytes(b"existing output\n")

    with pytest.raises(ValueError):
        extraction.extract_viral_regions(fasta, bed, output)

    assert output.read_bytes() == b"existing output\n"


def test_cli_runs_without_package_imports(tmp_path):
    fasta = tmp_path / "supplied.fasta"
    fasta.write_text(">A\nACGT\n")
    bed = tmp_path / "regions.bed"
    bed.write_text("A\t0\t4\tvirus\n")
    output = tmp_path / "viruses.fasta"

    proc = subprocess.run(
        [
            sys.executable,
            "-I",
            extraction.__file__,
            "--fasta",
            str(fasta),
            "--bed",
            str(bed),
            "--output",
            str(output),
        ],
        capture_output=True,
        text=True,
        timeout=30,
    )

    assert proc.returncode == 0, proc.stderr
    assert output.read_text() == ">virus\nACGT\n"
    assert not fasta.with_suffix(".fasta.fai").exists()


def test_full_contig_includes_final_base(tmp_path):
    fasta = tmp_path / "supplied.fasta"
    fasta.write_text(">A\nACGTACGT\n", encoding="utf-8")

    # A one-based inclusive region 1–8 becomes BED [0, 8).
    bed = tmp_path / "regions.bed"
    bed.write_text("A\t0\t8\tfull_contig\n", encoding="utf-8")
    output = tmp_path / "viruses.fasta"

    extraction.extract_viral_regions(fasta, bed, output)

    assert output.read_text() == ">full_contig\nACGTACGT\n"
