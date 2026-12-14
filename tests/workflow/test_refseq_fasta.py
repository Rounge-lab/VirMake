import gzip
import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = (
    Path(__file__).resolve().parents[2]
    / "src"
    / "virmake"
    / "workflow"
    / "scripts"
    / "refseq_fasta.py"
)
MODULE_SPEC = importlib.util.spec_from_file_location("refseq_fasta_builder", SCRIPT)
assert MODULE_SPEC is not None
assert MODULE_SPEC.loader is not None
builder = importlib.util.module_from_spec(MODULE_SPEC)
MODULE_SPEC.loader.exec_module(builder)


def _volume(tmp_path, name, contents):
    path = tmp_path / name
    path.write_bytes(gzip.compress(contents, mtime=0))
    return path


def test_builder_contract():
    assert builder.BUILDER_NAME == "virmake-refseq-fasta"
    assert builder.BUILDER_VERSION == "1"


def test_ordered_deterministic_output_and_unchanged_sources(tmp_path):
    first = _volume(tmp_path, "first.fna.gz", b">one description\r\nACgt\r\nNN")
    second = _volume(tmp_path, "second.fna.gz", b">two\nRY\n>three\nKMBDHV\n")
    originals = {path: path.read_bytes() for path in (first, second)}
    expected = b">one description\nACgt\nNN\n>two\nRY\n>three\nKMBDHV\n"

    for name in ("output-1.fna", "output-2.fna"):
        output = tmp_path / name
        builder.build_fasta([first, second], output)
        assert output.read_bytes() == expected

    reverse = tmp_path / "reverse.fna"
    builder.build_fasta([second, first], reverse)
    assert reverse.read_bytes() == (
        b">two\nRY\n>three\nKMBDHV\n>one description\nACgt\nNN\n"
    )
    for path, contents in originals.items():
        assert path.read_bytes() == contents


@pytest.mark.parametrize(
    "contents, message",
    [
        (b"", "empty FASTA volume"),
        (b"ACGT\n", "expected a FASTA header"),
        (b">\nACGT\n", "empty FASTA header"),
        (b">one\n", "final record has no sequence"),
        (b">one\n>two\nACGT\n", "previous record has no sequence"),
        (b">one\n\n", "invalid DNA sequence line"),
        (b">one\nAC GT\n", "invalid DNA sequence line"),
        (b">one\nACGU\n", "invalid DNA sequence line"),
        (b">one\nACGT-\n", "invalid DNA sequence line"),
        (b">bad\xff\nACGT\n", "header is not valid UTF-8"),
        (b">bad\x00\nACGT\n", "control character"),
    ],
)
def test_invalid_fasta_removes_partial_output(tmp_path, contents, message):
    valid = _volume(tmp_path, "valid.fna.gz", b">valid\nACGT\n")
    invalid = _volume(tmp_path, "invalid.fna.gz", contents)
    output = tmp_path / "output.fna"

    with pytest.raises(ValueError, match=message):
        builder.build_fasta([valid, invalid], output)

    assert not output.exists()


@pytest.mark.parametrize("damage", ["not_gzip", "truncated", "checksum"])
def test_corrupt_gzip_removes_partial_output(tmp_path, damage):
    source = _volume(tmp_path, "volume.fna.gz", b">one\nACGT\n")
    compressed = source.read_bytes()
    if damage == "not_gzip":
        compressed = b"not a gzip stream"
    elif damage == "truncated":
        compressed = compressed[:-4]
    else:
        compressed = compressed[:-8] + bytes([compressed[-8] ^ 1]) + compressed[-7:]
    source.write_bytes(compressed)
    output = tmp_path / "output.fna"

    with pytest.raises((OSError, EOFError)):
        builder.build_fasta([source], output)

    assert not output.exists()
    assert source.read_bytes() == compressed


def test_existing_output_is_not_overwritten(tmp_path):
    source = _volume(tmp_path, "volume.fna.gz", b">one\nACGT\n")
    output = tmp_path / "output.fna"
    output.write_bytes(b"existing output\n")

    with pytest.raises(FileExistsError):
        builder.build_fasta([source], output)

    assert output.read_bytes() == b"existing output\n"


def test_no_volumes_does_not_create_output(tmp_path):
    output = tmp_path / "output.fna"
    with pytest.raises(ValueError, match="at least one"):
        builder.build_fasta([], output)
    assert not output.exists()


def test_missing_source_removes_partial_output(tmp_path):
    source = _volume(tmp_path, "volume.fna.gz", b">one\nACGT\n")
    output = tmp_path / "output.fna"

    with pytest.raises(FileNotFoundError):
        builder.build_fasta([source, tmp_path / "missing.fna.gz"], output)

    assert not output.exists()


def test_cli_handles_paths_with_spaces_and_declared_order(tmp_path):
    first = _volume(tmp_path, "first volume.fna.gz", b">first\nACGT")
    second = _volume(tmp_path, "second volume.fna.gz", b">second\nNN\n")
    output = tmp_path / "combined reference.fna"

    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--volume",
            str(second),
            "--volume",
            str(first),
            "--output",
            str(output),
        ],
        capture_output=True,
        text=True,
        check=False,
    )

    assert result.returncode == 0, result.stderr
    assert output.read_bytes() == b">second\nNN\n>first\nACGT\n"
