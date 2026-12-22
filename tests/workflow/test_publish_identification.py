"""Identification publication without external tools."""

import subprocess
import sys

import pytest

from virmake.workflow.scripts import publish_identification as publication


def _file(path, contents=b"artifact\n"):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(contents)
    return path


def _symlink(link, target):
    try:
        link.symlink_to(target)
    except NotImplementedError:
        pytest.skip("symlink creation is not supported")
    except OSError as error:
        if getattr(error, "winerror", None) == 1314:
            pytest.skip("Windows symlink creation requires additional privilege")
        raise


def test_copies_files_without_retaining_source_links(tmp_path):
    source = _file(tmp_path / "work/source.tsv")
    target = _file(tmp_path / "published/result.tsv", b"old output\n")

    publication.publish_files([(source, target)], required_nonempty=[source])

    assert target.read_bytes() == b"artifact\n"
    assert source.read_bytes() == b"artifact\n"
    assert not target.is_symlink()
    assert list(target.parent.iterdir()) == [target]

    source.unlink()
    assert target.read_bytes() == b"artifact\n"


def test_empty_outputs_are_allowed_unless_required_nonempty(tmp_path):
    source = _file(tmp_path / "work/empty.fasta", b"")
    target = tmp_path / "published/empty.fasta"

    publication.publish_files([(source, target)])

    assert target.read_bytes() == b""


@pytest.mark.parametrize("damage", ["missing", "directory", "empty"])
def test_invalid_later_source_preserves_all_destinations(tmp_path, damage):
    first = _file(tmp_path / "work/first.tsv")
    second = tmp_path / "work/second.tsv"

    if damage == "directory":
        second.mkdir()
    elif damage == "empty":
        second.write_bytes(b"")

    first_target = _file(tmp_path / "published/first.tsv", b"old first\n")
    second_target = _file(tmp_path / "published/second.tsv", b"old second\n")

    message = "empty required table" if damage == "empty" else "missing required output"
    with pytest.raises(ValueError, match=message):
        publication.publish_files(
            [(first, first_target), (second, second_target)],
            required_nonempty=[second],
        )

    assert first_target.read_bytes() == b"old first\n"
    assert second_target.read_bytes() == b"old second\n"
    assert set(first_target.parent.iterdir()) == {first_target, second_target}


def test_duplicate_destinations_are_rejected(tmp_path):
    first = _file(tmp_path / "first.tsv")
    second = _file(tmp_path / "second.tsv")
    target = _file(tmp_path / "published/result.tsv", b"existing\n")

    with pytest.raises(ValueError, match="duplicate publication destination"):
        publication.publish_files(
            [(first, target), (second, target.parent / "." / target.name)]
        )

    assert target.read_bytes() == b"existing\n"


def test_publication_cannot_overwrite_any_source(tmp_path):
    first = _file(tmp_path / "first.tsv", b"first\n")
    second = _file(tmp_path / "second.tsv", b"second\n")

    with pytest.raises(ValueError, match="must not overwrite a source"):
        publication.publish_files([(first, tmp_path / "result.tsv"), (second, first)])

    assert first.read_bytes() == b"first\n"
    assert second.read_bytes() == b"second\n"
    assert not (tmp_path / "result.tsv").exists()


@pytest.mark.parametrize("dangling", [False, True])
def test_target_symlink_is_rejected(tmp_path, dangling):
    source = _file(tmp_path / "source.tsv")
    backing = tmp_path / "backing.tsv"
    if not dangling:
        backing.write_bytes(b"existing backing\n")
    target = tmp_path / "target.tsv"
    _symlink(target, backing)

    with pytest.raises(ValueError, match="refusing publication over symlink"):
        publication.publish_files([(source, target)])

    assert target.is_symlink()
    if dangling:
        assert not backing.exists()
    else:
        assert backing.read_bytes() == b"existing backing\n"


def test_source_symlink_is_copied_as_regular_file(tmp_path):
    backing = _file(tmp_path / "backing.tsv")
    source = tmp_path / "source.tsv"
    _symlink(source, backing)
    target = tmp_path / "published/result.tsv"

    publication.publish_files([(source, target)])

    assert target.read_bytes() == backing.read_bytes()
    assert not target.is_symlink()


def test_staging_failure_preserves_destinations_and_removes_temporary_files(
    tmp_path, monkeypatch
):
    sources = [
        _file(tmp_path / "work/first.tsv", b"new first\n"),
        _file(tmp_path / "work/second.tsv", b"new second\n"),
    ]
    targets = [
        _file(tmp_path / "published/first.tsv", b"old first\n"),
        _file(tmp_path / "published/second.tsv", b"old second\n"),
    ]
    original_copyfile = publication.shutil.copyfile

    def fail_second_copy(source, target):
        if source == sources[1]:
            raise OSError("staging failed")
        return original_copyfile(source, target)

    monkeypatch.setattr(publication.shutil, "copyfile", fail_second_copy)

    with pytest.raises(OSError, match="staging failed"):
        publication.publish_files(zip(sources, targets, strict=True))

    assert targets[0].read_bytes() == b"old first\n"
    assert targets[1].read_bytes() == b"old second\n"
    assert set(targets[0].parent.iterdir()) == set(targets)


def test_replacement_failure_is_atomic_per_file_and_cleans_staging(
    tmp_path, monkeypatch
):
    sources = [
        _file(tmp_path / "work/first.tsv", b"new first\n"),
        _file(tmp_path / "work/second.tsv", b"new second\n"),
    ]
    targets = [
        _file(tmp_path / "published/first.tsv", b"old first\n"),
        _file(tmp_path / "published/second.tsv", b"old second\n"),
    ]
    original_replace = publication.os.replace

    def fail_second_replace(source, target):
        if target == targets[1]:
            raise OSError("replacement failed")
        return original_replace(source, target)

    monkeypatch.setattr(publication.os, "replace", fail_second_replace)

    with pytest.raises(OSError, match="replacement failed"):
        publication.publish_files(zip(sources, targets, strict=True))

    # The documented contract is per-file atomicity, not whole-set rollback.
    assert targets[0].read_bytes() == b"new first\n"
    assert targets[1].read_bytes() == b"old second\n"
    assert set(targets[0].parent.iterdir()) == set(targets)


@pytest.mark.parametrize("contents", [b"", b">virus\nACGT\n"])
def test_virsorter2_output_mapping(tmp_path, contents):
    work = tmp_path / "work"
    _file(work / "final-viral-combined.fa", contents)
    _file(work / "final-viral-score.tsv", b"seqname\tscore\n")
    _file(work / "final-viral-boundary.tsv", b"seqname\tstart\tend\n")
    _file(work / "unselected.txt", b"not retained\n")

    fasta = tmp_path / "published/viruses.fasta"
    scores = tmp_path / "published/scores.tsv"
    boundary = tmp_path / "published/boundary.tsv"

    publication.publish_virsorter2(work, scores, boundary, fasta)

    assert fasta.read_bytes() == contents
    assert scores.read_bytes() == b"seqname\tscore\n"
    assert boundary.read_bytes() == b"seqname\tstart\tend\n"
    assert set(fasta.parent.iterdir()) == {fasta, scores, boundary}
    assert (work / "final-viral-combined.fa").read_bytes() == contents


def test_checkv_output_mapping_accepts_header_only_tables(tmp_path):
    work = tmp_path / "work"
    _file(work / "quality_summary.tsv", b"contig_id\tcheckv_quality\n")
    _file(work / "contamination.tsv", b"contig_id\tregion\n")
    summary = tmp_path / "published/summary.tsv"
    contamination = tmp_path / "published/contamination.tsv"

    publication.publish_checkv(work, summary, contamination)

    assert summary.read_bytes() == b"contig_id\tcheckv_quality\n"
    assert contamination.read_bytes() == b"contig_id\tregion\n"
    assert set(summary.parent.iterdir()) == {summary, contamination}


def test_dram_output_mapping_allows_empty_fastas(tmp_path):
    work = tmp_path / "work"
    _file(work / "for-dramv/viral-affi-contigs-for-dramv.tab", b"annotation\n")
    _file(work / "for-dramv/final-viral-combined-for-dramv.fa", b"")
    _file(work / "final-viral-combined.fa", b"")
    annotations = tmp_path / "published/annotations.tab"
    dram_fasta = tmp_path / "published/dram.fa"
    checkv_fasta = tmp_path / "published/checkv.fa"

    publication.publish_virsorter_for_dram(work, annotations, dram_fasta, checkv_fasta)

    assert annotations.read_bytes() == b"annotation\n"
    assert dram_fasta.read_bytes() == b""
    assert checkv_fasta.read_bytes() == b""
    assert set(annotations.parent.iterdir()) == {
        annotations,
        dram_fasta,
        checkv_fasta,
    }


@pytest.mark.parametrize(
    "filename",
    ["quality_summary.tsv", "contamination.tsv"],
)
def test_checkv_empty_required_tables_do_not_publish(tmp_path, filename):
    work = tmp_path / "work"
    _file(work / "quality_summary.tsv", b"header\n")
    _file(work / "contamination.tsv", b"header\n")
    (work / filename).write_bytes(b"")
    summary = _file(tmp_path / "published/summary.tsv", b"existing summary\n")
    contamination = _file(
        tmp_path / "published/contamination.tsv", b"existing contamination\n"
    )

    with pytest.raises(ValueError, match="empty required table"):
        publication.publish_checkv(work, summary, contamination)

    assert summary.read_bytes() == b"existing summary\n"
    assert contamination.read_bytes() == b"existing contamination\n"


def test_cli_runs_without_package_imports_and_handles_spaces(tmp_path):
    work = tmp_path / "work with spaces"
    _file(work / "quality_summary.tsv", b"summary header\n")
    _file(work / "contamination.tsv", b"contamination header\n")
    summary = tmp_path / "published outputs/summary.tsv"
    contamination = tmp_path / "published outputs/contamination.tsv"

    result = subprocess.run(
        [
            sys.executable,
            "-I",
            publication.__file__,
            "checkv",
            "--workdir",
            str(work),
            "--summary",
            str(summary),
            "--contamination",
            str(contamination),
        ],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=30,
    )

    assert result.returncode == 0, result.stdout + result.stderr
    assert summary.read_bytes() == b"summary header\n"
    assert contamination.read_bytes() == b"contamination header\n"


def test_cli_failure_preserves_existing_outputs(tmp_path):
    work = tmp_path / "work"
    _file(work / "quality_summary.tsv", b"header\n")
    summary = _file(tmp_path / "published/summary.tsv", b"existing summary\n")
    contamination = _file(
        tmp_path / "published/contamination.tsv", b"existing contamination\n"
    )

    result = subprocess.run(
        [
            sys.executable,
            "-I",
            publication.__file__,
            "checkv",
            "--workdir",
            str(work),
            "--summary",
            str(summary),
            "--contamination",
            str(contamination),
        ],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=30,
    )

    assert result.returncode != 0
    assert "missing required output" in result.stderr
    assert summary.read_bytes() == b"existing summary\n"
    assert contamination.read_bytes() == b"existing contamination\n"
    assert set(summary.parent.iterdir()) == {summary, contamination}
