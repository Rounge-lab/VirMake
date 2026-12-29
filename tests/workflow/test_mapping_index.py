"""Native Bowtie2 index contract without scientific tool execution."""

import pytest

from virmake.workflow.scripts.mapping_validation import (
    INDEX_PARTS,
    validate_bowtie2_index,
)


def _index(tmp_path, extension="bt2"):
    root = tmp_path / "native"
    root.mkdir()
    for part in INDEX_PARTS:
        (root / f"mapping_index.{part}.{extension}").write_bytes(
            b"fake index contents\n"
        )
    return root


@pytest.mark.parametrize("extension", ["bt2", "bt2l"])
def test_complete_family_is_accepted_in_stable_order(tmp_path, extension):
    root = _index(tmp_path, extension)

    files = validate_bowtie2_index(root)

    assert [path.name for path in files] == [
        f"mapping_index.{part}.{extension}" for part in INDEX_PARTS
    ]


@pytest.mark.parametrize("extension", ["bt2", "bt2l"])
def test_missing_part_is_rejected(tmp_path, extension):
    root = _index(tmp_path, extension)
    (root / f"mapping_index.rev.2.{extension}").unlink()

    with pytest.raises(ValueError, match="complete Bowtie2 index family"):
        validate_bowtie2_index(root)


def test_mixed_families_are_rejected(tmp_path):
    root = _index(tmp_path)
    (root / "mapping_index.1.bt2").rename(root / "mapping_index.1.bt2l")

    with pytest.raises(ValueError, match="complete Bowtie2 index family"):
        validate_bowtie2_index(root)


def test_two_complete_families_are_rejected(tmp_path):
    root = _index(tmp_path)
    for part in INDEX_PARTS:
        (root / f"mapping_index.{part}.bt2l").write_bytes(b"large index\n")

    with pytest.raises(ValueError, match="complete Bowtie2 index family"):
        validate_bowtie2_index(root)


def test_extra_file_is_rejected(tmp_path):
    root = _index(tmp_path)
    (root / "unexpected.txt").write_bytes(b"unexpected\n")

    with pytest.raises(ValueError, match="without extra files"):
        validate_bowtie2_index(root)


def test_empty_part_is_rejected(tmp_path):
    root = _index(tmp_path)
    (root / "mapping_index.1.bt2").write_bytes(b"")

    with pytest.raises(ValueError, match="empty index file"):
        validate_bowtie2_index(root)


def test_directory_in_place_of_part_is_rejected(tmp_path):
    root = _index(tmp_path)
    part = root / "mapping_index.1.bt2"
    part.unlink()
    part.mkdir()

    with pytest.raises(ValueError, match="regular index file"):
        validate_bowtie2_index(root)


def test_missing_directory_is_rejected(tmp_path):
    with pytest.raises(ValueError, match="regular index directory"):
        validate_bowtie2_index(tmp_path / "missing")


def test_file_symlink_is_rejected(tmp_path):
    root = _index(tmp_path)
    target = tmp_path / "external-index"
    target.write_bytes(b"external index\n")
    part = root / "mapping_index.1.bt2"
    part.unlink()

    try:
        part.symlink_to(target)
    except (OSError, NotImplementedError):
        pytest.skip("Creating symlinks is unavailable on this platform")

    with pytest.raises(ValueError, match="regular index file"):
        validate_bowtie2_index(root)
