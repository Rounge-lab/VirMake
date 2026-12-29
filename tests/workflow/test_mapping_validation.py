import gzip

import pytest

from virmake.workflow.scripts.mapping_validation import validate_basecov


def _basecov(tmp_path, text):
    path = tmp_path / "basecov.txt.gz"
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(text)
    return path


def test_basecov_accepts_zero_start_and_empty_sections(tmp_path):
    path = _basecov(
        tmp_path,
        "#vOTU00001\n#vOTU00002\n#vOTU00003\n1\t2\n2\t5\n#vOTU00004\n0\t46\n1\t66\n",
    )

    assert validate_basecov(path) == {
        "vOTU00001",
        "vOTU00002",
        "vOTU00003",
        "vOTU00004",
    }


@pytest.mark.parametrize(
    "rows",
    [
        "0\t46\n0\t66\n",
        "2\t46\n1\t66\n",
    ],
)
def test_basecov_rejects_non_increasing_positions(tmp_path, rows):
    path = _basecov(tmp_path, "#vOTU00004\n" + rows)

    with pytest.raises(ValueError, match="non-increasing base position"):
        validate_basecov(path)


def test_basecov_rejects_negative_position(tmp_path):
    path = _basecov(tmp_path, "#vOTU00004\n-1\t46\n")

    with pytest.raises(ValueError, match="invalid non-negative value"):
        validate_basecov(path)
