"""Mapping retained inventory and verification families."""

import pytest

from virmake.workflow.scripts.mapping_abundance import RANKS
from virmake.workflow.scripts.mapping_spec import (
    build_mapping_spec,
    mapping_artifact_paths,
)


def test_inventory_and_family_agree():
    samples = ["B", "A"]
    paths = mapping_artifact_paths(samples)
    spec = build_mapping_spec(samples, "1.2.3")
    singletons = spec["artifacts"][:-1]
    family = spec["artifacts"][-1]

    assert paths[:3] == [artifact["file"] for artifact in singletons]
    assert paths[3:] == [
        family["file"].replace("{sample}", sample) for sample in samples
    ]
    assert family["for_each"] == {"dimension": "sample", "values": samples}
    assert family["sanitize"] is True
    assert family["format"] == "bio.taxonomy_abundance"
    assert family["criteria"] == {"min_rows": 0, "required_ranks": list(RANKS)}
    assert spec["producer"] == {"name": "virmake", "version": "1.2.3"}


@pytest.mark.parametrize("samples", [[], ["A", "A"], ["../A"], ["A/B"]])
def test_invalid_participants(samples):
    with pytest.raises(ValueError):
        mapping_artifact_paths(samples)
    with pytest.raises(ValueError):
        build_mapping_spec(samples, "1.0")


@pytest.mark.parametrize("version", ["", " ", None, 123])
def test_invalid_producer_version(version):
    with pytest.raises(ValueError, match="producer_version"):
        build_mapping_spec(["A"], version)
