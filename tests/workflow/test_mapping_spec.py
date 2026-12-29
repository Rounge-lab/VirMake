"""Mapping retained inventory and verification families."""

import pytest

from virmake.workflow.scripts.mapping_abundance import RANKS
from virmake.workflow.scripts.mapping_spec import (
    PILEUP_FILES,
    build_mapping_spec,
    mapping_artifact_paths,
)


def test_inventory_and_family_agree():
    samples = ["B", "A"]
    paths = mapping_artifact_paths(samples)
    spec = build_mapping_spec(samples, "1.2.3")
    singletons = spec["artifacts"][:-1]
    family = spec["artifacts"][-1]

    provenance = next(
        artifact for artifact in singletons if artifact["id"] == "mapping-provenance"
    )
    declared_tables = [
        artifact["file"]
        for artifact in singletons
        if artifact["id"] != "mapping-provenance"
    ]

    declared_profiles = [
        family["file"].replace("{sample}", sample) for sample in samples
    ]
    native_flagstat = [f"mapping/flagstat/{sample}_flagstat.txt" for sample in samples]
    native_pileup = [
        f"mapping/pileup/{sample}/{filename}"
        for sample in samples
        for filename in PILEUP_FILES
    ]

    assert paths == [
        *declared_tables,
        *declared_profiles,
        *native_flagstat,
        *native_pileup,
        provenance["file"],
    ]
    assert len(paths) == len(set(paths))

    assert provenance["format"] == "json"
    assert provenance["type"] == "virmake.mapping.provenance"
    assert "summary" in provenance["criteria"]["keys"]
    assert family["for_each"] == {
        "dimension": "sample",
        "values": samples,
    }
    assert family["sanitize"] is True
    assert family["format"] == "bio.taxonomy_abundance"
    assert family["criteria"] == {
        "min_rows": 0,
        "required_ranks": list(RANKS),
    }
    assert spec["producer"] == {
        "name": "virmake",
        "version": "1.2.3",
    }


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
