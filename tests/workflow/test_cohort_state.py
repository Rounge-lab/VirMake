"""Selected-vOTU cohort scheduling contracts.

No scientific tools or retained-artifact verification are executed.
"""

import json

import pytest

from virmake.workflow.scripts import cohort_state


def _write_document(path, document):
    path.write_text(json.dumps(document), encoding="utf-8")
    return path


def _document(genomes, count=2):
    return {
        "schema_version": "1.0",
        "inputs": {"genomes": str(genomes)},
        "genome_count": count,
        "state": "empty" if count == 0 else "nonempty",
    }


@pytest.mark.parametrize(
    ("text", "count", "state"),
    [
        ("", 0, "empty"),
        ("\n \n\t\n", 0, "empty"),
        (">vOTU1\nACGT\n", 1, "nonempty"),
        (
            ">vOTU1 description\nAC\nGT\n\n>vOTU2\nTGCA\n",
            2,
            "nonempty",
        ),
    ],
)
def test_writer_publishes_correct_contract(tmp_path, text, count, state):
    genomes = tmp_path / "selected reference.fasta"
    genomes.write_text(text, encoding="utf-8")
    original = genomes.read_bytes()
    destination = tmp_path / "nested/cohort_state.json"

    cohort_state.write_cohort_state(genomes, destination)

    document = cohort_state.read_cohort_state(destination)
    assert document["schema_version"] == "1.0"
    assert document["inputs"]["genomes"] == str(genomes.absolute())
    assert document["genome_count"] == count
    assert document["state"] == state
    assert document["policy"] == {
        "empty": "no FASTA records",
        "malformed_reference": "error",
        "missing_reference": "error",
    }
    assert genomes.read_bytes() == original


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("ACGT\n", "sequence before FASTA header"),
        (">\nACGT\n", "empty FASTA identifier"),
        (">   \nACGT\n", "empty FASTA identifier"),
        (
            ">vOTU1\nACGT\n>vOTU1 another description\nTGCA\n",
            "duplicate FASTA identifier",
        ),
        (
            ">vOTU1\n>vOTU2\nACGT\n",
            "previous record has no sequence",
        ),
        (">vOTU1\n", "final record has no sequence"),
        (">vOTU1\nACGT\n>vOTU2\n\n", "final record has no sequence"),
    ],
)
def test_invalid_reference_preserves_existing_destination(tmp_path, text, message):
    genomes = tmp_path / "reference.fasta"
    genomes.write_text(text, encoding="utf-8")
    destination = tmp_path / "cohort_state.json"
    original = b"previous cohort evidence\n"
    destination.write_bytes(original)

    with pytest.raises(ValueError, match=message):
        cohort_state.write_cohort_state(genomes, destination)

    assert destination.read_bytes() == original


def test_missing_reference_preserves_existing_destination(tmp_path):
    destination = tmp_path / "cohort_state.json"
    original = b"previous cohort evidence\n"
    destination.write_bytes(original)

    with pytest.raises(ValueError, match="missing Galah reference"):
        cohort_state.write_cohort_state(
            tmp_path / "missing.fasta",
            destination,
        )

    assert destination.read_bytes() == original


def test_destination_cannot_overwrite_reference(tmp_path):
    genomes = tmp_path / "reference.fasta"
    genomes.write_text(">vOTU1\nACGT\n", encoding="utf-8")
    original = genomes.read_bytes()

    with pytest.raises(
        ValueError,
        match="destination overlaps reference input",
    ):
        cohort_state.write_cohort_state(genomes, genomes)

    assert genomes.read_bytes() == original


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("schema_version", "2.0"),
        ("genome_count", -1),
        ("genome_count", True),
        ("genome_count", 2.0),
        ("genome_count", "2"),
        ("genome_count", None),
        ("state", "empty"),
        ("state", "unknown"),
    ],
)
def test_reader_rejects_invalid_contract(tmp_path, key, value):
    document = _document(tmp_path / "reference.fasta")
    document[key] = value
    path = _write_document(tmp_path / "cohort.json", document)

    with pytest.raises(ValueError, match="invalid cohort-state contract"):
        cohort_state.read_cohort_state(path)


def test_reader_rejects_zero_count_with_nonempty_state(tmp_path):
    document = _document(tmp_path / "reference.fasta", count=0)
    document["state"] = "nonempty"
    path = _write_document(tmp_path / "cohort.json", document)

    with pytest.raises(ValueError, match="invalid cohort-state contract"):
        cohort_state.read_cohort_state(path)


@pytest.mark.parametrize(
    "inputs",
    [
        None,
        [],
        {},
        {"genomes": None},
        {"genomes": 42},
        {"genomes": ""},
    ],
)
def test_reader_requires_reference_identity(tmp_path, inputs):
    document = _document(tmp_path / "reference.fasta")
    document["inputs"] = inputs
    path = _write_document(tmp_path / "cohort.json", document)

    with pytest.raises(ValueError, match="missing reference identity"):
        cohort_state.read_cohort_state(path)


@pytest.mark.parametrize("document", [None, [], "not an object", 42])
def test_reader_requires_object(tmp_path, document):
    path = _write_document(tmp_path / "cohort.json", document)

    with pytest.raises(ValueError, match="expected cohort-state object"):
        cohort_state.read_cohort_state(path)


def test_reader_rejects_malformed_json(tmp_path):
    path = tmp_path / "cohort.json"
    path.write_text("{invalid JSON", encoding="utf-8")

    with pytest.raises(json.JSONDecodeError):
        cohort_state.read_cohort_state(path)


def test_reader_does_not_inspect_reference(tmp_path):
    # Reading the scheduling record must not rediscover or reverify results.
    missing_reference = tmp_path / "not_present.fasta"
    document = _document(missing_reference)
    path = _write_document(tmp_path / "cohort.json", document)

    assert cohort_state.read_cohort_state(path) == document
    assert not missing_reference.exists()
