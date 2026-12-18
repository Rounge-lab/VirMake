import pytest

from virmake.workflow.scripts.publish_genomad import publish_genomad


@pytest.mark.parametrize(
    "prefix",
    ["A_contigs", "arbitrary supplied assembly"],
)
@pytest.mark.parametrize("contents", [b"", b">virus\nACGT\n"])
def test_publishes_basename_derived_outputs(tmp_path, prefix, contents):
    work = tmp_path / "work"
    source_summary = work / f"{prefix}_summary"
    source_summary.mkdir(parents=True)

    source_fasta = source_summary / f"{prefix}_virus.fna"
    source_table = source_summary / f"{prefix}_virus_summary.tsv"
    source_fasta.write_bytes(contents)
    source_table.write_text("seq_name\tlength\n", encoding="utf-8")

    fasta = tmp_path / "published/viruses.fasta"
    summary = tmp_path / "published/summary"

    publish_genomad(
        workdir=work,
        fasta=fasta,
        summary=summary,
    )

    assert fasta.read_bytes() == contents
    assert (summary / "virus_summary.tsv").read_bytes() == source_table.read_bytes()

    # The viral FASTA is retained only at its canonical destination.
    assert not (summary / "virus.fna").exists()
    assert not (summary / f"{prefix}_virus.fna").exists()
    assert not (summary / f"{prefix}_virus_summary.tsv").exists()

    # Publication does not modify its sources.
    assert source_fasta.read_bytes() == contents


def test_ambiguous_summaries_do_not_publish(tmp_path):
    work = tmp_path / "work"
    for prefix in ("first", "second"):
        source_summary = work / f"{prefix}_summary"
        source_summary.mkdir(parents=True)
        (source_summary / f"{prefix}_virus_summary.tsv").write_text("header\n")
        (source_summary / f"{prefix}_virus.fna").write_text("")

    fasta = tmp_path / "viruses.fasta"
    summary = tmp_path / "published_summary"

    with pytest.raises(ValueError, match="expected one"):
        publish_genomad(
            workdir=work,
            fasta=fasta,
            summary=summary,
        )

    assert not fasta.exists()
    assert not summary.exists()
