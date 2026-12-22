"""Publish explicitly selected identification outputs.

All sources are validated and staged before destination replacement.
Replacement is atomic per file, not across the full output set.
"""

import argparse
import os
import shutil
import tempfile
from pathlib import Path


def publish_files(pairs, required_nonempty=()):
    """Copy selected outputs without retaining links into disposable work."""
    pairs = [(Path(source), Path(target)) for source, target in pairs]
    required_nonempty = {Path(path) for path in required_nonempty}

    destinations = [target.resolve() for _, target in pairs]
    if len(destinations) != len(set(destinations)):
        raise ValueError("duplicate publication destination")

    sources = {source.resolve() for source, _ in pairs}
    if sources.intersection(destinations):
        raise ValueError("publication must not overwrite a source")

    for source, target in pairs:
        if not source.is_file():
            raise ValueError(f"missing required output: {source}")
        if source in required_nonempty and source.stat().st_size == 0:
            raise ValueError(f"empty required table: {source}")
        if target.is_symlink():
            raise ValueError(f"refusing publication over symlink: {target}")

    staged = []
    try:
        for source, target in pairs:
            target.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.NamedTemporaryFile(
                dir=target.parent,
                prefix=f".{target.name}.",
                delete=False,
            ) as handle:
                temporary = Path(handle.name)

            staged.append((temporary, target))
            shutil.copyfile(source, temporary)

        for temporary, target in staged:
            os.replace(temporary, target)
    finally:
        for temporary, _ in staged:
            temporary.unlink(missing_ok=True)


def publish_virsorter2(workdir, scores, boundary, canonical_fasta):
    root = Path(workdir)
    source_fasta = root / "final-viral-combined.fa"
    source_scores = root / "final-viral-score.tsv"
    source_boundary = root / "final-viral-boundary.tsv"

    publish_files(
        [
            (source_fasta, canonical_fasta),
            (source_scores, scores),
            (source_boundary, boundary),
        ],
        required_nonempty=[source_scores, source_boundary],
    )


def publish_checkv(workdir, summary, contamination):
    root = Path(workdir)
    source_summary = root / "quality_summary.tsv"
    source_contamination = root / "contamination.tsv"

    publish_files(
        [
            (source_summary, summary),
            (source_contamination, contamination),
        ],
        required_nonempty=[source_summary, source_contamination],
    )


def publish_virsorter_for_dram(
    workdir,
    annotations,
    dram_fasta,
    checkv_fasta,
):
    root = Path(workdir)
    source_annotations = (
        root / "for-dramv" / "viral-affi-contigs-for-dramv.tab"
    )
    source_dram_fasta = (
        root / "for-dramv" / "final-viral-combined-for-dramv.fa"
    )
    source_checkv_fasta = root / "final-viral-combined.fa"

    publish_files(
        [
            (source_annotations, annotations),
            (source_dram_fasta, dram_fasta),
            (source_checkv_fasta, checkv_fasta),
        ],
        required_nonempty=[source_annotations],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    virsorter = subparsers.add_parser("virsorter2")
    virsorter.add_argument("--workdir", required=True)
    virsorter.add_argument("--scores", required=True)
    virsorter.add_argument("--boundary", required=True)
    virsorter.add_argument("--canonical-fasta", required=True)

    checkv = subparsers.add_parser("checkv")
    checkv.add_argument("--workdir", required=True)
    checkv.add_argument("--summary", required=True)
    checkv.add_argument("--contamination", required=True)

    dram = subparsers.add_parser("virsorter-for-dram")
    dram.add_argument("--workdir", required=True)
    dram.add_argument("--annotations", required=True)
    dram.add_argument("--dram-fasta", required=True)
    dram.add_argument("--checkv-fasta", required=True)

    args = parser.parse_args()
    if args.command == "virsorter2":
        publish_virsorter2(
            args.workdir,
            args.scores,
            args.boundary,
            args.canonical_fasta,
        )

    elif args.command == "checkv":
        publish_checkv(
            args.workdir,
            args.summary,
            args.contamination,
        )

    elif args.command == "virsorter-for-dram":
        publish_virsorter_for_dram(
            args.workdir,
            args.annotations,
            args.dram_fasta,
            args.checkv_fasta,
        )


if __name__ == "__main__":
    main()
