"""Publish explicitly selected mapping outputs from owned scratch.

All files are staged before replacement. Replacement is atomic per file,
not across the output set. Failed execution/publication scratch is retained.
"""

import argparse
import gzip
import shutil
from pathlib import Path

from publish_identification import publish_files
from mapping_validation import validate_flagstat, validate_pileup


def check_ancestors(path):
    for ancestor in path.parents:
        if ancestor.is_symlink():
            raise ValueError(f"directory symlink is unsupported: {ancestor}")
        if ancestor.exists() and not ancestor.is_dir():
            raise ValueError(f"expected directory: {ancestor}")


def validate_geometry(workdir, destinations):
    check_ancestors(workdir)
    if workdir.is_symlink():
        raise ValueError(f"scratch symlink is unsupported: {workdir}")
    if workdir.exists() and not workdir.is_dir():
        raise ValueError(f"expected scratch directory: {workdir}")

    resolved_work = workdir.resolve()
    resolved_destinations = []

    for destination in destinations:
        check_ancestors(destination)
        if destination.is_symlink():
            raise ValueError(f"publication over symlink: {destination}")
        if destination.exists() and not destination.is_file():
            raise ValueError(f"expected publication file: {destination}")

        resolved = destination.resolve()
        if resolved == resolved_work or resolved_work in resolved.parents:
            raise ValueError("publication destination is inside scratch")
        resolved_destinations.append(resolved)

    if len(resolved_destinations) != len(set(resolved_destinations)):
        raise ValueError("duplicate publication destination")


def prepare(workdir, destinations, protected_inputs=()):
    """Start a clean attempt, deleting only this producer's scratch."""
    validate_geometry(workdir, destinations)
    validate_protected_inputs(workdir, destinations, protected_inputs)

    if workdir.exists():
        shutil.rmtree(workdir)
    workdir.mkdir(parents=True)


def publish(workdir, pairs, kind=None):
    pairs = [(Path(source), Path(destination)) for source, destination in pairs]
    validate_geometry(workdir, [destination for _, destination in pairs])

    resolved_work = workdir.resolve()
    for source, _ in pairs:
        check_ancestors(source)
        # Source file symlinks are permitted and materialized by publish_files.
        # The selected source pathname must belong to this scratch directory.
        if resolved_work not in source.absolute().parents:
            raise ValueError(f"source pathname is outside scratch: {source}")
        if not source.is_file() or source.stat().st_size == 0:
            raise ValueError(f"missing or empty required output: {source}")

        if source.name.endswith(".gz"):
            with gzip.open(source, "rb") as handle:
                while handle.read(1024 * 1024):
                    pass

    if kind == "flagstat":
        validate_flagstat(workdir / "flagstat.tsv")
    elif kind == "pileup":
        validate_pileup(workdir)
    publish_files(
        pairs,
        required_nonempty=[source for source, _ in pairs],
    )
    # No finally cleanup: retain scratch if validation/publication fails.
    shutil.rmtree(workdir)


def validate_protected_inputs(workdir, destinations, protected_inputs):
    """Reject cleanup/publication overlap with declared upstream inputs."""
    resolved_work = workdir.resolve()
    resolved_destinations = [Path(path).resolve() for path in destinations]

    for path in protected_inputs:
        resolved = Path(path).resolve()

        if (
            resolved == resolved_work
            or resolved_work in resolved.parents
            or resolved in resolved_work.parents
        ):
            raise ValueError(f"protected input overlaps scratch: {path}")

        for destination in resolved_destinations:
            if (
                resolved == destination
                or resolved in destination.parents
                or destination in resolved.parents
            ):
                raise ValueError(
                    f"protected input overlaps publication destination: {path}"
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=["prepare", "publish"])
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--destination", type=Path, action="append", default=[])
    parser.add_argument(
        "--pair",
        nargs=2,
        metavar=("SOURCE", "DESTINATION"),
        action="append",
        default=[],
    )
    parser.add_argument(
        "--protected-input",
        type=Path,
        nargs="+",
        default=[],
    )
    parser.add_argument("--kind", choices=["flagstat", "pileup"])
    args = parser.parse_args()

    workdir = args.workdir.absolute()
    if args.operation == "prepare":
        if args.pair or not args.destination:
            parser.error("prepare requires --destination and no --pair")
        prepare(
            workdir,
            args.destination,
            protected_inputs=args.protected_input,
        )
    else:
        if args.destination or not args.pair or args.protected_input:
            parser.error(
                "publish requires --pair and no --destination or --protected-input"
            )
        publish(workdir, args.pair, kind=args.kind)


if __name__ == "__main__":
    main()
