"""Run inStrain profiling in owned scratch and publish its native collection.

Native attributes.tsv is retained unchanged, including recorded paths.
No per-sample provenance is generated. Failed scratch is retained.
Publication assumes no concurrent writers for the same destination.
"""

import argparse
import json
import os
import shutil
import subprocess
from pathlib import Path

from publish_mapping import validate_protected_inputs
from run_mapping_index import check_directory, contains, publish_directory


REQUIRED_FILES = (
    "raw_data/attributes.tsv",
    "raw_data/_README.txt",
)


def validate_geometry(workdir, destination, inputs):
    for path in (workdir, destination, *inputs):
        if ".." in path.parts:
            raise ValueError("path traversal is unsupported: {}".format(path))

    check_directory(workdir)
    check_directory(destination)

    work = workdir.resolve()
    retained = destination.resolve()
    if contains(work, retained) or contains(retained, work):
        raise ValueError("profile destination overlaps execution scratch")

    validate_protected_inputs(workdir, [destination], inputs)


def profile_files(native):
    """Inventory regular native files without retaining scratch symlinks."""
    check_directory(native)
    files = []

    for root, directories, names in os.walk(native, followlinks=False):
        root = Path(root)

        for name in directories:
            path = root / name
            if path.is_symlink():
                raise ValueError(
                    "profile directory symlink is unsupported: {}".format(path)
                )

        for name in names:
            path = root / name
            if path.is_symlink() or not path.is_file():
                raise ValueError(
                    "expected regular profile file: {}".format(path)
                )

            relative = path.relative_to(native).as_posix()
            if path.name == ".snakemake_timestamp":
                path.unlink()
                continue

            if relative == "inventory.json":
                raise ValueError("native profile contains reserved inventory.json")

            files.append(path)

    return sorted(files, key=lambda path: path.relative_to(native).as_posix())


def validate_profile(native, sample):
    # These checks establish a publication structure, not biological validity
    # or native profile reload compatibility.
    for relative in REQUIRED_FILES:
        path = native / relative
        if path.is_symlink() or not path.is_file() or path.stat().st_size == 0:
            raise ValueError(
                "missing or empty required profile file: {}".format(path)
            )

    output = native / "output"
    raw_data = native / "raw_data"
    for directory in (output, raw_data):
        check_directory(directory)
        if not directory.is_dir():
            raise ValueError(
                "missing profile directory: {}".format(directory)
            )

    # Require the central mapping export, but do not require optional SNV,
    # linkage, genome, or figure outputs for every successful profile.
    mapping_info = output / "{}_mapping_info.tsv".format(sample)
    if (
        mapping_info.is_symlink()
        or not mapping_info.is_file()
        or mapping_info.stat().st_size == 0
    ):
        raise ValueError(
            "missing or empty profile mapping export: {}".format(mapping_info)
        )


def run(args):
    if (
        not args.sample
        or args.sample in {".", ".."}
        or "/" in args.sample
        or "\\" in args.sample
        or any(ord(character) < 32 for character in args.sample)
    ):
        raise ValueError("invalid profile sample")
    if args.threads < 1:
        raise ValueError("threads must be positive")

    # Check lexical traversal before converting paths.
    for path in (args.workdir, args.destination, args.bam, args.genomes):
        if ".." in path.parts:
            raise ValueError("path traversal is unsupported: {}".format(path))

    workdir = args.workdir.absolute()
    destination = args.destination.absolute()
    bam = args.bam.absolute()
    genomes = args.genomes.absolute()
    inputs = [bam, genomes]

    validate_geometry(workdir, destination, inputs)
    for path in inputs:
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError("missing or empty profile input: {}".format(path))

    if workdir.exists():
        shutil.rmtree(workdir)
    workdir.mkdir(parents=True)

    # inStrain uses this basename when naming native exports.
    native = workdir / args.sample
    command = [
        "inStrain",
        "profile",
        str(bam),
        str(genomes),
        "-o",
        str(native),
        "-p",
        str(args.threads),
    ]

    print("[inStrain profile] scratch={}".format(workdir), flush=True)
    subprocess.run(command, check=True)

    validate_profile(native, args.sample)
    files = profile_files(native)

    # File inventory only: no execution receipt or per-sample provenance.
    # The inventory describes native files and intentionally excludes itself.
    inventory = {
        "schema_version": "1.0",
        "files": [
            {
                "path": path.relative_to(native).as_posix(),
                "size_bytes": path.stat().st_size,
            }
            for path in files
        ],
    }
    (native / "inventory.json").write_text(
        json.dumps(inventory, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )

    # Native metadata, including attributes.tsv, remains unchanged.
    validate_geometry(workdir, destination, inputs)
    publish_directory(native, destination)

    # No finally cleanup: execution and publication failures retain scratch.
    shutil.rmtree(workdir)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("workdir", "destination", "bam", "genomes"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--threads", type=int, required=True)
    run(parser.parse_args())


if __name__ == "__main__":
    main()
