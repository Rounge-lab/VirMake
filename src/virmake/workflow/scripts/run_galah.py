"""Run Galah in job-owned scratch and publish retained, path-free results."""

import argparse
import csv
import json
import shutil
import subprocess
from pathlib import Path

from assembly_provenance import tool_record
from publish_identification import publish_files


def read_fastas(paths):
    """Read FASTAs in declared order; reject duplicate or unsafe IDs."""
    records = {}

    for filename in paths:
        path = Path(filename)
        header = None
        sequence = []

        def save():
            if header is None:
                return
            identifier = header.split()[0]
            if (
                identifier in {".", ".."}
                or "/" in identifier
                or "\\" in identifier
                or any(ord(char) < 32 for char in identifier)
            ):
                raise ValueError(f"{path}: unsafe sequence ID: {identifier!r}")
            if identifier in records:
                raise ValueError(f"duplicate sequence ID: {identifier!r}")
            joined = "".join(sequence)
            if not joined:
                raise ValueError(f"{path}: empty sequence: {identifier!r}")
            records[identifier] = (header, joined)

        with path.open(encoding="utf-8") as handle:
            for number, line in enumerate(handle, start=1):
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    save()
                    header = line[1:].strip()
                    if not header:
                        raise ValueError(f"{path}:{number}: empty FASTA header")
                    sequence = []
                else:
                    if header is None:
                        raise ValueError(
                            f"{path}:{number}: sequence before FASTA header"
                        )
                    if any(char.isspace() for char in line):
                        raise ValueError(
                            f"{path}:{number}: whitespace within sequence"
                        )
                    sequence.append(line)
        save()

    return records


def validate_quality(path, identifiers):
    """Require exactly one quality record for every extracted sequence."""
    with Path(path).open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"Bin Id", "Completeness", "Contamination"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("invalid Galah quality table header")

        seen = set()
        for row in reader:
            identifier = row["Bin Id"]
            if identifier in seen:
                raise ValueError(f"duplicate quality ID: {identifier!r}")
            seen.add(identifier)

    if seen != set(identifiers):
        raise ValueError(
            "quality/FASTA ID mismatch: "
            f"missing quality={sorted(set(identifiers) - seen)}, "
            f"missing sequence={sorted(seen - set(identifiers))}"
        )


def read_clusters(path, path_to_id, identifiers):
    """Read Galah's headerless representative-path/member-path table."""
    membership = {}
    with Path(path).open(encoding="utf-8", newline="") as handle:
        for number, row in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if len(row) != 2:
                raise ValueError(f"{path}:{number}: expected two columns")

            resolved = [str(Path(value).resolve()) for value in row]
            try:
                representative, member = [
                    path_to_id[value] for value in resolved
                ]
            except KeyError as error:
                raise ValueError(
                    f"{path}:{number}: unknown split FASTA path"
                ) from error

            if member in membership:
                raise ValueError(f"duplicate cluster member: {member!r}")
            membership[member] = representative

    if set(membership) != set(identifiers):
        raise ValueError("Galah clusters do not cover the input sequences")

    for representative in set(membership.values()):
        if membership.get(representative) != representative:
            raise ValueError(
                f"representative lacks self-membership: {representative!r}"
            )

    return membership


def write_table(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def run(args):
    work = Path(args.workdir).resolve()
    quality = Path(args.quality).resolve()
    inputs = [Path(path).resolve() for path in args.input]
    destinations = [
        Path(args.fasta).resolve(),
        Path(args.clusters).resolve(),
        Path(args.mapping).resolve(),
        Path(args.summary).resolve(),
    ]

    # A retry must never clean an upstream input or a retained destination.
    for path in inputs + [quality] + destinations:
        if path == work or path.is_relative_to(work):
            raise ValueError(f"path lies inside disposable work: {path}")
    if work == Path(work.anchor):
        raise ValueError("refusing filesystem-root work directory")
    if args.start < 0 or args.width < 1:
        raise ValueError("invalid vOTU numbering parameters")

    # Read/validate upstream files before touching execution scratch.
    records = read_fastas(inputs)
    validate_quality(quality, records)
    galah_tool = tool_record("galah", ["galah", "--version"])

    if work.exists():
        shutil.rmtree(work)
    split = work / "split"
    split.mkdir(parents=True)
    staged = work / "publication"
    staged.mkdir()

    path_to_id = {}
    for identifier, (header, sequence) in records.items():
        path = split / f"{identifier}.fna"
        path.write_text(f">{header}\n{sequence}\n", encoding="utf-8")
        path_to_id[str(path.resolve())] = identifier

    membership = {}
    if records:
        raw_clusters = work / "galah_clusters.tsv"
        subprocess.run(
            [
                "galah", "cluster",
                "--genome-fasta-directory", str(split),
                "--output-cluster-definition", str(raw_clusters),
                "--ani", str(args.ani),
                "--precluster-ani", str(args.precluster_ani),
                "--min-aligned-fraction", str(args.min_aligned_fraction),
                "--checkm-tab-table", str(quality),
                "--quality-formula", args.quality_formula,
                "--threads", str(args.threads),
            ],
            cwd=work,
            check=True,
        )
        membership = read_clusters(raw_clusters, path_to_id, records)
    else:
        print("No selected viral sequences; Galah not executed.", flush=True)

    representatives = sorted(set(membership.values()))
    suffix = "" if args.suffix == "None" else args.suffix
    names = {
        identifier: (
            args.prefix
            + str(args.start + number).zfill(args.width)
            + suffix
        )
        for number, identifier in enumerate(representatives)
    }

    if any(
        not name or any(char.isspace() for char in name)
        for name in names.values()
    ):
        raise ValueError("configured vOTU names must be nonempty FASTA IDs")

    fasta = staged / "vOTUs.fasta"
    with fasta.open("w", encoding="utf-8") as handle:
        for identifier in representatives:
            handle.write(f">{names[identifier]}\n{records[identifier][1]}\n")

    mapping = staged / "old_to_new_ids.tsv"
    write_table(
        mapping,
        ("old_id", "new_id"),
        (
            (records[identifier][0], names[identifier])
            for identifier in representatives
        ),
    )

    clusters = staged / "clusters.tsv"
    write_table(
        clusters,
        ("representative_id", "member_id", "vOTU"),
        (
            (membership[member], member, names[membership[member]])
            for member in sorted(
                membership, key=lambda member: (membership[member], member)
            )
        ),
    )

    summary = staged / "summary.json"
    summary.write_text(
        json.dumps(
            {
                "tool": galah_tool,
                "schema_version": 1,
                "status": "completed" if records else "skipped_empty",
                "input_sequence_count": len(records),
                "votu_count": len(representatives),
                "representative_order": "sequence_id_python_lexicographic",
                "parameters": {
                    "ani": args.ani,
                    "precluster_ani": args.precluster_ani,
                    "min_aligned_fraction": args.min_aligned_fraction,
                    "quality_formula": args.quality_formula,
                    "votu_prefix": args.prefix,
                    "votu_suffix": suffix,
                    "votu_start": args.start,
                    "votu_width": args.width,
                },
            },
            indent=2,
            sort_keys=True,
        ) + "\n",
        encoding="utf-8",
    )

    publish_files(
        [
            (fasta, args.fasta),
            (clusters, args.clusters),
            (mapping, args.mapping),
            (summary, args.summary),
        ],
        required_nonempty=[clusters, mapping, summary],
    )

    # Clean only after successful publication; failed scratch is preserved.
    shutil.rmtree(work)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", action="append", required=True)
    parser.add_argument("--quality", required=True)
    parser.add_argument("--workdir", required=True)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--clusters", required=True)
    parser.add_argument("--mapping", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--ani", type=float, required=True)
    parser.add_argument("--precluster-ani", type=float, required=True)
    parser.add_argument("--min-aligned-fraction", type=float, required=True)
    parser.add_argument("--quality-formula", required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--suffix", required=True)
    parser.add_argument("--start", type=int, required=True)
    parser.add_argument("--width", type=int, required=True)
    run(parser.parse_args())


if __name__ == "__main__":
    main()
