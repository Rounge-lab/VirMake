"""Extract BED4 regions without writing indexes beside the input FASTA."""

import argparse
import os
import tempfile
from collections import defaultdict
from pathlib import Path


def extract_viral_regions(
    fasta: str | Path,
    bed: str | Path,
    destination: str | Path,
) -> None:
    """Extract zero-based, half-open BED intervals in BED row order.

    Input files are read-only. Duplicate regions are preserved.
    Invalid regions fail without replacing an existing destination.
    """
    regions = []
    by_contig = defaultdict(list)

    with Path(bed).open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip():
                continue

            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 4:
                raise ValueError(f"BED line {line_number}: expected four columns")

            contig, start_text, end_text, name = fields
            try:
                start, end = int(start_text), int(end_text)
            except ValueError as exc:
                raise ValueError(
                    f"BED line {line_number}: coordinates must be integers"
                ) from exc

            if not contig or not name or any(c.isspace() for c in name):
                raise ValueError(
                    f"BED line {line_number}: invalid contig or region name"
                )
            if start < 0 or end <= start:
                raise ValueError(
                    f"BED line {line_number}: invalid interval [{start}, {end})"
                )

            index = len(regions)
            regions.append((contig, start, end, name))
            by_contig[contig].append(index)

    extracted = {}
    seen = set()

    def finish_record(contig, chunks):
        if contig not in by_contig:
            return
        if contig in seen:
            raise ValueError(f"duplicate requested FASTA identifier: {contig!r}")
        seen.add(contig)

        sequence = "".join(chunks)
        for index in by_contig[contig]:
            _, start, end, _ = regions[index]
            if end > len(sequence):
                raise ValueError(
                    f"region exceeds contig {contig!r}: "
                    f"end {end}, length {len(sequence)}"
                )
            extracted[index] = sequence[start:end]

    # Keep only one requested contig's full sequence in memory at a time,
    # plus the extracted regions needed to preserve BED order.
    if regions:
        contig = None
        chunks = []
        with Path(fasta).open(encoding="utf-8") as handle:
            for line_number, line in enumerate(handle, 1):
                text = line.strip()
                if not text:
                    continue
                if text.startswith(">"):
                    finish_record(contig, chunks)
                    tokens = text[1:].split()
                    if not tokens:
                        raise ValueError(
                            f"FASTA line {line_number}: empty identifier"
                        )
                    contig = tokens[0]
                    chunks = []
                else:
                    if contig is None:
                        raise ValueError(
                            f"FASTA line {line_number}: sequence before header"
                        )
                    if contig in by_contig:
                        chunks.append("".join(text.split()))
            finish_record(contig, chunks)

        missing = set(by_contig) - seen
        if missing:
            raise ValueError(
                f"BED contigs missing from FASTA: {', '.join(sorted(missing))}"
            )

    target = Path(destination)
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            newline="\n",
            dir=target.parent,
            prefix=f".{target.name}.",
            delete=False,
        ) as handle:
            temporary = Path(handle.name)
            for index, (_, _, _, name) in enumerate(regions):
                handle.write(f">{name}\n{extracted[index]}\n")

        os.replace(temporary, target)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--bed", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    extract_viral_regions(args.fasta, args.bed, args.output)


if __name__ == "__main__":
    main()
