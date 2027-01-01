"""Split native DRAM GenBank records and summarize retained annotations.

All destinations passed here must be inside fresh producer-owned staging.
Publication and cleanup remain the responsibility of the combined runner.

Native record identifiers, sequences, features, and qualifiers are preserved.
Biopython reserializes GenBank text; byte-for-byte native formatting is not
preserved.
"""

import csv
import re
from collections import Counter, defaultdict
from pathlib import Path

from Bio import SeqIO


CATEGORY_SUFFIX = re.compile(r"-cat_\d+$")
SAFE_VOTU = re.compile(r"[A-Za-z0-9_-]+")


def canonical_votu(identifier):
    """Remove only VirSorter's terminal category suffix."""
    if not isinstance(identifier, str) or not identifier:
        raise ValueError("missing sequence identifier")

    votu = CATEGORY_SUFFIX.sub("", identifier)
    if SAFE_VOTU.fullmatch(votu) is None:
        raise ValueError(f"unsafe canonical vOTU identifier: {votu!r}")
    return votu


def read_fasta_records(path):
    """Read unique FASTA records, accepting a genuinely empty FASTA."""
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"missing regular FASTA input: {path}")

    records = {}
    for record in SeqIO.parse(path, "fasta"):
        if record.id in records:
            raise ValueError(f"{path}: duplicate FASTA ID: {record.id}")
        if len(record.seq) == 0:
            raise ValueError(f"{path}: empty FASTA record: {record.id}")
        records[record.id] = record

    if not records and path.stat().st_size != 0:
        raise ValueError(f"{path}: nonempty file contains no FASTA records")

    return records


def split_genbank(
    native_files,
    *,
    reference_fasta,
    prepared_fasta,
    destination,
):
    """Write one GenBank file per annotated representative vOTU.

    Multiple distinct native records belonging to one vOTU are retained
    together in that vOTU's file. Missing representatives are permitted.
    Unknown IDs, duplicate records, and sequence mismatches are errors.
    """
    reference = read_fasta_records(reference_fasta)
    prepared = read_fasta_records(prepared_fasta)

    for identifier in reference:
        if canonical_votu(identifier) != identifier:
            raise ValueError(
                f"reference ID is not canonical: {identifier}"
            )

    prepared_mapping = {}
    for identifier in prepared:
        votu = canonical_votu(identifier)
        if votu not in reference:
            raise ValueError(
                f"prepared sequence has unknown representative: {identifier}"
            )
        prepared_mapping[identifier] = votu

    grouped = defaultdict(list)
    source_records = []
    seen_records = set()
    feature_counts = Counter()
    cds_gene_ids = set()
    cds_features_without_gene_id = 0

    native_files = [Path(path) for path in native_files]
    if len(native_files) != len(set(native_files)):
        raise ValueError("duplicate native GenBank input paths")

    for path in sorted(native_files, key=lambda item: item.as_posix()):
        if path.is_symlink() or not path.is_file():
            raise ValueError(f"missing regular GenBank input: {path}")

        record_count = 0
        for record in SeqIO.parse(path, "genbank"):
            record_count += 1

            if record.id in seen_records:
                raise ValueError(
                    f"duplicate native GenBank record: {record.id}"
                )
            seen_records.add(record.id)

            if record.id not in prepared_mapping:
                raise ValueError(
                    f"GenBank record absent from prepared FASTA: {record.id}"
                )

            expected = prepared[record.id]
            if str(record.seq).upper() != str(expected.seq).upper():
                raise ValueError(
                    f"GenBank/prepared sequence mismatch: {record.id}"
                )

            votu = prepared_mapping[record.id]

            for feature in record.features:
                if feature.location is None:
                    raise ValueError(
                        f"{record.id}: feature lacks a location"
                    )

                for part in feature.location.parts:
                    if (
                        int(part.start) < 0
                        or int(part.end) > len(record.seq)
                        or int(part.start) > int(part.end)
                    ):
                        raise ValueError(
                            f"{record.id}: feature outside sequence bounds"
                        )

                feature_counts[feature.type] += 1

                if feature.type == "CDS":
                    genes = feature.qualifiers.get("gene", [])
                    if not genes:
                        cds_features_without_gene_id += 1
                    elif len(genes) != 1 or not genes[0]:
                        raise ValueError(
                            f"{record.id}: ambiguous CDS gene identifier"
                        )
                    elif genes[0] in cds_gene_ids:
                        raise ValueError(
                            f"duplicate CDS gene identifier: {genes[0]}"
                        )
                    else:
                        cds_gene_ids.add(genes[0])

            grouped[votu].append(record)
            source_records.append({
                "native_file": path.name,
                "native_record_id": record.id,
                "votu": votu,
                "canonical_path": f"function/DRAMv/genbank/{votu}.gbk",
            })

        if record_count == 0:
            raise ValueError(f"{path}: contains no GenBank records")

    destination = Path(destination)
    if destination.exists():
        raise ValueError(
            f"GenBank staging destination must be fresh: {destination}"
        )
    destination.mkdir(parents=True)

    for votu in sorted(grouped):
        records = sorted(grouped[votu], key=lambda record: record.id)
        path = destination / f"{votu}.gbk"
        written = SeqIO.write(records, path, "genbank")
        if written != len(records):
            raise ValueError(f"{path}: incomplete GenBank serialization")

    annotated = set(grouped)
    prepared_votus = set(prepared_mapping.values())

    summary = {
        "reference_votu_count": len(reference),
        "prepared_votu_count": len(prepared_votus),
        "annotated_votu_count": len(annotated),
        "unannotated_votu_count": len(set(reference) - annotated),
        "annotated_votu_ids": sorted(annotated),
        "unannotated_votu_ids": sorted(set(reference) - annotated),
        "annotated_record_count": len(seen_records),
        "protein_coding_gene_count": feature_counts.get("CDS", 0),
        "feature_counts": dict(sorted(feature_counts.items())),
        "cds_features_without_gene_id": cds_features_without_gene_id,
    }

    return {
        "summary": summary,
        "source_records": source_records,
        "cds_gene_ids": sorted(cds_gene_ids),
    }


def read_tsv(path, required_columns, *, indexed=False):
    """Read native TSV rows without modifying the retained file."""
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"missing regular annotation table: {path}")

    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)

        if not header or len(header) != len(set(header)):
            raise ValueError(f"{path}: missing or duplicate column names")

        if indexed:
            if header[0] != "" or any(not name for name in header[1:]):
                raise ValueError(f"{path}: invalid native indexed header")
        elif any(not name for name in header):
            raise ValueError(f"{path}: empty column name")

        if not set(required_columns).issubset(header):
            raise ValueError(f"{path}: missing required columns")

        rows = []
        for fields in reader:
            if len(fields) != len(header):
                raise ValueError(
                    f"{path}:{reader.line_num}: invalid row width"
                )
            if indexed and not fields[0]:
                raise ValueError(
                    f"{path}:{reader.line_num}: empty index"
                )
            rows.append(dict(zip(header, fields)))

    return rows


def parse_boolean(value, context):
    text = value.strip().lower()
    if text in {"true", "1"}:
        return True
    if text in {"false", "0"}:
        return False
    raise ValueError(f"{context}: invalid Boolean value: {value!r}")


def annotation_summary(
    annotations,
    amg_summary,
    *,
    annotated_votu_ids,
):
    """Count unique annotated genes and unique potential AMG genes.

    Functional categories overlap and must not be summed into a gene total.
    Empty AMG summary tables are valid.
    """
    rows = read_tsv(
        annotations,
        ["scaffold"],
        indexed=True,
    )
    annotated_votus = set(annotated_votu_ids)
    genes = set()
    gene_scaffolds = {}

    annotation_columns = {
        "ko": "ko_id",
        "viral": "viral_id",
        "pfam": "pfam_hits",
        "vogdb": "vogdb_id",
    }
    hits = {name: set() for name in annotation_columns}

    # DRAM's absent values normally serialize as empty cells. Accept common
    # explicit missing-value spellings without counting them as hits.
    missing = {"", "nan", "none", "na", "n/a"}

    for row in rows:
        gene = row[""]
        if gene in genes:
            raise ValueError(f"duplicate annotation-table gene: {gene}")
        genes.add(gene)

        scaffold = row["scaffold"]
        votu = canonical_votu(scaffold)
        if votu not in annotated_votus:
            raise ValueError(
                f"annotation gene has no published GenBank vOTU: {gene}"
            )
        gene_scaffolds[gene] = scaffold

        for category, column in annotation_columns.items():
            if column in row and row[column].strip().lower() not in missing:
                hits[category].add(gene)

    amg_rows = read_tsv(
        amg_summary,
        ["gene", "scaffold", "potential_amg"],
    )
    potential_genes = set()
    potential_votus = set()

    for row in amg_rows:
        gene = row["gene"]
        if gene not in gene_scaffolds:
            raise ValueError(
                f"AMG summary gene absent from annotations: {gene}"
            )
        if row["scaffold"] != gene_scaffolds[gene]:
            raise ValueError(f"AMG scaffold mismatch for gene: {gene}")

        if parse_boolean(
            row["potential_amg"],
            f"AMG gene {gene}",
        ):
            potential_genes.add(gene)
            potential_votus.add(canonical_votu(row["scaffold"]))

    return {
        "annotation_table_gene_count": len(genes),
        "annotation_rows": len(rows),
        "amg_summary_rows": len(amg_rows),
        "potential_amg_count": len(potential_genes),
        "votu_with_potential_amg_count": len(potential_votus),
        "functional_annotation_counts": {
            category: (
                len(hits[category])
                if not rows or annotation_columns[category] in rows[0]
                else None
            )
            for category in annotation_columns
        },
        "annotation_gene_ids": sorted(genes),
    }
