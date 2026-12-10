#!/usr/bin/env python3
"""Filter HA records and create reproducible subtype/season/passage strata."""

from __future__ import annotations

import argparse
import csv
import random
import re
from collections import defaultdict
from pathlib import Path

from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = ROOT / "data" / "raw"
SELECTED_DIR = ROOT / "data" / "selected"
MINIMUM_METADATA_COLUMNS = [
    "id",
    "accession",
    "isolate_identifier",
    "strain",
    "subtype",
    "lineage",
    "collection_date",
    "season",
    "host",
    "passage_type",
    "passage_history",
    "passage_number",
    "vaccine_seed_status",
    "source",
    "publication",
    "passage",
    "country",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Select sequences stratified by subtype, season, and passage type."
    )
    parser.add_argument("--n-per-stratum", type=int, default=10)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--min-length", type=int, default=566)
    parser.add_argument("--input-dir", type=Path, default=RAW_DIR, help="Directory with per-season FASTA files")
    parser.add_argument("--output-dir", type=Path, default=SELECTED_DIR, help="Directory for selected sequences")
    return parser.parse_args()


def iter_raw_files(input_dir: Path) -> list[Path]:
    return sorted(path for path in input_dir.glob("*.faa") if not path.name.startswith("selected_"))


def _read_metadata(path: Path) -> dict[str, dict[str, str]]:
    if not path.exists():
        return {}
    with path.open(newline="", encoding="utf-8") as handle:
        rows = csv.DictReader(handle)
        if not rows.fieldnames:
            raise ValueError(f"Metadata file has no header: {path}")
        metadata: dict[str, dict[str, str]] = {}
        for row in rows:
            record_id = (row.get("id") or row.get("accession") or "").strip()
            if not record_id:
                raise ValueError(f"Metadata row has no id or accession in {path}")
            if record_id in metadata:
                raise ValueError(f"Duplicate metadata identifier {record_id!r} in {path}")
            metadata[record_id] = {
                column: (row.get(column) or "").strip()
                for column in rows.fieldnames
            }
    return metadata


def _season_from_filename(path: Path) -> str:
    match = re.match(r"(\d{4}[-_]\d{2})", path.stem)
    return match.group(1).replace("-", "_") if match else "unknown"


def _metadata_row(
    record_id: str,
    raw_row: dict[str, str] | None,
    raw_path: Path,
) -> dict[str, str]:
    raw_row = raw_row or {}
    row = {column: raw_row.get(column, "") or "unknown" for column in MINIMUM_METADATA_COLUMNS}
    row["id"] = record_id
    row["accession"] = raw_row.get("accession") or raw_row.get("id") or record_id
    row["isolate_identifier"] = (
        raw_row.get("isolate_identifier")
        or raw_row.get("strain")
        or "unknown"
    )
    row["strain"] = raw_row.get("strain") or row["isolate_identifier"]
    season = raw_row.get("season") or _season_from_filename(raw_path)
    season = season.strip("[]").replace("-", "_")
    row["season"] = season or "unknown"
    row["subtype"] = raw_row.get("subtype") or "unknown"
    row["lineage"] = raw_row.get("lineage") or "unknown"
    row["passage_history"] = raw_row.get("passage_history") or raw_row.get("passage") or "unknown"
    row["passage"] = raw_row.get("passage") or row["passage_history"]
    row["passage_type"] = raw_row.get("passage_type") or "unknown"
    return row


def _eligible_records(path: Path, min_length: int) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    with path.open(encoding="utf-8") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            sequence = str(record.seq).upper()
            if len(sequence) < min_length or "X" in sequence:
                continue
            records.append((record.id, sequence))
    return records


def stratified_sample(
    records: list[tuple[str, str, dict[str, str]]],
    n_per_stratum: int,
    seed: int,
) -> list[tuple[str, str, dict[str, str]]]:
    strata: dict[tuple[str, str, str], list[tuple[str, str, dict[str, str]]]] = defaultdict(list)
    for record in records:
        record_id, _, metadata = record
        key = (
            metadata["subtype"],
            metadata["season"],
            metadata["passage_type"],
        )
        strata[key].append(record)

    selected = []
    for key in sorted(strata):
        stratum = sorted(strata[key], key=lambda record: record[0])
        rng = random.Random(f"{seed}:{'|'.join(key)}")
        selected.extend(rng.sample(stratum, min(n_per_stratum, len(stratum))))
    return selected


def _write_fasta(path: Path, records: list[tuple[str, str, dict[str, str]]]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        for record_id, sequence, _ in records:
            handle.write(f">{record_id}\n{sequence}\n")


def _write_metadata(path: Path, records: list[tuple[str, str, dict[str, str]]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=MINIMUM_METADATA_COLUMNS)
        writer.writeheader()
        writer.writerows(metadata for _, _, metadata in records)


def main() -> int:
    args = parse_args()
    if args.n_per_stratum < 1:
        raise ValueError("--n-per-stratum must be positive")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    eligible: list[tuple[str, str, dict[str, str]]] = []
    for raw_path in iter_raw_files(args.input_dir):
        metadata_path = raw_path.with_name(f"{raw_path.stem}_meta.csv")
        metadata_by_id = _read_metadata(metadata_path)
        for record_id, sequence in _eligible_records(raw_path, args.min_length):
            metadata = _metadata_row(record_id, metadata_by_id.get(record_id), raw_path)
            eligible.append((record_id, sequence, metadata))

    if not eligible:
        raise ValueError("No eligible HA sequences were found after applying the length and ambiguity filters.")

    eligible.sort(key=lambda record: (record[2]["subtype"], record[2]["season"], record[0]))
    selected = stratified_sample(eligible, args.n_per_stratum, args.seed)
    selected.sort(key=lambda record: (record[2]["subtype"], record[2]["season"], record[0]))

    _write_fasta(args.output_dir / "eligible_sequences.faa", eligible)
    _write_metadata(args.output_dir / "eligible_meta.csv", eligible)
    _write_metadata(args.output_dir / "selected_meta.csv", selected)

    selected_groups: dict[tuple[str, str], list[tuple[str, str, dict[str, str]]]] = defaultdict(list)
    for record in selected:
        metadata = record[2]
        subtype_slug = re.sub(r"[^a-z0-9]+", "_", metadata["subtype"].lower()).strip("_")
        season_slug = metadata["season"].replace("-", "_")
        selected_groups[(subtype_slug or "unknown", season_slug)].append(record)

    for (subtype_slug, season), group in sorted(selected_groups.items()):
        output_path = args.output_dir / f"selected_{season}_{subtype_slug}.faa"
        _write_fasta(output_path, group)

    print(f"Eligible records: {len(eligible)}")
    print(f"Selected records: {len(selected)} across {len(selected_groups)} subtype-season groups")
    print(f"Wrote complete eligible records and metadata to {args.output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
