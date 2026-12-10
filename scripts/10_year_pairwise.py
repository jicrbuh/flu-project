#!/usr/bin/env python3
"""Summarize within- and between-season HA distances for selected sequences."""

from __future__ import annotations

import argparse
import csv
import statistics
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from typing import Any

from Bio import AlignIO
from Bio.Align import MultipleSeqAlignment

ROOT = Path(__file__).resolve().parents[1]
STANDARD_AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")
ALLOWED_ALIGNMENT_CHARACTERS = STANDARD_AMINO_ACIDS | set("XBZJUO-")
REQUIRED_METADATA_COLUMNS = {"id", "season", "strain"}

PAIR_COLUMNS = [
    "season_a",
    "season_b",
    "sequence_id_a",
    "strain_a",
    "country_a",
    "sequence_id_b",
    "strain_b",
    "country_b",
    "comparable_positions",
    "identical_positions",
    "substitutions",
    "insertions_in_b",
    "deletions_in_b",
    "terminal_uncovered_residues_a",
    "terminal_uncovered_residues_b",
    "identity_percent",
]

SUMMARY_COLUMNS = [
    "season_a",
    "season_b",
    "comparison_type",
    "sequences_a",
    "sequences_b",
    "sequence_pairs",
    "mean_substitutions",
    "median_substitutions",
    "sd_substitutions",
    "min_substitutions",
    "max_substitutions",
    "mean_identity_percent",
    "min_identity_percent",
    "max_identity_percent",
    "mean_comparable_positions",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Summarize pairwise HA distances within and between seasons."
    )
    parser.add_argument(
        "--alignment",
        type=Path,
        default=ROOT / "results" / "aln.faa",
        help="Multiple-sequence alignment produced by the seasonal workflow.",
    )
    parser.add_argument(
        "--metadata",
        type=Path,
        default=ROOT / "data" / "selected" / "selected_meta.csv",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=ROOT / "results" / "year_comparison",
    )
    return parser.parse_args()


def load_metadata(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError("Metadata file is missing its header row.")
        missing_columns = REQUIRED_METADATA_COLUMNS - set(reader.fieldnames)
        if missing_columns:
            raise ValueError(
                f"Metadata file is missing columns: {', '.join(sorted(missing_columns))}"
            )
        rows = [
            {key: (value or "").strip() for key, value in row.items() if key is not None}
            for row in reader
        ]

    if not rows:
        raise ValueError("Metadata file contains no sequences.")

    sequence_ids = [row["id"] for row in rows]
    if any(not sequence_id for sequence_id in sequence_ids):
        raise ValueError("Metadata field 'id' must not be empty.")
    if len(sequence_ids) != len(set(sequence_ids)):
        raise ValueError("Metadata contains duplicate sequence IDs.")
    for row in rows:
        if not row.get("season") or not row.get("strain"):
            raise ValueError("Metadata fields 'season' and 'strain' must not be empty.")
    return rows


def compare_aligned_pair(sequence_a: str, sequence_b: str) -> dict[str, int | float]:
    if len(sequence_a) != len(sequence_b):
        raise ValueError("Aligned sequences must have the same number of columns.")
    sequence_a = sequence_a.upper()
    sequence_b = sequence_b.upper()
    invalid_characters = (set(sequence_a) | set(sequence_b)) - ALLOWED_ALIGNMENT_CHARACTERS
    if invalid_characters:
        raise ValueError(
            f"Alignment contains unsupported characters: {', '.join(sorted(invalid_characters))}"
        )

    shared_columns = [
        column
        for column, (amino_acid_a, amino_acid_b) in enumerate(zip(sequence_a, sequence_b))
        if amino_acid_a != "-" and amino_acid_b != "-"
    ]
    if not shared_columns:
        raise ValueError("The sequences have no shared, gap-free alignment region.")
    first_shared_column = shared_columns[0]
    last_shared_column = shared_columns[-1]
    terminal_uncovered_a = sum(
        sequence_a[column] != "-"
        for column in range(len(sequence_a))
        if column < first_shared_column or column > last_shared_column
    )
    terminal_uncovered_b = sum(
        sequence_b[column] != "-"
        for column in range(len(sequence_b))
        if column < first_shared_column or column > last_shared_column
    )

    comparable_positions = 0
    identical_positions = 0
    substitutions = 0
    insertions_in_b = 0
    deletions_in_b = 0
    for column, (amino_acid_a, amino_acid_b) in enumerate(zip(sequence_a, sequence_b)):
        if column < first_shared_column or column > last_shared_column:
            continue
        if amino_acid_a == "-":
            insertions_in_b += 1
        elif amino_acid_b == "-":
            deletions_in_b += 1
        elif (
            amino_acid_a in STANDARD_AMINO_ACIDS
            and amino_acid_b in STANDARD_AMINO_ACIDS
        ):
            comparable_positions += 1
            if amino_acid_a == amino_acid_b:
                identical_positions += 1
            else:
                substitutions += 1

    if comparable_positions == 0:
        raise ValueError("No unambiguous, gap-free amino-acid positions can be compared.")
    return {
        "comparable_positions": comparable_positions,
        "identical_positions": identical_positions,
        "substitutions": substitutions,
        "insertions_in_b": insertions_in_b,
        "deletions_in_b": deletions_in_b,
        "terminal_uncovered_residues_a": terminal_uncovered_a,
        "terminal_uncovered_residues_b": terminal_uncovered_b,
        "identity_percent": round(100 * identical_positions / comparable_positions, 3),
    }


def season_start_year(season: str) -> int:
    try:
        return int(season.split("_", maxsplit=1)[0])
    except ValueError as error:
        raise ValueError(f"Season must begin with a four-digit year: {season}") from error


def analyze_year_pairs(
    alignment: MultipleSeqAlignment,
    metadata_rows: list[dict[str, str]],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[str]]:
    records = {record.id: str(record.seq).upper() for record in alignment}
    if len(records) != len(alignment):
        raise ValueError("Alignment sequence IDs must be unique.")

    metadata_by_id = {row["id"]: row for row in metadata_rows}
    missing_ids = set(metadata_by_id) - set(records)
    if missing_ids:
        raise ValueError(
            f"Alignment is missing metadata sequence IDs: {', '.join(sorted(missing_ids))}"
        )

    seasons = sorted(
        {row["season"] for row in metadata_rows},
        key=lambda season: (season_start_year(season), season),
    )
    season_rank = {season: index for index, season in enumerate(seasons)}
    ordered_ids = sorted(
        metadata_by_id,
        key=lambda sequence_id: (
            season_rank[metadata_by_id[sequence_id]["season"]],
            sequence_id,
        ),
    )

    pair_rows = []
    grouped_pairs: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    sequence_counts = Counter(row["season"] for row in metadata_rows)
    for sequence_id_a, sequence_id_b in combinations(ordered_ids, 2):
        metadata_a = metadata_by_id[sequence_id_a]
        metadata_b = metadata_by_id[sequence_id_b]
        season_a = metadata_a["season"]
        season_b = metadata_b["season"]
        metrics = compare_aligned_pair(records[sequence_id_a], records[sequence_id_b])
        pair = {
            "season_a": season_a,
            "season_b": season_b,
            "sequence_id_a": sequence_id_a,
            "strain_a": metadata_a["strain"],
            "country_a": metadata_a.get("country", ""),
            "sequence_id_b": sequence_id_b,
            "strain_b": metadata_b["strain"],
            "country_b": metadata_b.get("country", ""),
            **metrics,
        }
        pair_rows.append(pair)
        grouped_pairs[(season_a, season_b)].append(pair)

    summary_rows = []
    for (season_a, season_b), pairs in grouped_pairs.items():
        substitutions = [int(pair["substitutions"]) for pair in pairs]
        identities = [float(pair["identity_percent"]) for pair in pairs]
        comparable = [int(pair["comparable_positions"]) for pair in pairs]
        summary_rows.append(
            {
                "season_a": season_a,
                "season_b": season_b,
                "comparison_type": "within_season" if season_a == season_b else "between_seasons",
                "sequences_a": sequence_counts[season_a],
                "sequences_b": sequence_counts[season_b],
                "sequence_pairs": len(pairs),
                "mean_substitutions": round(statistics.mean(substitutions), 3),
                "median_substitutions": statistics.median(substitutions),
                "sd_substitutions": (
                    round(statistics.stdev(substitutions), 3) if len(substitutions) > 1 else ""
                ),
                "min_substitutions": min(substitutions),
                "max_substitutions": max(substitutions),
                "mean_identity_percent": round(statistics.mean(identities), 3),
                "min_identity_percent": min(identities),
                "max_identity_percent": max(identities),
                "mean_comparable_positions": round(statistics.mean(comparable), 1),
            }
        )
    summary_rows.sort(
        key=lambda row: (
            season_rank[row["season_a"]],
            season_rank[row["season_b"]],
        )
    )
    return pair_rows, summary_rows, seasons


def make_metric_matrix(
    summary_rows: list[dict[str, Any]],
    seasons: list[str],
    metric: str,
) -> list[dict[str, Any]]:
    group_labels = {season: f"seasonal_isolate_{season}" for season in seasons}
    season_rank = {season: index for index, season in enumerate(seasons)}
    summaries = {
        (row["season_a"], row["season_b"]): row[metric]
        for row in summary_rows
    }
    matrix_rows = []
    for season_a in seasons:
        row: dict[str, Any] = {"sequence_group": group_labels[season_a]}
        for season_b in seasons:
            key = (
                (season_a, season_b)
                if season_rank[season_a] <= season_rank[season_b]
                else (season_b, season_a)
            )
            row[group_labels[season_b]] = summaries.get(key, "")
        matrix_rows.append(row)
    return matrix_rows


def write_csv(path: Path, columns: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    args = parse_args()
    if not args.alignment.exists():
        raise FileNotFoundError(f"Alignment file not found: {args.alignment}")
    if not args.metadata.exists():
        raise FileNotFoundError(f"Metadata file not found: {args.metadata}")

    alignment = AlignIO.read(str(args.alignment), "fasta")
    metadata_rows = load_metadata(args.metadata)
    pair_rows, summary_rows, seasons = analyze_year_pairs(alignment, metadata_rows)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    write_csv(args.output_dir / "sequence_pairwise_distances.csv", PAIR_COLUMNS, pair_rows)
    write_csv(args.output_dir / "season_pair_summary.csv", SUMMARY_COLUMNS, summary_rows)
    for metric, filename in (
        ("mean_substitutions", "mean_substitution_matrix.csv"),
        ("mean_identity_percent", "mean_identity_matrix.csv"),
    ):
        matrix_rows = make_metric_matrix(summary_rows, seasons, metric)
        write_csv(
            args.output_dir / filename,
            [
                "sequence_group",
                *(f"seasonal_isolate_{season}" for season in seasons),
            ],
            matrix_rows,
        )

    print(f"Wrote {len(pair_rows)} sequence pairs across {len(seasons)} seasons.")
    print(f"Wrote year-pair summaries and matrices to {args.output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
