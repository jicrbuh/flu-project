#!/usr/bin/env python3
"""Compare all wild-type and vaccine-product HA sequences within manifest groups."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import Any

from Bio import AlignIO
from Bio.Align import MultipleSeqAlignment

STANDARD_AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")
AMBIGUOUS_AMINO_ACIDS = set("XBZJUO")
ALLOWED_ALIGNMENT_CHARACTERS = STANDARD_AMINO_ACIDS | AMBIGUOUS_AMINO_ACIDS | {"-"}

REQUIRED_MANIFEST_COLUMNS = {
    "sequence_id",
    "comparison_group",
    "sequence_role",
    "season",
    "subtype",
    "platform",
    "source",
}

SUMMARY_COLUMNS = [
    "comparison_group",
    "subtype",
    "wild_type_id",
    "wild_type_season",
    "wild_type_accession",
    "wild_type_platform",
    "wild_type_source",
    "vaccine_id",
    "vaccine_season",
    "vaccine_accession",
    "vaccine_platform",
    "vaccine_source",
    "wild_type_length",
    "vaccine_length",
    "aligned_columns",
    "shared_core_columns",
    "wild_type_uncovered_terminal_residues",
    "vaccine_uncovered_terminal_residues",
    "comparable_positions",
    "identical_positions",
    "substitutions",
    "insertions_in_vaccine",
    "deletions_in_vaccine",
    "ambiguous_differences",
    "ambiguous_pairwise_columns",
    "sequence_identity_percent",
]

DIFFERENCE_COLUMNS = [
    "comparison_group",
    "subtype",
    "wild_type_id",
    "wild_type_accession",
    "vaccine_id",
    "vaccine_accession",
    "alignment_column",
    "wild_type_position",
    "wild_type_mature_position",
    "vaccine_position",
    "wild_type_aa",
    "vaccine_aa",
    "change_type",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Compare all wild-type and vaccine-product HA sequences within groups."
    )
    parser.add_argument("--alignment", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--signal-peptide-length", type=int, default=17)
    parser.add_argument("--summary-output", type=Path, default=Path("pairwise_summary.csv"))
    parser.add_argument("--differences-output", type=Path, default=Path("site_differences.csv"))
    return parser.parse_args()


def load_manifest(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError("Manifest is missing its header row.")
        missing_columns = REQUIRED_MANIFEST_COLUMNS - set(reader.fieldnames)
        if missing_columns:
            raise ValueError(f"Manifest is missing columns: {', '.join(sorted(missing_columns))}")
        rows = [
            {key: (value or "").strip() for key, value in row.items() if key is not None}
            for row in reader
        ]

    if not rows:
        raise ValueError("Manifest must contain at least one wild-type and one vaccine sequence.")

    seen_ids = set()
    groups: dict[tuple[str, str], set[str]] = {}
    for row in rows:
        for field in REQUIRED_MANIFEST_COLUMNS:
            if not row.get(field):
                raise ValueError(f"Manifest field '{field}' must not be empty.")
        if row["sequence_role"] not in {"wild_type", "vaccine_product"}:
            raise ValueError(
                "Manifest sequence_role must be 'wild_type' or 'vaccine_product'."
            )
        if row["sequence_id"] in seen_ids:
            raise ValueError(f"Duplicate manifest sequence_id: {row['sequence_id']}")
        seen_ids.add(row["sequence_id"])
        key = (row["comparison_group"], row["subtype"])
        groups.setdefault(key, set()).add(row["sequence_role"])

    incomplete_groups = [
        f"{group}/{subtype}"
        for (group, subtype), roles in groups.items()
        if roles != {"wild_type", "vaccine_product"}
    ]
    if incomplete_groups:
        raise ValueError(
            "Each comparison_group/subtype must contain both wild_type and vaccine_product "
            f"sequences; incomplete: {', '.join(incomplete_groups)}."
        )
    return rows


def compare_aligned_sequences(
    alignment: MultipleSeqAlignment,
    metadata: dict[str, str],
    signal_peptide_length: int = 17,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    if signal_peptide_length < 0:
        raise ValueError("Signal peptide length must be zero or greater.")
    if len(alignment) != 2:
        raise ValueError(f"Alignment must contain exactly two sequences; found {len(alignment)}.")

    records = {record.id: str(record.seq).upper() for record in alignment}
    expected_ids = {metadata["wild_type_id"], metadata["vaccine_id"]}
    if len(records) != 2 or set(records) != expected_ids:
        raise ValueError(
            "Pair alignment IDs must match wild_type_id and vaccine_id exactly."
        )

    wild_type = records[metadata["wild_type_id"]]
    vaccine = records[metadata["vaccine_id"]]
    if len(wild_type) != len(vaccine):
        raise ValueError("Aligned sequences must have the same number of columns.")
    invalid_characters = (set(wild_type) | set(vaccine)) - ALLOWED_ALIGNMENT_CHARACTERS
    if invalid_characters:
        raise ValueError(
            f"Alignment contains unsupported characters: {', '.join(sorted(invalid_characters))}"
        )

    shared_columns = [
        column
        for column, (wild_type_aa, vaccine_aa) in enumerate(zip(wild_type, vaccine))
        if wild_type_aa != "-" and vaccine_aa != "-"
    ]
    if not shared_columns:
        raise ValueError("The sequences have no shared, gap-free alignment region.")
    first_shared_column = shared_columns[0]
    last_shared_column = shared_columns[-1]
    wild_type_uncovered = sum(
        wild_type[column] != "-"
        for column in range(len(wild_type))
        if column < first_shared_column or column > last_shared_column
    )
    vaccine_uncovered = sum(
        vaccine[column] != "-"
        for column in range(len(vaccine))
        if column < first_shared_column or column > last_shared_column
    )

    wild_type_position = 0
    vaccine_position = 0
    comparable_positions = 0
    identical_positions = 0
    substitutions = 0
    insertions = 0
    deletions = 0
    ambiguous_differences = 0
    ambiguous_columns = 0
    differences = []

    for zero_based_column, (wild_type_aa, vaccine_aa) in enumerate(
        zip(wild_type, vaccine)
    ):
        if wild_type_aa != "-":
            wild_type_position += 1
        if vaccine_aa != "-":
            vaccine_position += 1
        if zero_based_column < first_shared_column or zero_based_column > last_shared_column:
            continue
        if wild_type_aa == vaccine_aa == "-":
            continue

        wild_type_number = wild_type_position if wild_type_aa != "-" else ""
        vaccine_number = vaccine_position if vaccine_aa != "-" else ""
        mature_number = (
            wild_type_position - signal_peptide_length
            if wild_type_aa != "-" and wild_type_position > signal_peptide_length
            else ""
        )

        if wild_type_aa == "-":
            change_type = "insertion_in_vaccine"
            insertions += 1
        elif vaccine_aa == "-":
            change_type = "deletion_in_vaccine"
            deletions += 1
        elif (
            wild_type_aa not in STANDARD_AMINO_ACIDS
            or vaccine_aa not in STANDARD_AMINO_ACIDS
        ):
            ambiguous_columns += 1
            if wild_type_aa == vaccine_aa:
                continue
            ambiguous_differences += 1
            change_type = "ambiguous_difference"
        else:
            comparable_positions += 1
            if wild_type_aa == vaccine_aa:
                identical_positions += 1
                continue
            substitutions += 1
            change_type = "substitution"

        differences.append(
            {
                "comparison_group": metadata["comparison_group"],
                "subtype": metadata["subtype"],
                "wild_type_id": metadata["wild_type_id"],
                "wild_type_accession": metadata.get("wild_type_accession", ""),
                "vaccine_id": metadata["vaccine_id"],
                "vaccine_accession": metadata.get("vaccine_accession", ""),
                "alignment_column": zero_based_column + 1,
                "wild_type_position": wild_type_number,
                "wild_type_mature_position": mature_number,
                "vaccine_position": vaccine_number,
                "wild_type_aa": wild_type_aa,
                "vaccine_aa": vaccine_aa,
                "change_type": change_type,
            }
        )

    if comparable_positions == 0:
        raise ValueError("No unambiguous, gap-free amino-acid positions can be compared.")

    summary = {
        "comparison_group": metadata["comparison_group"],
        "subtype": metadata["subtype"],
        "wild_type_id": metadata["wild_type_id"],
        "wild_type_season": metadata["wild_type_season"],
        "wild_type_accession": metadata.get("wild_type_accession", ""),
        "wild_type_platform": metadata["wild_type_platform"],
        "wild_type_source": metadata["wild_type_source"],
        "vaccine_id": metadata["vaccine_id"],
        "vaccine_season": metadata["vaccine_season"],
        "vaccine_accession": metadata.get("vaccine_accession", ""),
        "vaccine_platform": metadata["vaccine_platform"],
        "vaccine_source": metadata["vaccine_source"],
        "wild_type_length": len(wild_type.replace("-", "")),
        "vaccine_length": len(vaccine.replace("-", "")),
        "aligned_columns": len(wild_type),
        "shared_core_columns": len(shared_columns),
        "wild_type_uncovered_terminal_residues": wild_type_uncovered,
        "vaccine_uncovered_terminal_residues": vaccine_uncovered,
        "comparable_positions": comparable_positions,
        "identical_positions": identical_positions,
        "substitutions": substitutions,
        "insertions_in_vaccine": insertions,
        "deletions_in_vaccine": deletions,
        "ambiguous_differences": ambiguous_differences,
        "ambiguous_pairwise_columns": ambiguous_columns,
        "sequence_identity_percent": round(
            100 * identical_positions / comparable_positions, 3
        ),
    }
    return summary, differences


def compare_many_to_many(
    alignment: MultipleSeqAlignment,
    manifest_rows: list[dict[str, str]],
    signal_peptide_length: int = 17,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    records = {record.id: record for record in alignment}
    if len(records) != len(alignment):
        raise ValueError("Alignment FASTA IDs must be unique.")
    manifest_ids = {row["sequence_id"] for row in manifest_rows}
    if set(records) != manifest_ids:
        raise ValueError("Alignment FASTA IDs must match manifest sequence_id values exactly.")

    groups: dict[tuple[str, str], dict[str, list[dict[str, str]]]] = {}
    for row in manifest_rows:
        key = (row["comparison_group"], row["subtype"])
        roles = groups.setdefault(key, {"wild_type": [], "vaccine_product": []})
        if row["sequence_role"] not in roles:
            raise ValueError(
                "Manifest sequence_role must be 'wild_type' or 'vaccine_product'."
            )
        roles[row["sequence_role"]].append(row)

    summaries = []
    all_differences = []
    for (comparison_group, subtype), roles in groups.items():
        wild_types = roles["wild_type"]
        vaccine_products = roles["vaccine_product"]
        if not wild_types or not vaccine_products:
            raise ValueError(
                f"Comparison group '{comparison_group}' / '{subtype}' must contain "
                "wild_type and vaccine_product sequences."
            )

        for wild_type in wild_types:
            for vaccine in vaccine_products:
                metadata = {
                    "comparison_group": comparison_group,
                    "subtype": subtype,
                    "wild_type_id": wild_type["sequence_id"],
                    "wild_type_season": wild_type["season"],
                    "wild_type_accession": wild_type.get("accession", ""),
                    "wild_type_platform": wild_type["platform"],
                    "wild_type_source": wild_type["source"],
                    "vaccine_id": vaccine["sequence_id"],
                    "vaccine_season": vaccine["season"],
                    "vaccine_accession": vaccine.get("accession", ""),
                    "vaccine_platform": vaccine["platform"],
                    "vaccine_source": vaccine["source"],
                }
                pair_alignment = MultipleSeqAlignment(
                    [records[wild_type["sequence_id"]], records[vaccine["sequence_id"]]]
                )
                summary, differences = compare_aligned_sequences(
                    pair_alignment,
                    metadata,
                    signal_peptide_length=signal_peptide_length,
                )
                summaries.append(summary)
                all_differences.extend(differences)
    return summaries, all_differences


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
    if not args.manifest.exists():
        raise FileNotFoundError(f"Manifest file not found: {args.manifest}")

    manifest_rows = load_manifest(args.manifest)
    alignment = AlignIO.read(str(args.alignment), "fasta")
    summaries, differences = compare_many_to_many(
        alignment,
        manifest_rows,
        signal_peptide_length=args.signal_peptide_length,
    )

    write_csv(args.summary_output, SUMMARY_COLUMNS, summaries)
    write_csv(args.differences_output, DIFFERENCE_COLUMNS, differences)
    print(f"Wrote {len(summaries)} pairwise comparisons to {args.summary_output}")
    print(f"Wrote site differences to {args.differences_output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
