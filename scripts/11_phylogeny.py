#!/usr/bin/env python3
"""Build a neighbor-joining HA tree from the selected, aligned sequences."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from Bio import AlignIO, Phylo
from Bio.Phylo.Newick import Clade, Tree
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

ROOT = Path(__file__).resolve().parents[1]
UNAMBIGUOUS_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
TREE_METADATA_COLUMNS = [
    "id",
    "subtype",
    "lineage",
    "season",
    "passage_type",
    "passage_history",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build a descriptive HA neighbor-joining tree.")
    parser.add_argument("--alignment", type=Path, default=ROOT / "results" / "aln.faa")
    parser.add_argument("--meta", type=Path, default=ROOT / "data" / "selected" / "selected_meta.csv")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results")
    return parser.parse_args()


def pairwise_distance(first: str, second: str) -> float:
    comparable = [
        (aa1, aa2)
        for aa1, aa2 in zip(first.upper(), second.upper())
        if aa1 in UNAMBIGUOUS_AMINO_ACIDS and aa2 in UNAMBIGUOUS_AMINO_ACIDS
    ]
    if not comparable:
        raise ValueError("A sequence pair has no shared unambiguous amino-acid positions.")
    matches = sum(aa1 == aa2 for aa1, aa2 in comparable)
    return 1.0 - matches / len(comparable)


def build_tree(records: list[tuple[str, str]]) -> Tree:
    names = [name for name, _ in records]
    if len(names) != len(set(names)):
        raise ValueError("Alignment contains duplicate sequence identifiers.")
    if not records:
        raise ValueError("No metadata-listed sequences are available for the phylogeny.")
    if len(records) == 1:
        return Tree(root=Clade(name=names[0]), rooted=False)

    lower_triangle = [[0.0]]
    for index in range(1, len(records)):
        sequence = records[index][1]
        row = [
            pairwise_distance(sequence, records[previous][1])
            for previous in range(index)
        ]
        row.append(0.0)
        lower_triangle.append(row)
    matrix = DistanceMatrix(names, lower_triangle)
    return DistanceTreeConstructor().nj(matrix)


def main() -> int:
    args = parse_args()
    if not args.alignment.exists():
        raise FileNotFoundError(f"Alignment file not found: {args.alignment}")
    if not args.meta.exists():
        raise FileNotFoundError(f"Metadata file not found: {args.meta}")

    alignment = AlignIO.read(str(args.alignment), "fasta")
    with args.meta.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or "id" not in reader.fieldnames:
            raise ValueError("Metadata must include an id column.")
        metadata = list(reader)
    identifiers = [row["id"] for row in metadata]
    if len(identifiers) != len(set(identifiers)):
        raise ValueError("Selected metadata contains duplicate sequence identifiers.")

    aligned_by_id = {record.id: str(record.seq) for record in alignment}
    missing = set(identifiers) - set(aligned_by_id)
    if missing:
        raise ValueError(f"Selected metadata sequences are absent from the alignment: {sorted(missing)}")

    records = [(identifier, aligned_by_id[identifier]) for identifier in identifiers]
    tree = build_tree(records)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    tree_path = args.output_dir / "phylogeny.nwk"
    Phylo.write(tree, str(tree_path), "newick")

    metadata_path = args.output_dir / "phylogeny_metadata.csv"
    with metadata_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=TREE_METADATA_COLUMNS)
        writer.writeheader()
        for row in metadata:
            writer.writerow(
                {
                    "id": row["id"],
                    **{
                        column: row.get(column, "") or "unknown"
                        for column in TREE_METADATA_COLUMNS
                        if column != "id"
                    },
                }
            )

    print(f"Wrote neighbor-joining tree to {tree_path}")
    print(f"Wrote tree tip metadata to {metadata_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
