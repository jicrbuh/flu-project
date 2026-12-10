#!/usr/bin/env python3
"""Compute reference-anchored variability and per-season drift details."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from Bio import AlignIO

ROOT = Path(__file__).resolve().parents[1]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute reference-anchored variability across seasons.")
    parser.add_argument("--alignment", type=Path, default=ROOT / "results" / "aln.faa")
    parser.add_argument("--meta", type=Path, default=ROOT / "data" / "meta.csv")
    parser.add_argument("--signal-peptide-length", type=int, default=17)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results")
    return parser.parse_args()


def build_variation_summary(df: pd.DataFrame) -> pd.DataFrame:
    counts = (
        df.groupby(["subtype", "lineage", "season", "mature", "ref_aa", "aa"])["id"]
        .nunique()
        .rename("sequence_count")
        .reset_index()
    )
    totals = (
        df.groupby(["subtype", "lineage", "season", "mature"])["id"]
        .nunique()
        .rename("sequences_compared")
        .reset_index()
    )
    summary = counts.merge(
        totals,
        on=["subtype", "lineage", "season", "mature"],
        validate="many_to_one",
    )
    summary["fraction"] = summary["sequence_count"] / summary["sequences_compared"]
    return summary


def build_passage_associations(df: pd.DataFrame) -> pd.DataFrame:
    output_columns = [
        "subtype",
        "lineage",
        "season",
        "mature",
        "ref_aa",
        "alt_aa",
        "comparison_group",
        "egg_sequences",
        "egg_alt_count",
        "egg_alt_fraction",
        "comparison_sequences",
        "comparison_alt_count",
        "comparison_alt_fraction",
        "fraction_difference",
    ]
    known_passages = df[
        df["passage_type"].isin(["egg_passaged", "original", "clinical", "cell_passaged"])
    ]
    rows = []
    group_columns = ["subtype", "lineage", "season", "mature", "ref_aa"]
    for group_key, site in known_passages.groupby(group_columns, sort=True):
        egg = site[site["passage_type"] == "egg_passaged"]
        if egg.empty:
            continue
        for comparison_group in ("original", "clinical", "cell_passaged"):
            comparison = site[site["passage_type"] == comparison_group]
            if comparison.empty:
                continue
            alternate_amino_acids = sorted(
                (set(egg["aa"]) | set(comparison["aa"])) - {group_key[-1]}
            )
            for alternate in alternate_amino_acids:
                egg_count = int(egg["id"].nunique())
                comparison_count = int(comparison["id"].nunique())
                egg_alt_count = int(egg.loc[egg["aa"] == alternate, "id"].nunique())
                comparison_alt_count = int(
                    comparison.loc[comparison["aa"] == alternate, "id"].nunique()
                )
                egg_fraction = egg_alt_count / egg_count
                comparison_fraction = comparison_alt_count / comparison_count
                rows.append(
                    {
                        "subtype": group_key[0],
                        "lineage": group_key[1],
                        "season": group_key[2],
                        "mature": int(group_key[3]),
                        "ref_aa": group_key[4],
                        "alt_aa": alternate,
                        "comparison_group": comparison_group,
                        "egg_sequences": egg_count,
                        "egg_alt_count": egg_alt_count,
                        "egg_alt_fraction": egg_fraction,
                        "comparison_sequences": comparison_count,
                        "comparison_alt_count": comparison_alt_count,
                        "comparison_alt_fraction": comparison_fraction,
                        "fraction_difference": egg_fraction - comparison_fraction,
                    }
                )
    return pd.DataFrame(rows, columns=output_columns)


def main() -> int:
    args = parse_args()
    align_path = args.alignment
    meta_path = args.meta
    out_dir = args.output_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    if not align_path.exists():
        raise FileNotFoundError(f"Alignment file not found: {align_path}. Run make align first.")
    if not meta_path.exists():
        raise FileNotFoundError(f"Metadata file not found: {meta_path}. Build it with the fetch step first.")

    aln = AlignIO.read(str(align_path), "fasta")
    if len(aln) < 2:
        raise ValueError("Alignment needs a reference plus at least one sequence.")

    ref = aln[0]
    meta = pd.read_csv(meta_path).fillna("unknown").set_index("id")

    rows = []
    ref_position = 0

    for col in range(aln.get_alignment_length()):
        if ref.seq[col] == "-":
            continue
        ref_position += 1

        # compute mature peptide numbering with the same signal-peptide offset used elsewhere
        mature = ref_position - args.signal_peptide_length
        if mature < 1:
            continue

        for rec in aln[1:]:
            aa = rec.seq[col]
            if aa == "-":
                continue
            rows.append(
                {
                    "idx": ref_position,
                    "mature": mature,
                    "ref_aa": ref.seq[col],
                    "aa": aa,
                    "id": rec.id,
                }
            )

    df = pd.DataFrame(rows)
    if df.empty:
        raise ValueError("No non-gap reference-anchored variants were found.")

    df = df.join(meta, on="id")
    for column in ("subtype", "lineage", "season", "passage_type"):
        if column not in df:
            df[column] = "unknown"
        else:
            df[column] = df[column].fillna("unknown").astype(str)
    df["differs"] = df["aa"] != df["ref_aa"]
    df = df[(df["aa"] != "-") & (df["mature"] >= 1)]

    summary = (
        df.groupby(["mature", "season"])["differs"]
        .mean()
        .unstack(fill_value=0.0)
        .sort_index()
    )

    variability_path = out_dir / "variability.csv"
    summary.to_csv(variability_path)

    variation_summary = build_variation_summary(df)
    variation_summary_path = out_dir / "variation_by_subtype_season.csv"
    variation_summary.to_csv(variation_summary_path, index=False)

    passage_associations = build_passage_associations(df)
    passage_association_path = out_dir / "passage_association.csv"
    passage_associations.to_csv(passage_association_path, index=False)

    drift = summary[(summary > 0.05).any(axis=1)]
    drift_path = out_dir / "drift.csv"
    drift.to_csv(drift_path)

    drift_positions = set(drift.index.astype(int))
    seasonal_counts = df.groupby("season")["id"].nunique()
    detail_rows = []
    drift_df = df[df["mature"].isin(drift_positions)]
    for (mature, season), group in drift_df.groupby(["mature", "season"], sort=True):
        n_compared = int(group["id"].nunique())
        n_different = int(group["differs"].sum())
        ref_aa = str(group["ref_aa"].iloc[0])
        substitutions = group.loc[group["differs"], "aa"].value_counts().sort_index()
        substitution_text = ";".join(
            f"{ref_aa}>{aa}:{count}" for aa, count in substitutions.items()
        )
        detail_rows.append(
            {
                "mature": int(mature),
                "ref_index": int(mature) + args.signal_peptide_length,
                "ref_aa": ref_aa,
                "season": season,
                "sequences_in_season": int(seasonal_counts.get(season, 0)),
                "sequences_compared": n_compared,
                "sequences_different": n_different,
                "fraction_different": n_different / n_compared if n_compared else 0.0,
                "substitutions": substitution_text or "none",
            }
        )

    detail_path = out_dir / "drift_detail.csv"
    pd.DataFrame(
        detail_rows,
        columns=[
            "mature",
            "ref_index",
            "ref_aa",
            "season",
            "sequences_in_season",
            "sequences_compared",
            "sequences_different",
            "fraction_different",
            "substitutions",
        ],
    ).to_csv(detail_path, index=False)

    print(f"Wrote variability summary to {variability_path}")
    print(f"Wrote subtype/season amino-acid variation to {variation_summary_path}")
    print(f"Wrote descriptive passage comparisons to {passage_association_path}")
    print(f"Wrote drift subset to {drift_path}")
    print(f"Wrote detailed drift table to {detail_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
