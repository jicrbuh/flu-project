import csv
import sys
import unittest
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory

from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
module = import_module("09_vaccine_adaptation")
compare_aligned_sequences = module.compare_aligned_sequences
compare_many_to_many = module.compare_many_to_many
load_manifest = module.load_manifest


METADATA = {
    "comparison_group": "pilot",
    "subtype": "H1N1pdm09",
    "wild_type_id": "wild_parent",
    "wild_type_season": "2022_23",
    "wild_type_accession": "PARENT.1",
    "wild_type_platform": "wild-type isolate",
    "wild_type_source": "parent source",
    "vaccine_id": "egg_seed",
    "vaccine_season": "2022_23",
    "vaccine_accession": "SEED.1",
    "vaccine_platform": "egg-derived",
    "vaccine_source": "product source",
}

MANIFEST_COLUMNS = [
    "sequence_id",
    "comparison_group",
    "sequence_role",
    "season",
    "subtype",
    "platform",
    "source",
    "accession",
]


def manifest_row(
    sequence_id: str,
    sequence_role: str,
    subtype: str = "H1N1pdm09",
) -> dict[str, str]:
    return {
        "sequence_id": sequence_id,
        "comparison_group": "2022_23",
        "sequence_role": sequence_role,
        "season": "2022_23",
        "subtype": subtype,
        "platform": "wild-type isolate" if sequence_role == "wild_type" else "recombinant",
        "source": f"source for {sequence_id}",
        "accession": f"{sequence_id}.1",
    }


class VaccineAdaptationTests(unittest.TestCase):
    def test_substitutions_and_deletions_are_numbered_from_the_wild_type(self):
        alignment = MultipleSeqAlignment(
            [
                SeqRecord(Seq("ACDEFG"), id="wild_parent"),
                SeqRecord(Seq("ATD-FG"), id="egg_seed"),
            ]
        )

        summary, differences = compare_aligned_sequences(
            alignment, METADATA, signal_peptide_length=1
        )

        self.assertEqual(summary["comparable_positions"], 5)
        self.assertEqual(summary["substitutions"], 1)
        self.assertEqual(summary["deletions_in_vaccine"], 1)
        self.assertEqual(summary["sequence_identity_percent"], 80.0)
        self.assertEqual(
            [
                (
                    row["wild_type_position"],
                    row["wild_type_mature_position"],
                    row["change_type"],
                )
                for row in differences
            ],
            [(2, 1, "substitution"), (4, 3, "deletion_in_vaccine")],
        )

    def test_product_insertions_are_reported_without_wild_type_positions(self):
        alignment = MultipleSeqAlignment(
            [
                SeqRecord(Seq("AC-DE"), id="wild_parent"),
                SeqRecord(Seq("ACXDE"), id="egg_seed"),
            ]
        )

        summary, differences = compare_aligned_sequences(
            alignment, METADATA, signal_peptide_length=1
        )

        self.assertEqual(summary["insertions_in_vaccine"], 1)
        self.assertEqual(summary["comparable_positions"], 4)
        self.assertEqual(summary["sequence_identity_percent"], 100.0)
        insertion = differences[0]
        self.assertEqual(insertion["change_type"], "insertion_in_vaccine")
        self.assertEqual(insertion["wild_type_position"], "")
        self.assertEqual(insertion["wild_type_mature_position"], "")
        self.assertEqual(insertion["vaccine_position"], 3)

    def test_alignment_ids_must_match_the_manifest_pair(self):
        alignment = MultipleSeqAlignment(
            [
                SeqRecord(Seq("ACDE"), id="wild_parent"),
                SeqRecord(Seq("ATDE"), id="wrong_vaccine"),
            ]
        )

        with self.assertRaisesRegex(ValueError, "must match wild_type_id and vaccine_id"):
            compare_aligned_sequences(alignment, METADATA)

    def test_ambiguous_residues_are_excluded_from_identity_and_substitutions(self):
        alignment = MultipleSeqAlignment(
            [
                SeqRecord(Seq("ACDEFG"), id="wild_parent"),
                SeqRecord(Seq("AXDEFG"), id="egg_seed"),
            ]
        )

        summary, differences = compare_aligned_sequences(alignment, METADATA)

        self.assertEqual(summary["comparable_positions"], 5)
        self.assertEqual(summary["sequence_identity_percent"], 100.0)
        self.assertEqual(summary["substitutions"], 0)
        self.assertEqual(summary["ambiguous_differences"], 1)
        self.assertEqual(differences[0]["change_type"], "ambiguous_difference")

    def test_terminal_coverage_differences_are_not_counted_as_indels(self):
        alignment = MultipleSeqAlignment(
            [
                SeqRecord(Seq("ACDEFG"), id="wild_parent"),
                SeqRecord(Seq("-CDEF-"), id="egg_seed"),
            ]
        )

        summary, differences = compare_aligned_sequences(alignment, METADATA, 0)

        self.assertEqual(summary["shared_core_columns"], 4)
        self.assertEqual(summary["wild_type_uncovered_terminal_residues"], 2)
        self.assertEqual(summary["vaccine_uncovered_terminal_residues"], 0)
        self.assertEqual(summary["deletions_in_vaccine"], 0)
        self.assertEqual(summary["insertions_in_vaccine"], 0)
        self.assertEqual(differences, [])

    def test_many_to_many_returns_every_pair_within_group_and_subtype(self):
        alignment = MultipleSeqAlignment(
            [
                SeqRecord(Seq("AAAA"), id="wt_a"),
                SeqRecord(Seq("AAAC"), id="wt_b"),
                SeqRecord(Seq("AACC"), id="vaccine_a"),
                SeqRecord(Seq("CCCC"), id="vaccine_b"),
                SeqRecord(Seq("WWWW"), id="wt_h3"),
                SeqRecord(Seq("WWWA"), id="vaccine_h3"),
            ]
        )
        rows = [
            manifest_row("wt_a", "wild_type"),
            manifest_row("wt_b", "wild_type"),
            manifest_row("vaccine_a", "vaccine_product"),
            manifest_row("vaccine_b", "vaccine_product"),
            manifest_row("wt_h3", "wild_type", subtype="H3N2"),
            manifest_row("vaccine_h3", "vaccine_product", subtype="H3N2"),
        ]

        summaries, _ = compare_many_to_many(alignment, rows, signal_peptide_length=0)

        pairs = {
            (row["wild_type_id"], row["vaccine_id"])
            for row in summaries
        }
        self.assertEqual(
            pairs,
            {
                ("wt_a", "vaccine_a"),
                ("wt_a", "vaccine_b"),
                ("wt_b", "vaccine_a"),
                ("wt_b", "vaccine_b"),
                ("wt_h3", "vaccine_h3"),
            },
        )
        self.assertEqual(len(summaries), 5)

    def test_many_to_many_rejects_alignment_ids_not_in_manifest(self):
        alignment = MultipleSeqAlignment(
            [
                SeqRecord(Seq("ACDE"), id="wild_parent"),
                SeqRecord(Seq("ATDE"), id="egg_seed"),
            ]
        )

        with self.assertRaisesRegex(ValueError, "must match manifest sequence_id"):
            compare_many_to_many(
                alignment,
                [
                    manifest_row("wild_parent", "wild_type"),
                    manifest_row("different_seed", "vaccine_product"),
                ],
            )

    def test_manifest_loader_accepts_multiple_sequences(self):
        rows = [
            manifest_row("wt_a", "wild_type"),
            manifest_row("wt_b", "wild_type"),
            manifest_row("vaccine_a", "vaccine_product"),
            manifest_row("vaccine_b", "vaccine_product"),
        ]
        with TemporaryDirectory() as directory:
            path = Path(directory) / "manifest.csv"
            with path.open("w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(handle, fieldnames=MANIFEST_COLUMNS)
                writer.writeheader()
                writer.writerows(rows)

            loaded_rows = load_manifest(path)

        self.assertEqual(len(loaded_rows), 4)

    def test_manifest_requires_both_roles_in_each_group_and_subtype(self):
        rows = [
            manifest_row("wt_a", "wild_type"),
            manifest_row("wt_b", "wild_type"),
        ]
        with TemporaryDirectory() as directory:
            path = Path(directory) / "manifest.csv"
            with path.open("w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(handle, fieldnames=MANIFEST_COLUMNS)
                writer.writeheader()
                writer.writerows(rows)

            with self.assertRaisesRegex(ValueError, "must contain both"):
                load_manifest(path)


if __name__ == "__main__":
    unittest.main()
