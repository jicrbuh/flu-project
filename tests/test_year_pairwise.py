import sys
import unittest
from importlib import import_module
from pathlib import Path

from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
module = import_module("10_year_pairwise")
analyze_year_pairs = module.analyze_year_pairs
compare_aligned_pair = module.compare_aligned_pair
make_metric_matrix = module.make_metric_matrix


def metadata_row(sequence_id: str, season: str) -> dict[str, str]:
    return {
        "id": sequence_id,
        "season": season,
        "strain": f"strain {sequence_id}",
        "country": "Test",
    }


class YearPairwiseTests(unittest.TestCase):
    def test_summarizes_within_and_between_season_pairs(self):
        alignment = MultipleSeqAlignment(
            [
                SeqRecord(Seq("AAAA"), id="a1"),
                SeqRecord(Seq("AAAT"), id="a2"),
                SeqRecord(Seq("AATT"), id="b1"),
                SeqRecord(Seq("TTTT"), id="b2"),
            ]
        )
        metadata = [
            metadata_row("a1", "2019_20"),
            metadata_row("a2", "2019_20"),
            metadata_row("b1", "2020_21"),
            metadata_row("b2", "2020_21"),
        ]

        pairs, summaries, seasons = analyze_year_pairs(alignment, metadata)

        self.assertEqual(len(pairs), 6)
        self.assertEqual(seasons, ["2019_20", "2020_21"])
        summary_by_seasons = {
            (row["season_a"], row["season_b"]): row for row in summaries
        }
        self.assertEqual(summary_by_seasons[("2019_20", "2019_20")]["sequence_pairs"], 1)
        self.assertEqual(
            summary_by_seasons[("2019_20", "2019_20")]["mean_substitutions"], 1
        )
        self.assertEqual(summary_by_seasons[("2020_21", "2020_21")]["sequence_pairs"], 1)
        self.assertEqual(
            summary_by_seasons[("2019_20", "2020_21")]["sequence_pairs"], 4
        )
        self.assertEqual(
            summary_by_seasons[("2019_20", "2020_21")]["mean_substitutions"], 2.5
        )

        matrix = make_metric_matrix(summaries, seasons, "mean_substitutions")
        self.assertEqual(matrix[0]["sequence_group"], "seasonal_isolate_2019_20")
        self.assertEqual(
            matrix[0]["seasonal_isolate_2020_21"],
            matrix[1]["seasonal_isolate_2019_20"],
        )

    def test_terminal_coverage_and_internal_indels_are_separate(self):
        metrics = compare_aligned_pair("ACDEFG", "-CDEF-")

        self.assertEqual(metrics["terminal_uncovered_residues_a"], 2)
        self.assertEqual(metrics["terminal_uncovered_residues_b"], 0)
        self.assertEqual(metrics["insertions_in_b"], 0)
        self.assertEqual(metrics["deletions_in_b"], 0)
        self.assertEqual(metrics["comparable_positions"], 4)

        insertion = compare_aligned_pair("AC-DE", "ACXDE")
        self.assertEqual(insertion["insertions_in_b"], 1)
        self.assertEqual(insertion["substitutions"], 0)

    def test_ambiguous_residues_do_not_enter_identity_denominator(self):
        metrics = compare_aligned_pair("ACDX", "ATDX")

        self.assertEqual(metrics["comparable_positions"], 3)
        self.assertEqual(metrics["identical_positions"], 2)
        self.assertEqual(metrics["substitutions"], 1)
        self.assertEqual(metrics["identity_percent"], 66.667)

    def test_alignment_must_contain_every_metadata_sequence(self):
        alignment = MultipleSeqAlignment([SeqRecord(Seq("AAAA"), id="present")])

        with self.assertRaisesRegex(ValueError, "missing metadata sequence IDs: absent"):
            analyze_year_pairs(
                alignment,
                [metadata_row("present", "2019_20"), metadata_row("absent", "2020_21")],
            )


if __name__ == "__main__":
    unittest.main()
