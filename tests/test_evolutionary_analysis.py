import sys
import csv
import tempfile
import unittest
from importlib import import_module
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

variability = import_module("04_variability")
phylogeny = import_module("11_phylogeny")


class PassageAssociationTests(unittest.TestCase):
    def test_association_reports_descriptive_rates_and_excludes_unknown_passage(self):
        rows = []
        passage_records = [
            ("egg-1", "V", "egg_passaged"),
            ("egg-2", "V", "egg_passaged"),
            ("original-1", "A", "original"),
            ("clinical-1", "A", "clinical"),
            ("clinical-2", "A", "clinical"),
            ("cell-1", "V", "cell_passaged"),
            ("cell-2", "A", "cell_passaged"),
            ("unknown-1", "V", "unknown"),
        ]
        for identifier, amino_acid, passage_type in passage_records:
            rows.append(
                {
                    "id": identifier,
                    "aa": amino_acid,
                    "ref_aa": "A",
                    "mature": 25,
                    "subtype": "H1N1",
                    "lineage": "A(H1N1)pdm09",
                    "season": "2024_25",
                    "passage_type": passage_type,
                }
            )

        result = variability.build_passage_associations(pd.DataFrame(rows))
        clinical = result[result["comparison_group"] == "clinical"].iloc[0]
        original = result[result["comparison_group"] == "original"].iloc[0]
        cell = result[result["comparison_group"] == "cell_passaged"].iloc[0]
        self.assertEqual(clinical["alt_aa"], "V")
        self.assertEqual(clinical["egg_sequences"], 2)
        self.assertEqual(clinical["egg_alt_fraction"], 1.0)
        self.assertEqual(clinical["comparison_alt_fraction"], 0.0)
        self.assertEqual(original["comparison_alt_fraction"], 0.0)
        self.assertEqual(cell["comparison_alt_fraction"], 0.5)
        self.assertEqual(cell["fraction_difference"], 0.5)


class PhylogenyTests(unittest.TestCase):
    def test_pairwise_distance_ignores_gaps_and_ambiguous_residues(self):
        self.assertEqual(phylogeny.pairwise_distance("AA-X", "ATZX"), 0.5)

    def test_tree_contains_every_selected_sequence(self):
        tree = phylogeny.build_tree(
            [
                ("isolate-a", "AAAA"),
                ("isolate-b", "AAAT"),
                ("isolate-c", "AATT"),
            ]
        )
        self.assertEqual(
            {terminal.name for terminal in tree.get_terminals()},
            {"isolate-a", "isolate-b", "isolate-c"},
        )

    def test_analysis_scripts_write_passage_summary_and_metadata_linked_tree(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            alignment_path = root / "alignment.faa"
            alignment_path.write_text(
                ">reference\nAAAA\n"
                ">egg-isolate\nVAAA\n"
                ">clinical-isolate\nAAAA\n"
                ">unknown-isolate\nVAAA\n",
                encoding="utf-8",
            )
            metadata_path = root / "metadata.csv"
            with metadata_path.open("w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(
                    handle,
                    fieldnames=["id", "subtype", "lineage", "season", "passage_type", "passage_history"],
                )
                writer.writeheader()
                writer.writerows(
                    [
                        {"id": "egg-isolate", "subtype": "H1N1", "lineage": "pdm09", "season": "2024_25", "passage_type": "egg_passaged", "passage_history": "egg passage 2"},
                        {"id": "clinical-isolate", "subtype": "H1N1", "lineage": "pdm09", "season": "2024_25", "passage_type": "clinical", "passage_history": "nasopharyngeal swab"},
                        {"id": "unknown-isolate", "subtype": "H1N1", "lineage": "pdm09", "season": "2024_25", "passage_type": "unknown", "passage_history": "unknown"},
                    ]
                )

            old_argv = sys.argv
            try:
                sys.argv = [
                    "04_variability.py",
                    "--alignment",
                    str(alignment_path),
                    "--meta",
                    str(metadata_path),
                    "--signal-peptide-length",
                    "0",
                    "--output-dir",
                    str(root),
                ]
                self.assertEqual(variability.main(), 0)
                sys.argv = [
                    "11_phylogeny.py",
                    "--alignment",
                    str(alignment_path),
                    "--meta",
                    str(metadata_path),
                    "--output-dir",
                    str(root),
                ]
                self.assertEqual(phylogeny.main(), 0)
            finally:
                sys.argv = old_argv

            with (root / "passage_association.csv").open(newline="", encoding="utf-8") as handle:
                passage_rows = list(csv.DictReader(handle))
            self.assertEqual(len(passage_rows), 1)
            self.assertEqual(passage_rows[0]["alt_aa"], "V")
            self.assertEqual(passage_rows[0]["egg_alt_fraction"], "1.0")
            tree = phylogeny.Phylo.read(root / "phylogeny.nwk", "newick")
            self.assertEqual(
                {terminal.name for terminal in tree.get_terminals()},
                {"egg-isolate", "clinical-isolate", "unknown-isolate"},
            )
            self.assertTrue((root / "variation_by_subtype_season.csv").exists())
            self.assertTrue((root / "phylogeny_metadata.csv").exists())


if __name__ == "__main__":
    unittest.main()
