import csv
import sys
import tempfile
import unittest
from importlib import import_module
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

fetch = import_module("01_fetch")
select = import_module("02_select")


class PassageMetadataTests(unittest.TestCase):
    def test_passage_classification_requires_explicit_history(self):
        self.assertEqual(fetch.classify_passage("unknown"), "unknown")
        self.assertEqual(fetch.classify_passage("nasopharyngeal swab"), "clinical")
        self.assertEqual(fetch.classify_passage("patient isolate"), "unknown")
        self.assertEqual(fetch.classify_passage("passaged in embryonated eggs"), "egg_passaged")
        self.assertEqual(fetch.classify_passage("MDCK cell culture"), "cell_passaged")
        self.assertEqual(
            fetch.classify_passage("egg passage followed by MDCK cell culture"),
            "unknown",
        )

    def test_passage_code_mapping_uses_explicit_codes_and_preserves_ambiguity(self):
        for code in ("E1", "E2", "E3", "E4", "Ex", "AM", "AL"):
            with self.subTest(code=code):
                self.assertEqual(
                    fetch.classify_passage(f"passage details:{code} (2018-01-11)"),
                    "egg_passaged",
                )
        for code in ("C1", "C2"):
            with self.subTest(code=code):
                self.assertEqual(
                    fetch.classify_passage(f"passage details: {code} (2017-01-09)"),
                    "cell_passaged",
                )
        for code in ("MDCK2", "SIAT1"):
            with self.subTest(code=code):
                self.assertEqual(fetch.classify_passage(f"passage: {code}"), "cell_passaged")
        for code in ("Original", "OR"):
            with self.subTest(code=code):
                self.assertEqual(fetch.classify_passage(f"passage details: {code}"), "original")
        for code in ("S1", "S2"):
            with self.subTest(code=code):
                history = f"passage details: {code} (2021-03-17)"
                self.assertEqual(fetch.classify_passage(history), "cell_passaged")
                self.assertEqual(fetch.extract_passage_number(history), code[1:])
        for code in ("RX", "QMC1C1"):
            with self.subTest(code=code):
                self.assertEqual(fetch.classify_passage(f"passage details: {code}"), "unknown")
        self.assertEqual(
            fetch.classify_passage(
                "clinical sample | passage: Original; GISAID Isolate: EPI_ISL_12345"
            ),
            "original",
        )
        self.assertEqual(
            fetch.classify_passage(
                "passage: E2 | derived directly from the original sample material"
            ),
            "unknown",
        )

    def test_passage_number_and_seed_status_are_not_guessed(self):
        self.assertEqual(fetch.extract_passage_number("egg passage 3"), "3")
        self.assertEqual(fetch.extract_passage_number("MDCK cells"), "unknown")
        self.assertEqual(fetch.vaccine_seed_status({"note": ["vaccine seed virus"]}), "yes")
        self.assertEqual(fetch.vaccine_seed_status({}), "unknown")

    def test_lineage_requires_an_explicit_lineage_annotation(self):
        self.assertEqual(
            fetch.infer_lineage(
                {"strain": ["A/Victoria/4897/2022"], "note": ["Direct Submission"]},
                "unknown",
            ),
            "unknown",
        )
        self.assertEqual(
            fetch.infer_lineage(
                {"isolation_source": ["nasal swab | lineage: swl"]},
                "unknown",
            ),
            "swl",
        )
        self.assertEqual(
            fetch.infer_lineage({"lineage": ["Victoria"]}, "unknown"),
            "Victoria",
        )

    def test_subtype_query_is_selected_explicitly(self):
        h3_query = fetch.build_default_term("2024_25", "H3N2")
        victoria_query = fetch.build_default_term("2024_25", "B/Victoria")
        self.assertIn("H3N2", h3_query)
        self.assertIn('"Influenza B virus"', victoria_query)
        self.assertIn("Victoria", victoria_query)


class StratifiedSelectionTests(unittest.TestCase):
    def test_strata_are_sampled_independently_and_all_eligible_records_are_saved(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            input_dir = root / "raw"
            output_dir = root / "selected"
            input_dir.mkdir()
            raw_fasta = input_dir / "2024_25_H1N1.faa"
            original_fasta = (
                ">egg-1\n" + "A" * 570 + "\n"
                ">egg-2\n" + "C" * 570 + "\n"
                ">cell-1\n" + "D" * 570 + "\n"
                ">unknown-1\n" + "E" * 570 + "\n"
                ">short\n" + "F" * 300 + "\n"
            )
            raw_fasta.write_text(original_fasta, encoding="utf-8")
            metadata_path = input_dir / "2024_25_H1N1_meta.csv"
            with metadata_path.open("w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(
                    handle,
                    fieldnames=["id", "subtype", "season", "passage_type", "passage"],
                )
                writer.writeheader()
                writer.writerows(
                    [
                        {"id": "egg-1", "subtype": "H1N1", "season": "2024_25", "passage_type": "egg_passaged", "passage": "E2"},
                        {"id": "egg-2", "subtype": "H1N1", "season": "2024_25", "passage_type": "egg_passaged", "passage": "E3"},
                        {"id": "cell-1", "subtype": "H1N1", "season": "2024_25", "passage_type": "cell_passaged", "passage": "MDCK"},
                        {"id": "unknown-1", "subtype": "H1N1", "season": "2024_25", "passage_type": "unknown", "passage": "unknown"},
                    ]
                )

            old_argv = sys.argv
            try:
                sys.argv = [
                    "02_select.py",
                    "--input-dir",
                    str(input_dir),
                    "--output-dir",
                    str(output_dir),
                    "--min-length",
                    "566",
                    "--n-per-stratum",
                    "1",
                    "--seed",
                    "7",
                ]
                self.assertEqual(select.main(), 0)
            finally:
                sys.argv = old_argv

            self.assertEqual(raw_fasta.read_text(encoding="utf-8"), original_fasta)
            eligible = list((output_dir / "eligible_sequences.faa").read_text().splitlines())
            self.assertEqual(sum(line.startswith(">") for line in eligible), 4)
            with (output_dir / "selected_meta.csv").open(newline="", encoding="utf-8") as handle:
                selected_rows = list(csv.DictReader(handle))
            self.assertEqual(len(selected_rows), 3)
            self.assertEqual(
                {row["passage_type"] for row in selected_rows},
                {"egg_passaged", "cell_passaged", "unknown"},
            )
            with (output_dir / "eligible_meta.csv").open(newline="", encoding="utf-8") as handle:
                eligible_rows = list(csv.DictReader(handle))
            self.assertEqual(len(eligible_rows), 4)
            self.assertEqual(eligible_rows[-1]["passage_history"], "unknown")

    def test_legacy_passage_text_does_not_get_reclassified(self):
        row = select._metadata_row(
            "record-1",
            {"id": "record-1", "season": "2024_25", "passage": "MDCK"},
            Path("2024_25.faa"),
        )
        self.assertEqual(row["passage_history"], "MDCK")
        self.assertEqual(row["passage_type"], "unknown")


if __name__ == "__main__":
    unittest.main()
