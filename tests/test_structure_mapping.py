import sys
import unittest
from importlib import import_module
from pathlib import Path

import pandas as pd
from Bio.PDB import Residue

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

build_numbering_map = import_module("03_numbering").build_numbering_map
build_pml = import_module("05_pymol").build_pml
build_structure_report = import_module("06_structure_report").build_structure_report
build_figure_pml = import_module("07_make_pymol_figures").build_pml
selected_figure_positions = import_module("07_make_pymol_figures").selected_positions
build_protomer_figure_pml = import_module("07_make_pymol_figures").build_pml
first_season_positions = import_module("07_make_pymol_figures").first_season_positions


THREE_LETTER = {
    "A": "ALA",
    "C": "CYS",
    "D": "ASP",
    "E": "GLU",
    "F": "PHE",
    "G": "GLY",
    "H": "HIS",
}


def make_residue(amino_acid: str, residue_number: int) -> Residue.Residue:
    return Residue.Residue((" ", residue_number, " "), THREE_LETTER[amino_acid], " ")


class StructureMappingTests(unittest.TestCase):
    def test_reference_positions_use_actual_structure_residue_ids(self):
        residues = [
            make_residue(aa, residue_number)
            for aa, residue_number in zip("CDEFG", [101, 102, 105, 106, 107])
        ]

        rows, stats = build_numbering_map(
            "AACDEFGH",
            residues,
            chain_id="A",
            signal_peptide_length=2,
            min_aligned=5,
            min_identity=1.0,
        )

        by_reference = {row["ref_index"]: row for row in rows}
        self.assertEqual(by_reference[3]["pdb_resi"], "101")
        self.assertEqual(by_reference[7]["pdb_resi"], "107")
        self.assertEqual(by_reference[8]["mapping_status"], "not_modeled")
        self.assertEqual(stats["aligned_residues"], 5)

    def test_structure_report_keeps_unmodeled_positions_explicit(self):
        drift = pd.DataFrame(
            [
                {
                    "mature": 1,
                    "ref_index": 18,
                    "ref_aa": "A",
                    "season": "2021_22",
                    "sequences_in_season": 10,
                    "sequences_compared": 10,
                    "sequences_different": 2,
                    "fraction_different": 0.2,
                    "substitutions": "A>V:2",
                },
                {
                    "mature": 2,
                    "ref_index": 19,
                    "ref_aa": "C",
                    "season": "2021_22",
                    "sequences_in_season": 10,
                    "sequences_compared": 10,
                    "sequences_different": 1,
                    "fraction_different": 0.1,
                    "substitutions": "C>Y:1",
                },
            ]
        )
        numbering = pd.DataFrame(
            [
                {
                    "ref_index": 18,
                    "mature_index": 1,
                    "pdb_chain": "A",
                    "pdb_resi": "11",
                    "pdb_aa": "A",
                    "identity_match": "yes",
                    "mapping_status": "modeled",
                },
                {
                    "ref_index": 19,
                    "mature_index": 2,
                    "pdb_chain": "A",
                    "pdb_resi": "",
                    "pdb_aa": "",
                    "identity_match": "",
                    "mapping_status": "not_modeled",
                },
            ]
        )

        report, stats = build_structure_report(drift, numbering)

        self.assertEqual(report["structure_status"].tolist(), ["modeled", "not_modeled"])
        self.assertEqual(stats["unmodeled_positions"], [2])

    def test_pymol_selection_does_not_guess_numbers_for_unmodeled_sites(self):
        report = pd.DataFrame(
            [
                {
                    "season": "2021_22",
                    "fraction_different": 0.2,
                    "pdb_chain": "A",
                    "pdb_resi": "11",
                    "structure_status": "modeled",
                },
                {
                    "season": "2021_22",
                    "fraction_different": 0.1,
                    "pdb_chain": "A",
                    "pdb_resi": "",
                    "structure_status": "not_modeled",
                },
            ]
        )

        script = build_pml(report, pdb_id="7KNA", chain="A")

        self.assertIn("resi 11", script)
        self.assertNotIn("resi 2", script)
        self.assertIn("1 above-threshold positions absent", script)

    def test_figure_script_uses_only_mapped_nonzero_positions_for_requested_season(self):
        rows = [
            {
                "mature": "35",
                "season": "2024_25",
                "fraction_different": "0.1",
                "pdb_chain": "A",
                "pdb_resi": "45",
                "structure_status": "modeled",
            },
            {
                "mature": "45",
                "season": "2024_25",
                "fraction_different": "0.0",
                "pdb_chain": "A",
                "pdb_resi": "55",
                "structure_status": "modeled",
            },
            {
                "mature": "54",
                "season": "2024_25",
                "fraction_different": "0.2",
                "pdb_chain": "A",
                "pdb_resi": "",
                "structure_status": "not_modeled",
            },
            {
                "mature": "68",
                "season": "2023_24",
                "fraction_different": "0.1",
                "pdb_chain": "A",
                "pdb_resi": "78",
                "structure_status": "modeled",
            },
        ]

        positions = selected_figure_positions(rows, season="2024_25", chain="A")
        self.assertEqual(positions, [(35, "45")])

        script = build_figure_pml(
            positions,
            structure=Path("/project/data/structure.cif"),
            output_dir=Path("/project/figures"),
        )
        self.assertIn("chain A+B+C", script)
        self.assertIn("color yellow, drift_sites", script)
        self.assertIn('resi 45), "35"', script)
        self.assertEqual(script.count("png "), 4)
        self.assertEqual(
            [line for line in script.splitlines() if line.startswith("turn y,")],
            ["turn y, 90"] * 3,
        )
        self.assertNotIn("resi 55", script)

    def test_protomer_figure_shows_only_selected_chain_and_keeps_highlights(self):
        script = build_protomer_figure_pml(
            [(35, "45")],
            structure=Path("/project/data/structure.cif"),
            output_dir=Path("/project/figures"),
            chain="A",
            view="protomer",
        )

        self.assertIn("show cartoon, ha and chain A\n", script)
        self.assertNotIn("show cartoon, ha and chain A+B+C", script)
        self.assertIn("color gray70, ha and chain A", script)
        self.assertIn("color yellow, drift_sites", script)
        self.assertIn("orient ha and chain A", script)
        self.assertIn("protomer_A_selected_residues_angle1.png", script)
        self.assertEqual(
            [line for line in script.splitlines() if line.startswith("turn ")],
            [
                "turn x, 30",
                "turn x, -30",
                "turn y, -180",
                "turn y, 180",
                "turn x, -75",
            ],
        )
        self.assertIn("protomer_A_selected_residues_angle2.png", script)
        self.assertIn("protomer_A_selected_residues_angle4.png", script)

    def test_custom_protomer_angles_create_distinct_candidate_images(self):
        angles = [60, 75, 105, 120, 240, 255, 285, 300]
        script = build_protomer_figure_pml(
            [(35, "45")],
            structure=Path("/project/data/structure.cif"),
            output_dir=Path("/project/figures"),
            chain="A",
            view="protomer",
            angles=angles,
        )

        self.assertEqual(script.count("png "), 8)
        self.assertIn("turn y, 60", script)
        self.assertIn("turn y, 120", script)
        self.assertIn("protomer_A_candidate_60deg.png", script)
        self.assertIn("protomer_A_candidate_300deg.png", script)

    def test_custom_protomer_angles_can_rotate_around_x_axis(self):
        script = build_protomer_figure_pml(
            [(35, "45")],
            structure=Path("/project/data/structure.cif"),
            output_dir=Path("/project/figures"),
            chain="A",
            view="protomer",
            angles=[30, 60],
            axis="x",
        )

        self.assertEqual(
            [line for line in script.splitlines() if line.startswith("turn x,")],
            ["turn x, 30", "turn x, 30"],
        )
        self.assertIn("protomer_A_candidate_x_30deg.png", script)
        self.assertIn("protomer_A_candidate_x_60deg.png", script)

    def test_first_season_coloring_assigns_repeated_sites_to_earliest_season(self):
        rows = [
            {
                "mature": "35",
                "season": "2023_24",
                "fraction_different": "0.1",
                "pdb_chain": "A",
                "pdb_resi": "45",
                "structure_status": "modeled",
            },
            {
                "mature": "35",
                "season": "2024_25",
                "fraction_different": "0.2",
                "pdb_chain": "A",
                "pdb_resi": "45",
                "structure_status": "modeled",
            },
            {
                "mature": "45",
                "season": "2021_22",
                "fraction_different": "0.1",
                "pdb_chain": "A",
                "pdb_resi": "55",
                "structure_status": "modeled",
            },
            {
                "mature": "54",
                "season": "2021_22",
                "fraction_different": "0.0",
                "pdb_chain": "A",
                "pdb_resi": "64",
                "structure_status": "modeled",
            },
        ]

        groups = first_season_positions(rows, chain="A")
        self.assertEqual(
            groups,
            {"2021_22": [(45, "55")], "2023_24": [(35, "45")]},
        )
        script = build_protomer_figure_pml(
            [(35, "45"), (45, "55")],
            structure=Path("/project/data/structure.cif"),
            output_dir=Path("/project/figures"),
            chain="A",
            view="protomer",
            color_groups=groups,
        )

        self.assertIn("color year_2021_22, drift_sites_2021_22", script)
        self.assertIn("color year_2023_24, drift_sites_2023_24", script)
        self.assertNotIn("color yellow, drift_sites", script)


if __name__ == "__main__":
    unittest.main()
