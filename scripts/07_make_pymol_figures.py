#!/usr/bin/env python3
"""Generate a PyMOL script that renders seasonal drift positions from four angles."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path
from typing import Iterable, Optional


ROOT = Path(__file__).resolve().parents[1]
REQUIRED_COLUMNS = {
    "mature",
    "season",
    "fraction_different",
    "pdb_chain",
    "pdb_resi",
    "structure_status",
}
FIRST_SEASON_COLORS = {
    "2016_17": ("year_2016_17", (0.20, 0.25, 0.60)),
    "2017_18": ("year_2017_18", (0.70, 0.10, 0.10)),
    "2018_19": ("year_2018_19", (0.55, 0.35, 0.68)),
    "2019_20": ("year_2019_20", (0.35, 0.55, 0.15)),
    "2020_21": ("year_2020_21", (0.45, 0.30, 0.15)),
    "2021_22": ("year_2021_22", (0.0, 0.45, 0.70)),
    "2022_23": ("year_2022_23", (0.84, 0.37, 0.0)),
    "2023_24": ("year_2023_24", (0.0, 0.62, 0.45)),
    "2024_25": ("year_2024_25", (0.80, 0.47, 0.65)),
    "2025_26": ("year_2025_26", (0.90, 0.62, 0.0)),
}


def parse_args(
    default_view: str = "trimer",
    default_color_by_first_season: bool = False,
) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate four PyMOL views of mapped seasonal HA drift positions."
    )
    parser.add_argument(
        "--drift-csv",
        type=Path,
        default=ROOT / "results" / "structural_drift.csv",
    )
    parser.add_argument(
        "--structure",
        type=Path,
        default=ROOT / "data" / "structure" / "structure.cif",
    )
    parser.add_argument("--season", default="2024_25")
    parser.add_argument("--chain", default="A")
    parser.add_argument(
        "--color-by-first-season",
        action="store_true",
        default=default_color_by_first_season,
        help="For protomer views, color each site by its earliest season with drift",
    )
    parser.add_argument(
        "--angles",
        nargs="+",
        type=int,
        default=None,
        help="Optional absolute rotation angles in degrees, from the oriented view",
    )
    parser.add_argument(
        "--axis",
        choices=("x", "y", "z"),
        default="y",
        help="Axis used to rotate between views",
    )
    parser.add_argument(
        "--view",
        choices=("trimer", "protomer"),
        default=default_view,
        help="Show the HA trimer or only the selected chain/protomer",
    )
    parser.add_argument("--output-dir", type=Path, default=ROOT / "figures")
    parser.add_argument("--width", type=int, default=1600)
    parser.add_argument("--height", type=int, default=1200)
    parser.add_argument("--label-size", type=int, default=9)
    return parser.parse_args()


def read_drift_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        missing = REQUIRED_COLUMNS - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path} is missing required columns: {sorted(missing)}")
        return list(reader)


def selected_positions(
    rows: Iterable[dict[str, str]], season: str, chain: str
) -> list[tuple[int, str]]:
    positions: dict[int, str] = {}
    for row in rows:
        if row["season"] != season:
            continue
        if row["structure_status"] != "modeled":
            continue
        if row["pdb_chain"].upper() != chain.upper():
            continue
        try:
            fraction = float(row["fraction_different"])
            mature = int(row["mature"])
        except (TypeError, ValueError) as error:
            raise ValueError(f"Invalid drift row: {row}") from error
        if fraction <= 0:
            continue

        pdb_resi = row["pdb_resi"].strip()
        if not re.fullmatch(r"-?\d+[A-Za-z]?", pdb_resi):
            raise ValueError(f"Invalid PDB residue identifier: {pdb_resi!r}")
        existing_resi = positions.get(mature)
        if existing_resi is not None and existing_resi != pdb_resi:
            raise ValueError(
                f"Mature position {mature} maps to multiple PDB residues "
                f"for chain {chain}: {existing_resi}, {pdb_resi}"
            )
        positions[mature] = pdb_resi

    return sorted(positions.items(), key=lambda item: item[0])


def season_sort_key(season: str) -> tuple[int, int]:
    match = re.fullmatch(r"(\d{4})_(\d{2})", season)
    if match is None:
        raise ValueError(f"Invalid season value: {season!r}")
    return int(match.group(1)), int(match.group(2))


def first_season_positions(
    rows: Iterable[dict[str, str]], chain: str
) -> dict[str, list[tuple[int, str]]]:
    first_by_position: dict[int, tuple[tuple[int, int], str, str]] = {}
    for row in rows:
        if row["structure_status"] != "modeled":
            continue
        if row["pdb_chain"].upper() != chain.upper():
            continue
        try:
            fraction = float(row["fraction_different"])
            mature = int(row["mature"])
        except (TypeError, ValueError) as error:
            raise ValueError(f"Invalid drift row: {row}") from error
        if fraction <= 0:
            continue

        season = row["season"]
        season_key = season_sort_key(season)
        pdb_resi = row["pdb_resi"].strip()
        if not re.fullmatch(r"-?\d+[A-Za-z]?", pdb_resi):
            raise ValueError(f"Invalid PDB residue identifier: {pdb_resi!r}")
        existing = first_by_position.get(mature)
        if existing is not None and existing[2] != pdb_resi:
            raise ValueError(
                f"Mature position {mature} maps to multiple PDB residues "
                f"for chain {chain}: {existing[2]}, {pdb_resi}"
            )
        if existing is None or season_key < existing[0]:
            first_by_position[mature] = (season_key, season, pdb_resi)

    positions_by_season: dict[str, list[tuple[int, str]]] = {}
    for mature, (_, season, pdb_resi) in sorted(first_by_position.items()):
        positions_by_season.setdefault(season, []).append((mature, pdb_resi))
    return dict(sorted(positions_by_season.items(), key=lambda item: season_sort_key(item[0])))


def quote_pml_path(path: Path) -> str:
    return '"' + path.as_posix().replace("\\", "\\\\").replace('"', '\\"') + '"'


def build_pml(
    positions: list[tuple[int, str]],
    structure: Path,
    output_dir: Path,
    season: str = "2024_25",
    chain: str = "A",
    width: int = 1600,
    height: int = 1200,
    label_size: int = 9,
    view: str = "trimer",
    angles: Optional[list[int]] = None,
    axis: str = "y",
    color_groups: Optional[dict[str, list[tuple[int, str]]]] = None,
) -> str:
    if not positions:
        raise ValueError(f"No mapped, non-zero drift positions for {season} chain {chain}")
    if width <= 0 or height <= 0 or label_size <= 0:
        raise ValueError("Image dimensions and label size must be positive")
    if view not in {"trimer", "protomer"}:
        raise ValueError(f"Unknown PyMOL view: {view}")
    if axis not in {"x", "y", "z"}:
        raise ValueError(f"Unknown PyMOL rotation axis: {axis}")
    if color_groups is not None:
        if view != "protomer":
            raise ValueError("Season-based coloring is only supported for protomer views")
        if not color_groups:
            raise ValueError("Season-based coloring requires mapped positions")
        unknown_seasons = set(color_groups) - FIRST_SEASON_COLORS.keys()
        if unknown_seasons:
            raise ValueError(f"No colors configured for seasons: {sorted(unknown_seasons)}")
    if angles is not None and (
        not angles
        or any(angle < 0 or angle >= 360 for angle in angles)
        or len(set(angles)) != len(angles)
    ):
        raise ValueError("Angles must be unique integers from 0 through 359")

    safe_season = re.sub(r"[^A-Za-z0-9_-]", "", season)
    residues = sorted({resi for _, resi in positions}, key=pdb_residue_sort_key)
    residue_list = "+".join(residues)
    display_selection = (
        "ha and chain A+B+C"
        if view == "trimer"
        else f"ha and chain {chain.upper()}"
    )
    lines = [
        f"load {quote_pml_path(structure.resolve())}, ha",
        "hide everything, all",
        "bg_color white",
        "set ray_opaque_background, on",
        "set antialias, 2",
        f"show cartoon, {display_selection}",
    ]
    if view == "trimer":
        lines.extend(
            [
                "color red, ha and chain A",
                "color green, ha and chain B",
                "color blue, ha and chain C",
            ]
        )
    else:
        lines.append(f"color gray70, {display_selection}")
    if color_groups is None:
        lines.extend(
            [
                f"select drift_sites, ha and chain {chain.upper()} and name CA and resi {residue_list}",
                "show spheres, drift_sites",
                "color yellow, drift_sites",
            ]
        )
    else:
        for season, season_positions in sorted(
            color_groups.items(), key=lambda item: season_sort_key(item[0])
        ):
            color_name, rgb = FIRST_SEASON_COLORS[season]
            season_residues = "+".join(
                sorted({resi for _, resi in season_positions}, key=pdb_residue_sort_key)
            )
            lines.extend(
                [
                    f"set_color {color_name}, [{rgb[0]}, {rgb[1]}, {rgb[2]}]",
                    f"select drift_sites_{season}, ha and chain {chain.upper()} and name CA and resi {season_residues}",
                    f"show spheres, drift_sites_{season}",
                    f"color {color_name}, drift_sites_{season}",
                ]
            )
    lines.extend(
        [
            "set sphere_scale, 0.65",
            "set label_color, black",
            "set label_outline_color, white",
            f"set label_size, {label_size}",
            "set label_connector, on",
        ]
    )

    for mature, pdb_resi in positions:
        lines.append(
            f'label (ha and chain {chain.upper()} and name CA and resi {pdb_resi}), "{mature}"'
        )

    lines.extend(
        [
            f"orient {display_selection}",
            f"zoom {display_selection}, 5",
        ]
    )
    if angles is None:
        if view == "trimer":
            view_rotations = [("y", angle) for angle in [0, 90, 180, 270]]
            reset_between_views = False
        else:
            view_rotations = [("y", 0), ("x", 30), ("y", 180), ("x", 285)]
            reset_between_views = True
        image_prefix = (
            f"{safe_season}_selected_residues"
            if view == "trimer"
            else f"{safe_season}_protomer_{chain.upper()}_selected_residues"
        )
        image_names = [
            f"{image_prefix}_angle{index}.png"
            for index in range(1, len(view_rotations) + 1)
        ]
    else:
        view_rotations = [(axis, angle) for angle in angles]
        reset_between_views = False
        view_name = (
            "trimer"
            if view == "trimer"
            else f"protomer_{chain.upper()}"
        )
        axis_prefix = "" if axis == "y" else f"{axis}_"
        image_names = [
            f"{safe_season}_{view_name}_candidate_"
            f"{axis_prefix}{angle}deg.png"
            for _, angle in view_rotations
        ]

    current_angle = 0
    previous_rotation: Optional[tuple[str, int]] = None
    for index, ((rotation_axis, angle), image_name) in enumerate(
        zip(view_rotations, image_names)
    ):
        if reset_between_views and index:
            if previous_rotation is not None and previous_rotation[1]:
                previous_axis, previous_turn = previous_rotation
                lines.append(f"turn {previous_axis}, {-previous_turn}")
            current_angle = 0
        turn = (angle - current_angle + 180) % 360 - 180
        if turn:
            lines.append(f"turn {rotation_axis}, {turn}")
        current_angle = angle
        previous_rotation = (rotation_axis, turn)
        image_path = output_dir.resolve() / image_name
        lines.append(f"png {image_path.as_posix()}, {width}, {height}, ray=1")

    if color_groups is None:
        message = (
            f"Rendered {len(positions)} mapped {season} drift positions "
            f"on chain {chain.upper()}"
        )
    else:
        message = (
            f"Rendered {len(positions)} mapped first-season drift positions "
            f"across {len(color_groups)} seasons on chain {chain.upper()}"
        )
    lines.append(f"print('{message}')")
    return "\n".join(lines) + "\n"


def pdb_residue_sort_key(value: str) -> tuple[int, str]:
    match = re.fullmatch(r"(-?\d+)([A-Za-z]?)", value)
    if match is None:
        raise ValueError(f"Invalid PDB residue identifier: {value!r}")
    return int(match.group(1)), match.group(2)


def main(
    default_view: str = "trimer",
    default_color_by_first_season: bool = False,
) -> int:
    args = parse_args(
        default_view=default_view,
        default_color_by_first_season=default_color_by_first_season,
    )
    if not args.drift_csv.is_file():
        raise FileNotFoundError(f"Structure-aware drift report not found: {args.drift_csv}")
    if not args.structure.is_file():
        raise FileNotFoundError(f"Structure file not found: {args.structure}")

    rows = read_drift_rows(args.drift_csv)
    color_groups = None
    if args.color_by_first_season:
        if args.view != "protomer":
            raise ValueError("--color-by-first-season requires --view protomer")
        color_groups = first_season_positions(rows, chain=args.chain)
        positions = sorted(
            (position for group in color_groups.values() for position in group),
            key=lambda item: item[0],
        )
        output_season = "all_seasons_first_appearance"
    else:
        positions = selected_positions(
            rows,
            season=args.season,
            chain=args.chain,
        )
        output_season = args.season
    args.output_dir.mkdir(parents=True, exist_ok=True)
    safe_season = re.sub(r"[^A-Za-z0-9_-]", "", output_season)
    view_name = "structure" if args.view == "trimer" else f"protomer_{args.chain.upper()}"
    pml_suffix = (
        f"angle_options_{args.axis}"
        if args.angles is not None and args.axis != "y"
        else "angle_options"
        if args.angles is not None
        else "views"
    )
    pml_path = args.output_dir / f"{safe_season}_{view_name}_{pml_suffix}.pml"
    pml_path.write_text(
        build_pml(
            positions,
            structure=args.structure,
            output_dir=args.output_dir,
            season=output_season,
            chain=args.chain,
            width=args.width,
            height=args.height,
            label_size=args.label_size,
            view=args.view,
            angles=args.angles,
            axis=args.axis,
            color_groups=color_groups,
        ),
        encoding="utf-8",
    )
    print(f"Wrote {pml_path}")
    print(f"Mapped positions: {len(positions)}")
    print(f"Open in PyMOL with: pymol {pml_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
