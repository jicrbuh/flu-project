#!/usr/bin/env python3
"""Generate four PyMOL views of one HA protomer."""

from __future__ import annotations

from importlib import import_module


def main() -> int:
    figure_generator = import_module("07_make_pymol_figures")
    return figure_generator.main(
        default_view="protomer",
        default_color_by_first_season=True,
    )


if __name__ == "__main__":
    raise SystemExit(main())
