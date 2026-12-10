#!/usr/bin/env python3
"""Fetch seasonal influenza HA records and write per-season FASTA + metadata.

This script is designed to fetch the actual HA sequences for a season window,
store the metadata from the GenBank source qualifiers, and write one output set
per season instead of appending to a global project-level metadata file.
"""

from __future__ import annotations

import argparse
import csv
import os
import re
from pathlib import Path

import pandas as pd
from Bio import Entrez, SeqIO


ENTREZ_FETCH_BATCH_SIZE = 200
ENTREZ_RET_TYPE = "gb"
ENTREZ_RET_MODE = "text"
METADATA_COLUMNS = [
    "id",
    "accession",
    "isolate_identifier",
    "strain",
    "subtype",
    "lineage",
    "collection_date",
    "season",
    "host",
    "passage_type",
    "passage_history",
    "passage_number",
    "vaccine_seed_status",
    "source",
    "publication",
    "passage",
    "country",
]


SUBTYPE_TERMS = {
    "H1N1": '"Influenza A virus"[Organism] AND H1N1[All Fields] AND hemagglutinin[All Fields]',
    "H3N2": '"Influenza A virus"[Organism] AND H3N2[All Fields] AND hemagglutinin[All Fields]',
    "B/Victoria": '"Influenza B virus"[Organism] AND Victoria[All Fields] AND hemagglutinin[All Fields]',
}

PASSAGE_HISTORY_KEYS = (
    "lab_host",
    "passage",
    "passage_history",
    "isolation_source",
    "note",
)

CLINICAL_PATTERN = re.compile(
    r"\b(?:clinical sample|clinical specimen|patient specimen|"
    r"nasopharyngeal swab|nasal swab|throat swab|oropharyngeal swab|"
    r"respiratory specimen)\b",
    re.IGNORECASE,
)
EGG_PATTERN = re.compile(r"\b(?:eggs?|embryonated egg)\b", re.IGNORECASE)
EGG_PASSAGE_CODE = re.compile(r"^(?:E\d+|EX|AM|AL)$", re.IGNORECASE)
CELL_PATTERN = re.compile(
    r"\b(?:cell culture|cells?|MDCK|SIAT|Vero|LLC[- ]MK2|"
    r"primary kidney|tissue culture)\b",
    re.IGNORECASE,
)
CELL_LINE_PASSAGE_PATTERN = re.compile(r"\b(?:MDCK|SIAT)\s*\d+\b", re.IGNORECASE)
CELL_PASSAGE_CODE = re.compile(r"^C\d+$", re.IGNORECASE)
SIAT_PASSAGE_CODE = re.compile(r"^S[1-9]$", re.IGNORECASE)
PASSAGE_VALUE_PATTERN = re.compile(
    r"\bpassage(?:\s+details|\s+history)?\s*:\s*([^|;]+)",
    re.IGNORECASE,
)
LINEAGE_VALUE_PATTERN = re.compile(
    r"\blineage\s*(?:::|:|=)\s*([^|;,]+)",
    re.IGNORECASE,
)
ORIGINAL_SAMPLE_PATTERN = re.compile(
    r"\bderived directly from the original sample material\b",
    re.IGNORECASE,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Fetch influenza HA sequences for one season.")
    parser.add_argument("--season", required=True, help="Season label, e.g. 2024_25")
    parser.add_argument("--email", required=True, help="Email for Entrez requests")
    parser.add_argument("--output-dir", default=".", type=Path, help="Directory for the season FASTA and metadata")
    parser.add_argument(
        "--retmax",
        type=int,
        default=None,
        help="Optional maximum number of candidate records to fetch (default: all candidates)",
    )
    parser.add_argument("--subtype", choices=SUBTYPE_TERMS, default="H1N1")
    parser.add_argument("--lineage", default="unknown", help="Lineage label when the source provides no lineage")
    parser.add_argument("--term", default=None, help="Optional override for the Entrez search term")
    parser.add_argument("--meta-output", default=None, type=Path, help="Optional explicit metadata path to write for this season")
    return parser.parse_args()


def parse_season(season: str) -> tuple[int, pd.Timestamp, pd.Timestamp]:
    season_clean = season.replace("-", "_")
    year_part = season_clean.split("_")[0]
    year0 = int(year_part)
    start = pd.Timestamp(f"{year0}-10-01")
    end = pd.Timestamp(f"{year0 + 1}-09-30")
    return year0, start, end


def is_human_host(host_value: str) -> bool:
    normalized = (host_value or "").strip().lower()
    return normalized in {"homo sapiens", "human"}


def build_default_term(season: str, subtype: str) -> str:
    _, start, end = parse_season(season)
    return (
        f'{SUBTYPE_TERMS[subtype]} AND Homo sapiens[All Fields] '
        f'AND {start.strftime("%Y/%m/%d")}:{end.strftime("%Y/%m/%d")}[PDAT]'
    )


def qualifier_value(qualifiers: dict[str, list[str]], key: str, default: str = "unknown") -> str:
    values = qualifiers.get(key, [])
    return str(values[0]).strip() if values and str(values[0]).strip() else default


def passage_history(qualifiers: dict[str, list[str]]) -> str:
    values = [
        str(value).strip()
        for key in PASSAGE_HISTORY_KEYS
        for value in qualifiers.get(key, [])
        if str(value).strip()
    ]
    return " | ".join(dict.fromkeys(values)) or "unknown"


def classify_passage(history: str) -> str:
    if history == "unknown":
        return "unknown"
    passage_values = [
        match.group(1).strip()
        for match in PASSAGE_VALUE_PATTERN.finditer(history)
    ]
    passage_codes = []
    for value in passage_values:
        code_match = re.match(r"[A-Za-z][A-Za-z0-9]*", value)
        if code_match:
            passage_codes.append(code_match.group(0))
    has_egg = (
        EGG_PATTERN.search(history) is not None
        or any(EGG_PASSAGE_CODE.fullmatch(code) for code in passage_codes)
    )
    has_cell = (
        CELL_PATTERN.search(history) is not None
        or CELL_LINE_PASSAGE_PATTERN.search(history) is not None
        or any(CELL_PASSAGE_CODE.fullmatch(code) for code in passage_codes)
        or any(SIAT_PASSAGE_CODE.fullmatch(code) for code in passage_codes)
    )
    has_original = (
        any(value.strip().lower() in {"original", "or"} for value in passage_values)
        or ORIGINAL_SAMPLE_PATTERN.search(history) is not None
    )
    if sum((has_egg, has_cell, has_original)) > 1:
        return "unknown"
    if has_egg:
        return "egg_passaged"
    if has_cell:
        return "cell_passaged"
    if has_original:
        return "original"
    if CLINICAL_PATTERN.search(history):
        return "clinical"
    return "unknown"


def extract_passage_number(history: str) -> str:
    match = re.search(r"\bpassage(?: number)?\s*[-:#]?\s*(\d+)\b", history, re.IGNORECASE)
    if match is None:
        match = re.search(r"\b(?:E|P|C|S)\s*[-:#]?\s*(\d+)\b", history, re.IGNORECASE)
    return match.group(1) if match else "unknown"


def infer_lineage(qualifiers: dict[str, list[str]], fallback: str) -> str:
    explicit = qualifier_value(qualifiers, "lineage", default="")
    if explicit and explicit.lower() not in {"unknown", "none", "n/a", "na"}:
        return explicit
    for values in qualifiers.values():
        for value in values:
            match = LINEAGE_VALUE_PATTERN.search(str(value))
            if match:
                lineage = match.group(1).strip().rstrip(" .")
                if lineage.lower() not in {"unknown", "none", "n/a", "na"}:
                    return lineage
    return fallback


def vaccine_seed_status(qualifiers: dict[str, list[str]]) -> str:
    text = " ".join(
        str(value).lower()
        for key in ("vaccine_seed", "vaccine", "note")
        for value in qualifiers.get(key, [])
    )
    if re.search(r"\b(?:not|non)[ -]vaccine seed\b", text):
        return "no"
    if re.search(r"\bvaccine seed\b|\bseed virus\b", text):
        return "yes"
    return "unknown"


def publication_title(record) -> str:
    titles = [
        reference.title.strip()
        for reference in record.annotations.get("references", [])
        if reference.title and reference.title.strip()
    ]
    return " | ".join(dict.fromkeys(titles)) or "unknown"


def subtype_slug(subtype: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", subtype.lower()).strip("_")


def matches_subtype(subtype: str, record_text: str) -> bool:
    if subtype == "H1N1":
        return re.search(r"\bH1N1\b", record_text, re.IGNORECASE) is not None
    if subtype == "H3N2":
        return re.search(r"\bH3N2\b", record_text, re.IGNORECASE) is not None
    return re.search(r"\bVictoria\b", record_text, re.IGNORECASE) is not None


def main() -> int:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    term = args.term or build_default_term(args.season, args.subtype)
    _, start_date, end_date = parse_season(args.season)

    Entrez.email = args.email
    Entrez.api_key = os.environ.get("NCBI_API_KEY")

    search = Entrez.esearch(db="nuccore", term=term, usehistory="y", retmax=0)
    result = Entrez.read(search)
    count = int(result.get("Count", 0))
    if args.retmax is not None:
        if args.retmax < 1:
            raise ValueError("--retmax must be positive when provided")
        count = min(count, args.retmax)
    print(f"{count} candidate records")

    prefix = f"{args.season}_{subtype_slug(args.subtype)}"
    fasta_path = args.output_dir / f"{prefix}.faa"
    meta_path = args.meta_output or (args.output_dir / f"{prefix}_meta.csv")

    kept = 0
    with fasta_path.open("w", encoding="utf-8") as fasta_handle, meta_path.open("w", newline="", encoding="utf-8") as meta_handle:
        writer = csv.writer(meta_handle)
        writer.writerow(METADATA_COLUMNS)

        webenv = result.get("WebEnv", "")
        query_key = result.get("QueryKey", "")
        for start in range(0, count, ENTREZ_FETCH_BATCH_SIZE):
            remaining = min(ENTREZ_FETCH_BATCH_SIZE, count - start)
            fetch_handle = Entrez.efetch(
                db="nuccore",
                rettype=ENTREZ_RET_TYPE,
                retmode=ENTREZ_RET_MODE,
                retstart=start,
                retmax=remaining,
                webenv=webenv,
                query_key=query_key,
            )
            for rec in SeqIO.parse(fetch_handle, ENTREZ_RET_TYPE):
                source = next((feat.qualifiers for feat in rec.features if feat.type == "source"), {})
                cds = next((feat for feat in rec.features if feat.type == "CDS"), None)
                if cds is None or "translation" not in cds.qualifiers:
                    continue

                host = qualifier_value(source, "host", default="")
                if host and not is_human_host(host):
                    continue

                collection_date = qualifier_value(source, "collection_date", default="")
                d = pd.to_datetime(collection_date, errors="coerce")
                if pd.isna(d) or len(collection_date) <= 4 or not (start_date <= d <= end_date):
                    continue

                protein = cds.qualifiers["translation"][0]
                if len(protein) < 550:
                    continue

                strain = qualifier_value(source, "strain")
                subtype_text = " ".join(
                    [rec.description, strain]
                    + [str(value) for value in source.get("serotype", [])]
                )
                if not matches_subtype(args.subtype, subtype_text):
                    continue
                passage = passage_history(source)
                passage_type = classify_passage(passage)
                country = qualifier_value(source, "geo_loc_name")
                isolate_identifier = qualifier_value(
                    source,
                    "isolate",
                    default=qualifier_value(source, "strain"),
                )
                lineage = infer_lineage(source, args.lineage)
                metadata = {
                    "id": rec.id,
                    "accession": rec.id,
                    "isolate_identifier": isolate_identifier,
                    "strain": strain,
                    "subtype": args.subtype,
                    "lineage": lineage,
                    "collection_date": collection_date,
                    "season": args.season,
                    "host": host or "unknown",
                    "passage_type": passage_type,
                    "passage_history": passage,
                    "passage_number": extract_passage_number(passage),
                    "vaccine_seed_status": vaccine_seed_status(source),
                    "source": "NCBI GenBank",
                    "publication": publication_title(rec),
                    "passage": passage,
                    "country": country,
                }

                fasta_handle.write(f">{rec.id}\n{protein}\n")
                writer.writerow([metadata[column] for column in METADATA_COLUMNS])
                kept += 1

    print(f"kept {kept}")
    print(f"Wrote {fasta_path}")
    print(f"Wrote {meta_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
