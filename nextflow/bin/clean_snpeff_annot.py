#!/usr/bin/env python3
"""Clean and rank SnpEff ANN entries with A-to-I strand-concordance labeling."""

from __future__ import annotations

import argparse
import re
from pathlib import Path
from typing import Any

import pandas as pd

BIOTYPE_PRIORITY: dict[str, int] = {
    "protein_coding": 1,
    "lncRNA": 2,
    "pseudogene": 3,
}

HGVS_CHANGE_RE = re.compile(r"([ACGT])>([ACGT])", re.IGNORECASE)

FINAL_COLUMNS: list[str] = [
    "CHROM",
    "POS",
    "REF",
    "ALT",
    "STRAND",
    "FREQ",
    "COV",
    "REPTYPE",
    "REPNAME",
    "REDIPORTAL",
    "EDITSTATUS",
    "PRIMARY_GENE",
    "PRIMARY_FEATURE_ID",
    "PRIMARY_EFFECT",
    "PRIMARY_IMPACT",
    "PRIMARY_BIOTYPE",
    "PRIMARY_HGVS_C",
    "PRIMARY_HGVS_P",
    "PRIMARY_RANK",
    "N_MATCHED_ANN",
    "N_TOTAL_ANN",
    "OTHER_ANNOT_FEATURE_IDS",
    "OTHER_BIOTYPES",
    "ANN_FILTER_STATUS",
]


def expected_transcript_change(ref: str, alt: str, strand: str) -> str | None:
    """Return expected A-to-I transcript change ('A>G') for strand-aware HGVS.c checks."""
    ref_u = (ref or "").strip().upper()
    alt_u = (alt or "").strip().upper()
    strand_s = (strand or "").strip()

    if not ref_u or not alt_u:
        return None

    # Strand 1 (forward/sense): expect canonical A>G edit
    if strand_s == "1":
        if ref_u == "A" and alt_u == "G":
            return "A>G"
        return None

    # Strand 0 (reverse/antisense): expect genomic T>C representing A>G on transcript
    if strand_s == "0":
        if ref_u == "T" and alt_u == "C":
            return "A>G"
        return None

    # Strand 2 (unknown/undefined) or anything else
    return None


def parse_ann_entries(ann_value: Any) -> list[dict[str, str]]:
    """Parse a SnpEff ANN string into structured dictionaries."""
    if ann_value is None or (isinstance(ann_value, float) and pd.isna(ann_value)):
        return []

    raw = str(ann_value).strip()
    if not raw or raw == ".":
        return []

    entries: list[dict[str, str]] = []
    for idx, chunk in enumerate(raw.split(",")):
        parts = chunk.split("|")
        if len(parts) < 4:
            continue

        def get_field(i: int) -> str:
            return parts[i].strip() if i < len(parts) else ""

        entries.append(
            {
                "idx": str(idx),
                "allele": get_field(0),
                "effect": get_field(1),
                "impact": get_field(2),
                "gene": get_field(3),
                "gene_id": get_field(4),
                "feature_type": get_field(5),
                "feature_id": get_field(6),
                "biotype": get_field(7),
                "rank": get_field(8),
                "hgvs_c": get_field(9),
                "hgvs_p": get_field(10),
                "raw": chunk.strip(),
            }
        )

    return entries


def extract_feature_id(entry: dict[str, str]) -> str:
    """Return the raw feature_id subfield if non-empty and not '.'."""
    feature_id = (entry.get("feature_id") or "").strip()
    return "" if not feature_id or feature_id == "." else feature_id


def collect_feature_ids(
    entries: list[dict[str, str]],
    exclude_id: str = "",
) -> list[str]:
    """Collect deduplicated feature_ids from ANN entries while preserving order."""
    seen: set[str] = set()
    ids: list[str] = []
    for entry in entries:
        fid = extract_feature_id(entry)
        if fid and fid != exclude_id and fid not in seen:
            seen.add(fid)
            ids.append(fid)
    return ids


def hgvs_c_matches_change(hgvs_c: str, expected_chg: str) -> bool:
    """Check whether an HGVS.c string ends with or contains the expected X>Y change."""
    if not hgvs_c or not expected_chg:
        return False

    chg_upper = expected_chg.strip().upper()
    hgvs_upper = hgvs_c.strip().upper()

    if hgvs_upper.endswith(chg_upper):
        return True

    matches = HGVS_CHANGE_RE.findall(hgvs_upper)
    if not matches:
        return False

    last_ref, last_alt = matches[-1]
    return f"{last_ref}>{last_alt}" == chg_upper


def biotype_rank(biotype: str) -> int:
    """Rank biotypes for primary transcript selection."""
    return BIOTYPE_PRIORITY.get((biotype or "").strip(), 999)


def format_clean_ann(entries: list[dict[str, str]]) -> str:
    """Format ranked ANN entries into a compact semicolon-delimited summary."""
    formatted: list[str] = []
    for e in entries:
        pieces = [
            e["gene"] or ".",
            e["feature_id"] or ".",
            e["effect"] or ".",
            e["impact"] or ".",
            e["biotype"] or ".",
            e["hgvs_c"] or ".",
            e["hgvs_p"] or ".",
        ]
        formatted.append(":".join(pieces))
    return "; ".join(formatted)


def clean_row_annotations(
    ref: Any,
    alt: Any,
    strand: Any,
    ann: Any,
) -> dict[str, Any]:
    """Rank SnpEff annotations for one row without dropping the row."""
    ref_s = "" if pd.isna(ref) else str(ref)
    alt_s = "" if pd.isna(alt) else str(alt)
    strand_s = "" if pd.isna(strand) else str(strand).strip()

    entries = parse_ann_entries(ann)
    if not entries:
        return {
            "PRIMARY_GENE": "",
            "PRIMARY_FEATURE_ID": "",
            "PRIMARY_EFFECT": "",
            "PRIMARY_IMPACT": "",
            "PRIMARY_BIOTYPE": "",
            "PRIMARY_HGVS_C": "",
            "PRIMARY_HGVS_P": "",
            "PRIMARY_RANK": "",
            "N_MATCHED_ANN": 0,
            "N_TOTAL_ANN": 0,
            "OTHER_ANNOT_FEATURE_IDS": "",
            "OTHER_BIOTYPES": "",
            "ANN_FILTER_STATUS": "no_ann",
            "CLEAN_ANN": "",
        }

    expected_chg = expected_transcript_change(ref_s, alt_s, strand_s)

    if expected_chg is not None:
        matched = [e for e in entries if hgvs_c_matches_change(e["hgvs_c"], expected_chg)]
        if matched:
            candidates = matched
            status = "annot_strand_matched"
            n_matched = len(matched)
        else:
            candidates = entries
            status = "annot_strand_unmatched"
            n_matched = 0
    else:
        candidates = entries
        n_matched = 0
        if strand_s == "2":
            status = "undefined_edit_strand"
        else:
            status = "unexpected_edit"

    ranked = sorted(
        candidates,
        key=lambda e: (biotype_rank(e["biotype"]), int(e["idx"])),
    )
    primary = ranked[0]
    primary_fid = extract_feature_id(primary)

    all_biotypes = [e["biotype"] for e in entries if e["biotype"]]
    other_biotypes = sorted(
        {b for b in all_biotypes if b != primary["biotype"]}
    )
    other_feature_ids = collect_feature_ids(entries, exclude_id=primary_fid)

    return {
        "PRIMARY_GENE": primary["gene"],
        "PRIMARY_FEATURE_ID": primary["feature_id"],
        "PRIMARY_EFFECT": primary["effect"],
        "PRIMARY_IMPACT": primary["impact"],
        "PRIMARY_BIOTYPE": primary["biotype"],
        "PRIMARY_HGVS_C": primary["hgvs_c"],
        "PRIMARY_HGVS_P": primary["hgvs_p"],
        "PRIMARY_RANK": primary["rank"],
        "N_MATCHED_ANN": n_matched,
        "N_TOTAL_ANN": len(entries),
        "OTHER_ANNOT_FEATURE_IDS": ";".join(other_feature_ids),
        "OTHER_BIOTYPES": ";".join(other_biotypes),
        "ANN_FILTER_STATUS": status,
        "CLEAN_ANN": format_clean_ann(ranked),
    }


def clean_dataframe(
    df: pd.DataFrame,
    ref_col: str = "REF",
    alt_col: str = "ALT",
    strand_col: str = "STRAND",
    ann_col: str = "ANN",
    columns: list[str] | None = FINAL_COLUMNS,
    strict_columns: bool = True,
) -> pd.DataFrame:
    """Append cleaned annotation columns, optionally reorder/drop columns, and keep row count."""
    required = [ref_col, alt_col, strand_col, ann_col]
    missing = [col for col in required if col not in df.columns]
    if missing:
        raise KeyError(f"Missing required columns: {', '.join(missing)}")

    cleaned_rows = [
        clean_row_annotations(ref_val, alt_val, strand_val, ann_val)
        for ref_val, alt_val, strand_val, ann_val in zip(
            df[ref_col].tolist(),
            df[alt_col].tolist(),
            df[strand_col].tolist(),
            df[ann_col].tolist(),
        )
    ]

    cleaned_df = pd.DataFrame(cleaned_rows, index=df.index)
    out_df = pd.concat([df, cleaned_df], axis=1)
    assert len(out_df) == len(df), "Row count changed during annotation cleanup."

    if columns is not None:
        missing_out = [col for col in columns if col not in out_df.columns]
        if missing_out and strict_columns:
            raise KeyError(f"Missing expected output columns: {', '.join(missing_out)}")
        present = [col for col in columns if col in out_df.columns]
        out_df = out_df[present]

    return out_df


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Clean SnpEff ANN annotations with A-to-I strand-concordance labels."
    )
    parser.add_argument("input_path", type=Path, help="Input TSV/CSV table.")
    parser.add_argument("output_path", type=Path, help="Output TSV/CSV table.")
    parser.add_argument("--sep", default="\t", help="Field delimiter (default: tab).")
    parser.add_argument("--ref-col", default="REF", help="Reference allele column.")
    parser.add_argument("--alt-col", default="ALT", help="Alternate allele column.")
    parser.add_argument("--strand-col", default="STRAND", help="Edit strand column.")
    parser.add_argument("--ann-col", default="ANN", help="SnpEff ANN column.")
    parser.add_argument(
        "--keep-all-cols",
        action="store_true",
        help="Skip FINAL_COLUMNS reordering/dropping (keeps CLEAN_ANN and ANN).",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    df = pd.read_csv(args.input_path, sep=args.sep, dtype=str, keep_default_na=False)
    out_df = clean_dataframe(
        df,
        ref_col=args.ref_col,
        alt_col=args.alt_col,
        strand_col=args.strand_col,
        ann_col=args.ann_col,
        columns=None if args.keep_all_cols else FINAL_COLUMNS,
        strict_columns=True,
    )
    out_df.to_csv(args.output_path, sep=args.sep, index=False)


if __name__ == "__main__":
    main()
