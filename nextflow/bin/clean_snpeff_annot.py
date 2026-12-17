#!/usr/bin/env python3
import argparse
import re
import pandas as pd

HGVS_CHANGE_RE = re.compile(r"([ACGT]>[ACGT])$")

BIOTYPE_PRIORITY = {
    "protein_coding": 1,
    "lncRNA": 2,
    "pseudogene": 3,
}


def extract_hgvs_change(hgvs_str: str) -> str:
    match = HGVS_CHANGE_RE.search(str(hgvs_str or "").strip())
    return match.group(1) if match else ""


def expected_transcript_change(ref: str, alt: str, strand_val: str) -> str | None:
    ref_u = str(ref or "").strip().upper()
    alt_u = str(alt or "").strip().upper()
    strand_s = str(strand_val or "").strip()

    if strand_s == "1" and ref_u and alt_u:
        return f"{ref_u}>{alt_u}"
    if strand_s == "0" and ref_u == "T" and alt_u == "C":
        return "A>G"
    return None


def parse_ann_entries(ann_str: str) -> list[dict]:
    if pd.isna(ann_str) or not str(ann_str).strip():
        return []

    entries = []
    for raw_entry in str(ann_str).split(","):
        entry_clean = raw_entry.strip()
        if not entry_clean:
            continue
        parts = [p.strip() for p in entry_clean.split("|")]
        get = lambda idx: parts[idx] if idx < len(parts) else ""
        hgvs_c = get(9)
        entries.append({
            "raw": entry_clean,
            "allele": get(0),
            "effect": get(1),
            "impact": get(2),
            "gene": get(3),
            "gene_id": get(4),
            "feature_type": get(5),
            "feature_id": get(6),
            "biotype": get(7),
            "rank": get(8),
            "hgvs_c": hgvs_c,
            "hgvs_change": extract_hgvs_change(hgvs_c),
        })
    return entries


def clean_row_annotations(row: pd.Series) -> pd.Series:
    entries = parse_ann_entries(row.get("ANN", ""))
    strand_s = str(row.get("STRAND", "") or "").strip()
    expected_chg = expected_transcript_change(
        row.get("REF", ""),
        row.get("ALT", ""),
        strand_s,
    )

    if not entries:
        return pd.Series({
            "PRIMARY_GENE": "",
            "PRIMARY_BIOTYPE": "",
            "PRIMARY_EFFECT": "",
            "PRIMARY_IMPACT": "",
            "PRIMARY_RANK": "",
            "PRIMARY_HGVS": "",
            "OTHER_BIOTYPES": "",
            "N_MATCHED_ANN": 0,
            "ANN_FILTER_STATUS": "no_ann",
            "CLEAN_ANN": "",
        })

    if expected_chg:
        matched = [e for e in entries if e["hgvs_change"] == expected_chg]
        if matched:
            candidates = matched
            filter_status = "matched"
        else:
            candidates = entries
            filter_status = "fallback_unmatched"
    elif strand_s == "2":
        candidates = entries
        filter_status = "unknown_strand_2"
    else:
        candidates = entries
        filter_status = "unstranded_or_other"

    ranked = sorted(
        enumerate(candidates),
        key=lambda item: (BIOTYPE_PRIORITY.get(item[1]["biotype"], 999), item[0]),
    )
    ordered = [e for _, e in ranked]
    primary = ordered[0]

    primary_bio = primary["biotype"] or "unannotated"
    other_bios = []
    for e in ordered[1:]:
        b = e["biotype"] or "unannotated"
        if b != primary_bio and b not in other_bios:
            other_bios.append(b)

    return pd.Series({
        "PRIMARY_GENE": primary["gene"],
        "PRIMARY_BIOTYPE": primary["biotype"],
        "PRIMARY_EFFECT": primary["effect"],
        "PRIMARY_IMPACT": primary["impact"],
        "PRIMARY_RANK": primary["rank"],
        "PRIMARY_HGVS": primary["hgvs_c"],
        "OTHER_BIOTYPES": ";".join(other_bios),
        "N_MATCHED_ANN": len(ordered),
        "ANN_FILTER_STATUS": filter_status,
        "CLEAN_ANN": ",".join(e["raw"] for e in ordered),
    })


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Clean SnpEff ANN while preserving strictly one row per site."
    )
    parser.add_argument("--input", required=True, help="Input TSV file")
    parser.add_argument("--output", required=True, help="Output TSV file")
    args = parser.parse_args()

    df = pd.read_csv(args.input, sep="\t", dtype=str, keep_default_na=False)
    cleaned_cols = df.apply(clean_row_annotations, axis=1)
    out_df = pd.concat([df, cleaned_cols], axis=1)

    assert len(out_df) == len(df), "Row count changed; site uniqueness broken!"
    out_df.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
