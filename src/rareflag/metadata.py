"""Parse GEO series-matrix metadata into a tidy per-sample table.

The GSE90496 beta matrix names its columns "SAMPLE 1" ... "SAMPLE 2801". The
series matrix carries the matching number in each sample title
("ETMR, sample 123 [reference set]") together with the methylation class label,
so we join on that number.
"""

from __future__ import annotations

import gzip
import re
from pathlib import Path

import pandas as pd

_SAMPLE_NO = re.compile(r"sample\s+(\d+)", re.IGNORECASE)


def clean_label(s: pd.Series) -> pd.Series:
    """Collapse repeated spaces. GSE90496 writes "PIN T,  PB B" where GSE109379 writes "PIN T, PB B";
    left as they are, the two never match and the external tumor is silently dropped."""
    if not pd.api.types.is_string_dtype(s) and s.dtype != object:  # numeric codes or an all-empty column
        return s
    return s.str.replace(r"\s+", " ", regex=True).str.strip()


def _open_text(path: str | Path):
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def parse_series_matrix(path: str | Path) -> pd.DataFrame:
    """Return one row per sample with columns:

    sample_id   column name used in the beta matrix ("SAMPLE 12")
    sample_no   integer sample number
    geo_accession, title
    label       methylation class abbreviation, e.g. "ATRT, MYC"
    family      text before the first comma, e.g. "ATRT"
    plus any other "key: value" characteristics (e.g. material)
    """
    single: dict[str, list[str]] = {}
    characteristics: list[list[str]] = []
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            key, *values = line.rstrip("\r\n").split("\t")
            values = [v.strip().strip('"') for v in values]
            if key == "!Sample_characteristics_ch1":
                characteristics.append(values)
            else:
                single.setdefault(key, values)

    if "!Sample_title" not in single:
        raise ValueError(f"{path}: no !Sample_title line; is this a GEO series matrix?")

    titles = single["!Sample_title"]
    accessions = single.get("!Sample_geo_accession", [""] * len(titles))
    rows = []
    for i, title in enumerate(titles):
        m = _SAMPLE_NO.search(title)
        rec: dict[str, object] = {
            "geo_accession": accessions[i],
            "title": title,
            "sample_no": int(m.group(1)) if m else None,
        }
        for values in characteristics:
            if i >= len(values) or ":" not in values[i]:
                continue
            key, _, value = values[i].partition(":")
            rec[key.strip().lower().replace(" ", "_")] = value.strip()
        rows.append(rec)

    df = pd.DataFrame(rows)
    if "methylation_class" not in df.columns:
        raise ValueError(f"{path}: no 'methylation class:' characteristic found")
    if df["sample_no"].isna().any():
        bad = df.loc[df["sample_no"].isna(), "title"].head(3).tolist()
        raise ValueError(f"Could not read a sample number from titles such as {bad}")
    if df["sample_no"].duplicated().any():
        raise ValueError("Duplicate sample numbers in series matrix titles")

    df = df.rename(columns={"methylation_class": "label"})
    df["label"] = clean_label(df["label"])
    df["sample_no"] = df["sample_no"].astype(int)
    df["sample_id"] = "SAMPLE " + df["sample_no"].astype(str)
    df["family"] = df["label"].str.split(",").str[0].str.strip()
    front = ["sample_id", "sample_no", "geo_accession", "label", "family"]
    return df[front + [c for c in df.columns if c not in front]].sort_values("sample_no").reset_index(drop=True)


def read_class_descriptions(path: str | Path) -> dict[str, str]:
    """Map class abbreviation -> readable class name from the GSE90496 xlsx (optional)."""
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        df = pd.read_excel(path)
    abbr, name = df.columns[0], df.columns[1]
    out = {}
    for a, n in zip(df[abbr], df[name]):
        if isinstance(a, str) and isinstance(n, str):
            out[" ".join(a.split())] = n.replace("methylation class", "").strip()
    return out
