"""Synthetic methylation-like data, so the pipeline can be tested before the 9.2 GB download.

Classes are grouped into families (like ATRT -> ATRT, MYC / ATRT, SHH ...).
Each probe has a bimodal base level; families and classes shift subsets of
probes; samples add noise and are clipped to [0, 1]. One family has a single
class that is very distinct ("far" unknown), others have siblings ("near").
"""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pandas as pd


def make_synthetic(
    n_features: int = 3000,
    families: dict[str, int] | None = None,
    samples_per_class: tuple[int, int] = (15, 40),
    noise: float = 0.08,
    seed: int = 0,
):
    """Return (X float32 [n, p], meta DataFrame with sample_id/label/family)."""
    rng = np.random.default_rng(seed)
    families = families or {"FAMA": 3, "FAMB": 3, "FAMC": 2, "FAMD": 2, "FAME": 1, "FAR": 1}
    base = rng.beta(0.4, 0.4, n_features)
    X_parts, labels, fams = [], [], []
    for fam, n_cls in families.items():
        fam_shift = np.zeros(n_features)
        idx = rng.choice(n_features, n_features // (4 if fam == "FAR" else 12), replace=False)
        fam_shift[idx] = rng.normal(0, 0.45 if fam == "FAR" else 0.3, len(idx))
        for c in range(n_cls):
            cls_shift = np.zeros(n_features)
            idx = rng.choice(n_features, n_features // 30, replace=False)
            cls_shift[idx] = rng.normal(0, 0.25, len(idx))
            mean = np.clip(base + fam_shift + cls_shift, 0.01, 0.99)
            n = int(rng.integers(*samples_per_class))
            X_parts.append(np.clip(mean + rng.normal(0, noise, (n, n_features)), 0, 1))
            labels += [f"{fam}, C{c + 1}" if n_cls > 1 else fam] * n
            fams += [fam] * n
    X = np.vstack(X_parts).astype(np.float32)
    order = rng.permutation(len(X))
    X = X[order]
    meta = pd.DataFrame({"label": np.array(labels)[order], "family": np.array(fams)[order]})
    meta.insert(0, "sample_no", np.arange(1, len(X) + 1))
    meta.insert(0, "sample_id", "SAMPLE " + meta["sample_no"].astype(str))
    return X, meta


def write_geo_like(out_dir: str | Path, X: np.ndarray, meta: pd.DataFrame, extra_probes: bool = True, seed: int = 0):
    """Write files laid out like GEO's GSE90496 series matrix and beta matrix (tiny), for parser tests.

    Adds a few rows the preprocessor must drop: an 'rs' SNP probe, a 'ch' probe,
    and a probe with too many missing values. Returns dict of paths and the
    names of 'cg' probes written.
    """
    rng = np.random.default_rng(seed)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    n, p = X.shape
    probes = [f"cg{i:08d}" for i in range(p)]

    titles = [f'"{lab}, sample {no} [reference set]"' for lab, no in zip(meta["label"], meta["sample_no"])]
    sm = out_dir / "series_matrix.txt.gz"
    with gzip.open(sm, "wt") as fh:
        fh.write('!Series_title\t"synthetic"\n')
        fh.write("!Sample_title\t" + "\t".join(titles) + "\n")
        fh.write("!Sample_geo_accession\t" + "\t".join(f'"GSM{i}"' for i in meta["sample_no"]) + "\n")
        fh.write("!Sample_characteristics_ch1\t" + "\t".join(f'"methylation class: {l}"' for l in meta["label"]) + "\n")
        fh.write("!Sample_characteristics_ch1\t" + "\t".join('"material: Frozen"' for _ in range(n)) + "\n")
        fh.write("!series_matrix_table_begin\n!series_matrix_table_end\n")

    beta = out_dir / "beta.txt.gz"
    with gzip.open(beta, "wt") as fh:
        cols = ["ID_REF"]
        for no in meta["sample_no"]:
            cols += [f"SAMPLE {no}", "Detection Pval"]
        fh.write("\t".join(cols) + "\n")

        def row(name, vals):
            parts = [name]
            for v in vals:
                parts += ["" if np.isnan(v) else f"{v:.6f}", "0"]
            fh.write("\t".join(parts) + "\n")

        for j, name in enumerate(probes):
            row(name, X[:, j])
        if extra_probes:
            row("rs1234567", rng.random(n))
            row("ch.1.12345R", rng.random(n))
            vals = rng.random(n)
            vals[: max(1, n // 5)] = np.nan
            row("cg99999999", vals)
    return {"series_matrix": sm, "beta": beta, "probes": probes}
