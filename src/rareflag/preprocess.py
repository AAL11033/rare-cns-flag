"""Stream the 9.2 GB GEO beta matrix and keep a pool of the most variable CpG probes.

We never load the whole matrix. Rows are read in chunks; X/Y-chromosome probes,
SNP-adjacent probes and non-"cg" probes are dropped; then we keep the
`pool_size` rows with the highest variance across samples.

Leakage note: the pool is picked by variance over ALL samples, including the
classes the benchmark later hides. The benchmark re-selects its final
`k_features` from this pool using training samples only, and the pool is much
larger than k, so the hidden class has negligible influence. If you want zero
influence, set pool_size to the full probe count (memory permitting) or rebuild
the pool per held-out class.
"""

from __future__ import annotations

import gzip
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from .metadata import clean_label


def load_exclusions(annotation_csv: str | Path | None, extra_file: str | Path | None = None) -> set[str]:
    """Probes to drop: X/Y chromosomes and SNP within 10 bp, plus an optional plain-text list."""
    drop: set[str] = set()
    if annotation_csv:
        ann = pd.read_csv(annotation_csv, dtype={"probe": str, "chr": str, "snp_within_10bp": int})
        mask = ann["chr"].isin(["X", "Y"]) | (ann["snp_within_10bp"] == 1)
        drop |= set(ann.loc[mask, "probe"])
    if extra_file:
        with open(extra_file) as fh:
            drop |= {ln.strip() for ln in fh if ln.strip() and not ln.startswith("#")}
    return drop


def _read_header(path: Path) -> list[str]:
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        return fh.readline().rstrip("\r\n").split("\t")


def build_feature_pool(
    beta_path: str | Path,
    out_path: str | Path,
    exclude: set[str] | None = None,
    pool_size: int = 40_000,
    chunksize: int = 10_000,
    max_nan_frac: float = 0.05,
    max_rows: int | None = None,
    variance_exclude_samples: set[str] | None = None,
    include: set[str] | None = None,
) -> dict:
    """Write an .npz with X (samples x probes, float32), sample_ids, probes, variance.

    variance_exclude_samples: sample ids ignored when ranking probes by variance
    (they are still written to the pool). Use this to build a leakage-free pool
    for a held-out class.
    include: if given, only these probes are considered (e.g. probes that an
    external cohort also has).
    """
    beta_path, out_path = Path(beta_path), Path(out_path)
    header = _read_header(beta_path)
    id_col = header[0]
    beta_idx = [i for i, c in enumerate(header) if c.upper().startswith("SAMPLE")]
    if not beta_idx:
        raise ValueError(f"No 'SAMPLE n' columns in {beta_path.name}; header starts {header[:4]}")
    sample_ids = [header[i] for i in beta_idx]
    n_samples = len(sample_ids)
    exclude = exclude or set()
    var_cols = np.array([s not in (variance_exclude_samples or set()) for s in sample_ids])
    if not var_cols.any():
        raise ValueError("variance_exclude_samples removes every sample")

    reader = pd.read_csv(
        beta_path,
        sep="\t",
        usecols=[0] + beta_idx,
        dtype={**{header[i]: np.float32 for i in beta_idx}, id_col: str},
        chunksize=chunksize,
        nrows=max_rows,
        na_values=["", "NA", "NaN", "null", "NULL"],
        engine="c",
        low_memory=False,
    )

    pool_X = np.empty((0, n_samples), dtype=np.float32)
    pool_var = np.empty(0, dtype=np.float64)
    pool_ids = np.empty(0, dtype=object)
    stats = {"rows_seen": 0, "dropped_non_cg": 0, "dropped_excluded": 0, "dropped_missing": 0}
    t0 = time.time()

    for chunk in reader:
        ids = chunk[id_col].to_numpy(dtype=object)
        values = chunk[sample_ids].to_numpy(dtype=np.float32, copy=False)
        stats["rows_seen"] += len(ids)

        is_cg = chunk[id_col].str.startswith("cg", na=False).to_numpy()
        excluded = chunk[id_col].isin(exclude).to_numpy() if exclude else np.zeros(len(ids), bool)
        if include is not None:
            excluded = excluded | ~chunk[id_col].isin(include).to_numpy()
        stats["dropped_non_cg"] += int((~is_cg).sum())
        stats["dropped_excluded"] += int((is_cg & excluded).sum())
        keep = is_cg & ~excluded
        ids, values = ids[keep], values[keep]

        nan = np.isnan(values)
        nan_frac = nan.mean(axis=1) if values.size else np.empty(0)
        ok = nan_frac <= max_nan_frac
        stats["dropped_missing"] += int((~ok).sum())
        ids, values, nan = ids[ok], values[ok], nan[ok]
        if nan.any():
            row_mean = np.nanmean(values, axis=1)
            r, c = np.nonzero(nan)
            values[r, c] = row_mean[r]

        if len(ids) == 0:
            continue
        var = (values if var_cols.all() else values[:, var_cols]).var(axis=1, dtype=np.float64)
        if len(pool_var) >= pool_size:  # only rows that could enter the pool
            better = var > pool_var.min()
            ids, values, var = ids[better], values[better], var[better]
        if len(ids):
            pool_X = np.concatenate([pool_X, values])
            pool_var = np.concatenate([pool_var, var])
            pool_ids = np.concatenate([pool_ids, ids])
            if len(pool_var) > pool_size:
                top = np.argpartition(pool_var, -pool_size)[-pool_size:]
                pool_X, pool_var, pool_ids = pool_X[top], pool_var[top], pool_ids[top]

        rate = stats["rows_seen"] / max(time.time() - t0, 1e-6)
        sys.stdout.write(f"\r  {stats['rows_seen']:,} probes read ({rate:,.0f}/s), pool {len(pool_var):,}   ")
        sys.stdout.flush()
    sys.stdout.write("\n")

    order = np.argsort(-pool_var)
    pool_X, pool_var, pool_ids = pool_X[order], pool_var[order], pool_ids[order]
    out_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(
        out_path,
        X=np.ascontiguousarray(pool_X.T),  # samples x probes
        sample_ids=np.array(sample_ids, dtype=str),
        probes=pool_ids.astype(str),
        variance=pool_var,
    )
    stats.update(n_samples=n_samples, pool_size=int(len(pool_var)), seconds=round(time.time() - t0, 1))
    return stats


def extract_probes(
    beta_path: str | Path,
    out_path: str | Path,
    probes: np.ndarray,
    fill_values: np.ndarray,
    chunksize: int = 10_000,
) -> dict:
    """Pull a fixed list of probes (e.g. a reference pool) out of another cohort's beta matrix.

    Writes an .npz in the same layout as build_feature_pool, with columns in the
    order of `probes`. Probes missing from the cohort, and missing values, are
    filled from `fill_values` (one per probe, e.g. the reference cohort mean).
    """
    beta_path, out_path = Path(beta_path), Path(out_path)
    header = _read_header(beta_path)
    id_col = header[0]
    beta_idx = [i for i, c in enumerate(header) if c.upper().startswith("SAMPLE")]
    sample_ids = [header[i] for i in beta_idx]
    pos = {p: j for j, p in enumerate(probes)}
    out = np.tile(np.asarray(fill_values, np.float32), (len(sample_ids), 1))
    found = np.zeros(len(probes), bool)
    n_nan = 0
    reader = pd.read_csv(
        beta_path, sep="\t", usecols=[0] + beta_idx, chunksize=chunksize,
        dtype={**{header[i]: np.float32 for i in beta_idx}, id_col: str},
        na_values=["", "NA", "NaN", "null", "NULL"], engine="c", low_memory=False,
    )
    t0, seen = time.time(), 0
    for chunk in reader:
        seen += len(chunk)
        hit = chunk[id_col].isin(pos).to_numpy()
        if hit.any():
            cols = np.array([pos[p] for p in chunk[id_col].to_numpy()[hit]])
            vals = chunk.loc[hit, sample_ids].to_numpy(np.float32).T  # samples x hits
            nan = np.isnan(vals)
            n_nan += int(nan.sum())
            vals[nan] = np.broadcast_to(np.asarray(fill_values, np.float32)[cols], vals.shape)[nan]
            out[:, cols] = vals
            found[cols] = True
        sys.stdout.write(f"\r  {seen:,} probes read, {found.sum():,}/{len(probes):,} pool probes found   ")
        sys.stdout.flush()
    sys.stdout.write("\n")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(out_path, X=out, sample_ids=np.array(sample_ids, dtype=str), probes=np.asarray(probes, dtype=str),
             found=found)
    return {
        "n_samples": len(sample_ids), "probes_found": int(found.sum()), "probes_missing": int((~found).sum()),
        "values_filled": n_nan, "seconds": round(time.time() - t0, 1),
    }


def load_dataset(pool_path: str | Path, samples_csv: str | Path):
    """Load the pool and align it with sample labels. Returns (X, meta, probes)."""
    with np.load(pool_path, allow_pickle=False) as z:
        X, sample_ids, probes = z["X"], z["sample_ids"], z["probes"]
    meta = pd.read_csv(samples_csv)
    for c in ("label", "family"):  # label files written before the spacing fix
        if c in meta:
            meta[c] = clean_label(meta[c])
    pos = {s: i for i, s in enumerate(sample_ids)}
    meta = meta[meta["sample_id"].isin(pos)].reset_index(drop=True)
    missing = len(sample_ids) - len(meta)
    if missing:
        print(f"  note: {missing} beta-matrix samples have no label and are ignored")
    X = X[[pos[s] for s in meta["sample_id"]]]
    return X, meta, probes
