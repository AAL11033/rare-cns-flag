"""Hand-crafted 3D tumor shape and intensity features (a small, transparent radiomics set).

Only the whole-tumor mask (label > 0) is used, because the metastasis collection has no
sub-region labels. Intensities are made comparable across scanners by expressing them relative
to a ring of tissue just outside the tumor (3-8 mm), never as raw values.

Shape (from the mask on a 1 mm grid):
  log_volume              log of tumor volume in ml
  n_lesions               separate lesions of at least 0.1 ml (26-connected)
  largest_frac            share of the tumor volume in the largest lesion
  sphericity              of the largest lesion: pi^(1/3) (6V)^(2/3) / surface (voxel-face surface)
  elongation, flatness    sqrt of 2nd/1st and 3rd/1st eigenvalues of the largest lesion's coordinates
  solidity_bbox           largest lesion volume / its bounding-box volume

Intensity, for T1 post-contrast and FLAIR (prefix t1c_ / t2f_):
  rel_median              tumor median / ring median
  rel_p10, rel_p90        tumor 10th / 90th percentile / ring median
  rel_iqr                 tumor IQR / ring median
  bright_frac             share of tumor voxels above the ring's 95th percentile (enhancing-like on T1c)
  dark_frac               share of tumor voxels below the ring's 5th percentile (necrosis/cyst-like)
  skew                    skewness of tumor intensities
  grad_rel                mean gradient magnitude in the tumor / ring standard deviation (texture)
  rim_core_ratio          median of the outer 2 mm of the tumor / median of the rest (rim enhancement)

Not included on purpose: absolute position in the image, because the collections are in different
coordinate spaces (atlas vs native) and one still has the skull.
"""

from __future__ import annotations

import time
from pathlib import Path

import numpy as np
import pandas as pd

from .volumes import load_case

SHAPE = ["log_volume", "n_lesions", "largest_frac", "sphericity", "elongation", "flatness", "solidity_bbox"]
INTENSITY = ["rel_median", "rel_p10", "rel_p90", "rel_iqr", "bright_frac", "dark_frac", "skew", "grad_rel",
             "rim_core_ratio"]
FEATURES = SHAPE + [f"{s}_{f}" for s in ("t1c", "t2f") for f in INTENSITY]


def _surface_faces(mask: np.ndarray) -> int:
    m = np.pad(mask, 1)
    return int(sum(np.count_nonzero(np.diff(m.astype(np.int8), axis=a)) for a in range(3)))


def shape_features(mask: np.ndarray, min_lesion_voxels: int = 100) -> dict[str, float]:
    from scipy.ndimage import label

    lab, n = label(mask, structure=np.ones((3, 3, 3)))
    sizes = np.bincount(lab.ravel())[1:] if n else np.array([0])
    total = mask.sum()
    big = sizes[sizes >= min_lesion_voxels]
    largest = lab == (np.argmax(sizes) + 1) if n else mask
    v = largest.sum()
    out = {
        "log_volume": float(np.log(total / 1000 + 1e-3)),
        "n_lesions": float(max(len(big), 1)),
        "largest_frac": float(v / max(total, 1)),
        "sphericity": float(np.pi ** (1 / 3) * (6 * v) ** (2 / 3) / max(_surface_faces(largest), 1)),
    }
    coords = np.argwhere(largest).astype(float)
    if len(coords) >= 4:
        ev = np.sort(np.linalg.eigvalsh(np.cov(coords.T)))[::-1]
        ev = np.maximum(ev, 1e-9)
        out["elongation"] = float(np.sqrt(ev[1] / ev[0]))
        out["flatness"] = float(np.sqrt(ev[2] / ev[0]))
        ext = coords.max(0) - coords.min(0) + 1
        out["solidity_bbox"] = float(v / np.prod(ext))
    else:
        out.update(elongation=1.0, flatness=1.0, solidity_bbox=1.0)
    return out


def intensity_features(img: np.ndarray, mask: np.ndarray, ring_mm=(3, 8)) -> dict[str, float]:
    from scipy.ndimage import binary_dilation, binary_erosion, sobel
    from scipy.stats import skew

    inner = binary_dilation(mask, iterations=ring_mm[0])
    outer = binary_dilation(mask, iterations=ring_mm[1])
    ring = outer & ~inner & (img > 0)
    t = img[mask]
    r = img[ring]
    if t.size < 10 or r.size < 50:
        return {f: np.nan for f in INTENSITY}
    rm = max(float(np.median(r)), 1e-6)
    rs = max(float(r.std()), 1e-6)
    lo, hi = np.percentile(r, [5, 95])
    grad = np.sqrt(sum(sobel(img, axis=a) ** 2 for a in range(3)))
    core = binary_erosion(mask, iterations=2)
    rim = mask & ~core
    rim_core = (np.median(img[rim]) / max(np.median(img[core]), 1e-6)) if core.sum() >= 10 and rim.sum() >= 10 else 1.0
    return {
        "rel_median": float(np.median(t) / rm),
        "rel_p10": float(np.percentile(t, 10) / rm),
        "rel_p90": float(np.percentile(t, 90) / rm),
        "rel_iqr": float(np.subtract(*np.percentile(t, [75, 25])) / rm),
        "bright_frac": float((t > hi).mean()),
        "dark_frac": float((t < lo).mean()),
        "skew": float(skew(t)),
        "grad_rel": float(grad[mask].mean() / rs),
        "rim_core_ratio": float(rim_core),
    }


def _bbox(mask: np.ndarray, pad: int = 12):
    idx = np.argwhere(mask)
    lo = np.maximum(idx.min(0) - pad, 0)
    hi = np.minimum(idx.max(0) + pad + 1, mask.shape)
    return tuple(slice(a, b) for a, b in zip(lo, hi))


def case_features(row) -> dict[str, float]:
    v = load_case(row)
    m = v["seg"]
    if not m.any():
        raise ValueError("empty tumor mask")
    out = shape_features(m)
    box = _bbox(m)  # intensity work on the tumor's neighbourhood only: much faster
    for s in ("t1c", "t2f"):
        for k, val in intensity_features(v[s][box], m[box]).items():
            out[f"{s}_{k}"] = val
    return out


def _one(row: dict):
    try:
        return row["case"], case_features(row), None
    except Exception as e:  # report and skip
        return row["case"], None, f"{type(e).__name__}: {e}"


def feature_table(cases: pd.DataFrame, out_path: str | Path, n_jobs: int = 6, log=print) -> dict:
    """Features for every case -> npz (emb = feature matrix, case) plus a readable CSV next to it."""
    from joblib import Parallel, delayed

    t0 = time.time()
    res = Parallel(n_jobs=n_jobs)(delayed(_one)(r) for r in cases.to_dict("records"))
    ok = [(c, f) for c, f, e in res if f is not None]
    for c, _, e in res:
        if e:
            log(f"  skip {c}: {e}")
    df = pd.DataFrame([f for _, f in ok], index=[c for c, _ in ok])[FEATURES]
    n_nan = int(df.isna().sum().sum())
    df = df.fillna(df.median())  # rare: ring too small; median-fill so the case stays in
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(out_path, emb=df.to_numpy(float), case=np.array(df.index, dtype=str), features=np.array(FEATURES))
    df.rename_axis("case").to_csv(out_path.with_suffix(".csv"))
    return {"n": len(df), "skipped": len(cases) - len(df), "features": len(FEATURES), "nan_filled": n_nan,
            "seconds": round(time.time() - t0, 1)}


def univariate_auroc(feat_csv: str | Path, cases_csv: str | Path) -> pd.DataFrame:
    """For each tumor type: AUROC of each feature for 'this type vs all others' (0.5 = no signal;
    values far below 0.5 mean the feature is lower in this type). Patient-level mean."""
    from sklearn.metrics import roc_auc_score

    f = pd.read_csv(feat_csv, index_col="case")
    c = pd.read_csv(cases_csv, dtype=str).set_index("case").loc[f.index]
    f = f.groupby(c["patient"].to_numpy()).mean()
    lab = c.groupby("patient")["label"].first().loc[f.index]
    return pd.DataFrame({t: {col: roc_auc_score(lab == t, f[col]) for col in f} for t in sorted(lab.unique())})
