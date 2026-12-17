"""3D MRI cases (BraTS-style NIfTI) -> one embedding per case.

A case is a folder of NIfTI files for one scan session: sequences plus a tumor mask.
Supported file naming (matched on the end of the file name, case-insensitive):

  BraTS 2023+  <case>-t1c.nii.gz  <case>-t2f.nii.gz  <case>-t1n / -t2w  <case>-seg.nii.gz
               (BraTS-PEDs, BraTS-Africa, BraTS-GLI/MEN/METS, UCSD-BMETS)
  older BraTS  <case>_t1ce.nii.gz <case>_flair.nii.gz <case>_seg.nii.gz
  Brain-Mets-Lung-MRI-Path-Segs   <case>_t1ce_img.nii.gz <case>_flair_img.nii.gz + a mask file

Per case: reorient to RAS, find the axial slices with the largest tumor area (from the mask),
crop each slice around the tumor (same crop as the 2D work), embed every crop with a frozen
model, average over slices, and concatenate the sequences: [t1c | t2f].
Only T1 post-contrast and FLAIR are used, because every collection has those two.
"""

from __future__ import annotations

import re
import time
from pathlib import Path

import numpy as np
import pandas as pd

from .embed import crop_box, scale_intensity

SEQ_PATTERNS = {
    "t1c": [r"[-_]t1c\.nii(\.gz)?$", r"[-_]t1ce\.nii(\.gz)?$", r"[-_]t1ce_img\.nii(\.gz)?$", r"[-_]t1gd\.nii(\.gz)?$"],
    "t2f": [r"[-_]t2f\.nii(\.gz)?$", r"[-_]flair\.nii(\.gz)?$", r"[-_]flair_img\.nii(\.gz)?$", r"[-_]fla\.nii(\.gz)?$"],
    # whole-tumor masks first: "<case>_whole_seg" must not be read as case "<case>_whole"
    "seg": [r"[-_]whole_seg\.nii(\.gz)?$", r"[-_]seg\.nii(\.gz)?$", r"[-_]seg_.*\.nii(\.gz)?$", r"[-_](whole_?tumor|wt)[^/\\]*\.nii(\.gz)?$",
            r"[-_]mask\.nii(\.gz)?$", r"[-_]tumor_?(seg|mask)\.nii(\.gz)?$"],
}
SEQUENCES = ("t1c", "t2f")


IGNORE = [r"[-_]core_seg\.nii(\.gz)?$"]  # partial-tumor masks (Brain-Mets-Lung); the whole-tumor mask is used


def _match(name: str) -> tuple[str, str] | None:
    low = name.lower()
    if any(re.search(p, low) for p in IGNORE):
        return None
    for seq, pats in SEQ_PATTERNS.items():
        for p in pats:
            m = re.search(p, low)
            if m:
                return seq, name[: m.start()]
    return None


def find_cases(root: str | Path) -> pd.DataFrame:
    """One row per case with the paths of t1c, t2f and seg. Cases missing any of them are dropped
    (and counted in the `skipped` attribute of the result)."""
    found: dict[str, dict] = {}
    for p in Path(root).rglob("*.nii*"):
        hit = _match(p.name)
        if hit is None:
            continue
        seq, case = hit
        key = str(p.parent / case)
        row = found.setdefault(key, {"case": case, "folder": str(p.parent)})
        if seq == "seg" and "seg" in row:  # several mask files: prefer the one that looks like a full label map
            if "seg" in p.name.lower() and "seg" not in Path(row["seg"]).name.lower():
                row["seg"] = str(p)
            continue
        row[seq] = str(p)
    df = pd.DataFrame(found.values())
    need = ["t1c", "t2f", "seg"]
    for c in need:
        if c not in df:
            df[c] = None
    ok = df[need].notna().all(axis=1)
    out = df[ok].sort_values("case").reset_index(drop=True)
    out.attrs["skipped"] = df[~ok].to_dict("records")
    return out


def index_collection(root: str | Path, label: str, collection: str, metadata: str | Path | None = None,
                     id_col: str = "BraTS-SubjectID", site_col: str | None = "Organization",
                     fallback_site_col: str | None = "Source", patient_from: str = "case",
                     site: str | None = None) -> pd.DataFrame:
    """Cases of one collection with label, collection, patient and site.
    patient = case id without a trailing timepoint (e.g. BraTS-PED-00001-000 -> BraTS-PED-00001).
    site = the metadata's site column; where that is blank, its fallback column (e.g. the source
    consortium); else `site` if given, else the collection name.
    patient_from="folder" takes the patient from the case's parent folder name instead (for
    collections that keep several scans of one patient in one folder)."""
    df = find_cases(root)
    skipped = df.attrs.get("skipped", [])
    df["label"], df["collection"] = label, collection
    if patient_from == "folder":
        df["patient"] = collection + ":" + df["folder"].map(lambda f: Path(f).name)
    else:
        df["patient"] = collection + ":" + df["case"].str.replace(r"[-_]\d{3}$", "", regex=True)
    default_site = site or collection
    df["site"] = default_site
    if metadata is not None:
        md = pd.read_csv(metadata, sep="\t" if str(metadata).endswith((".tsv", ".txt")) else ",", dtype=str)
        if site_col and site_col in md and id_col in md:
            md = md.set_index(id_col)
            site = md[site_col]
            if fallback_site_col and fallback_site_col in md:
                site = site.fillna(md[fallback_site_col])
            site = site.dropna()
            hit = df["case"].map(site)
            df["site"] = (collection + ":" + hit).where(hit.notna(), default_site)
    df.attrs["skipped"] = skipped
    return df


def load_case(row: pd.Series | dict, spacing: float | None = 1.0) -> dict[str, np.ndarray]:
    """Volumes reoriented to RAS (axis 2 = inferior->superior), as float32; mask as bool.
    FLAIR and mask are put on the T1c grid (nearest neighbour) if shapes differ; then everything is
    resampled to `spacing` mm voxels (linear for images, nearest for the mask) unless already within
    5%, so a crop of N pixels covers the same physical size in every collection."""
    import nibabel as nib
    from scipy.ndimage import zoom

    out = {}
    for k in ("t1c", "t2f", "seg"):
        img = nib.as_closest_canonical(nib.load(row[k]))
        out[k] = np.asarray(img.dataobj, dtype=np.float32)
        if k == "t1c":
            zooms = np.array(img.header.get_zooms()[:3], dtype=float)
    ref = out["t1c"].shape
    for k in ("t2f", "seg"):
        if out[k].shape != ref:
            out[k] = _resize_nearest(out[k], ref)
    if spacing is not None and np.any(np.abs(zooms / spacing - 1) > 0.05):
        f = zooms / spacing
        out["t1c"] = zoom(out["t1c"], f, order=1)
        out["t2f"] = zoom(out["t2f"], f, order=1)
        out["seg"] = zoom((out["seg"] > 0).astype(np.uint8), f, order=0)
    out["seg"] = out["seg"] > 0
    return out


def _resize_nearest(vol: np.ndarray, shape: tuple[int, ...]) -> np.ndarray:
    idx = [np.minimum((np.arange(n) * vol.shape[i] / n).astype(int), vol.shape[i] - 1) for i, n in enumerate(shape)]
    return vol[np.ix_(*idx)]


def tumor_slices(mask: np.ndarray, n: int = 5, min_pixels: int = 20, min_frac: float = 0.25) -> np.ndarray:
    """Indices of up to n axial slices (axis 2), evenly spread over the slices whose tumor area is at
    least `min_frac` of the largest slice's area (so the thin top and bottom edges are left out)."""
    area = mask.sum(axis=(0, 1))
    cand = np.flatnonzero(area >= max(min_pixels, min_frac * area.max()))
    if len(cand) == 0:
        cand = np.flatnonzero(area > 0)
    if len(cand) == 0:
        return np.array([], dtype=int)
    if len(cand) <= n:
        return cand
    # evenly spaced through the tumor's extent, which covers more of it than the n largest neighbours
    return cand[np.linspace(0, len(cand) - 1, n).round().astype(int)]


CONTEXTS = ("crop", "masked")


def case_views(vols: dict[str, np.ndarray], n_slices: int = 5, sequences=SEQUENCES, context: str = "crop",
               margin_px: int = 5) -> dict[str, list[np.ndarray]]:
    """For each sequence, the tumor-centred 2D crops of the chosen axial slices (scaled to [0, 1]).

    context="crop":   the square around the tumor as it is (brain, and skull where not stripped);
                      intensities scaled on the slice's non-zero voxels.
    context="masked": everything further than `margin_px` from the tumor is set to 0 and intensities
                      are scaled on the kept region only, so skull stripping and the surrounding
                      anatomy cannot influence the embedding."""
    from scipy.ndimage import binary_dilation

    if context not in CONTEXTS:
        raise ValueError(f"context must be one of {CONTEXTS}")
    zs = tumor_slices(vols["seg"], n_slices)
    views = {s: [] for s in sequences}
    for z in zs:
        m = vols["seg"][:, :, z]
        r0, r1, c0, c1 = crop_box(m)
        keep = binary_dilation(m, iterations=margin_px) if context == "masked" else None
        for s in sequences:
            sl = vols[s][:, :, z]
            ref = sl[keep] if keep is not None else sl[sl > 0]
            lo, hi = (np.percentile(ref, [0.5, 99.5]) if ref.size > 100 else np.percentile(sl, [0.5, 99.5]))
            v = np.clip((sl - lo) / max(hi - lo, 1e-6), 0, 1)
            if keep is not None:
                v = np.where(keep, v, 0.0)
            views[s].append(np.rot90(v[r0:r1, c0:c1]).astype(np.float32))  # RAS -> radiological-looking
    return views


def embed_cases(cases: pd.DataFrame, model_name: str, out_path: str | Path, n_slices: int = 5,
                embedder=None, log=print, context: str = "crop", spacing: float | None = 1.0) -> dict:
    """Embed every case; writes npz with emb (cases x [len(SEQUENCES) * dim]), case, n_slices_used."""
    from .embed import Embedder

    emb_fn = embedder or Embedder(model_name)
    rows, used, keep, t0 = [], [], [], time.time()
    for i, r in cases.iterrows():
        try:
            views = case_views(load_case(r, spacing), n_slices, context=context)
        except Exception as e:  # unreadable file: report and skip
            log(f"\n  skip {r['case']}: {type(e).__name__}: {e}")
            continue
        k = len(views[SEQUENCES[0]])
        if k == 0:
            log(f"\n  skip {r['case']}: empty tumor mask")
            continue
        flat = [v for s in SEQUENCES for v in views[s]]
        e = emb_fn(flat)
        rows.append(np.concatenate([e[j * k : (j + 1) * k].mean(0) for j in range(len(SEQUENCES))]))
        used.append(k)
        keep.append(r["case"])
        log(f"\r  {model_name}: {len(keep)}/{len(cases)} cases ({time.time() - t0:.0f}s)", end="")
    log("")
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(out_path, emb=np.stack(rows), case=np.array(keep), n_slices_used=np.array(used),
             model=model_name, sequences=np.array(SEQUENCES), context=context, spacing=-1 if spacing is None else spacing)
    return {"n": len(keep), "skipped": len(cases) - len(keep), "dim": int(np.stack(rows).shape[1]),
            "seconds": round(time.time() - t0, 1)}
