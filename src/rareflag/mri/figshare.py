"""Download and read the Figshare brain tumor MRI dataset (article 1512427, no account needed).

Files are MATLAB v7.3 (.mat = HDF5) with a `cjdata` struct: image (int16), label
(1 meningioma, 2 glioma, 3 pituitary), PID (patient id as char codes), tumorMask,
tumorBorder. MATLAB stores arrays column-major, so arrays read with h5py are
transposed back here.
"""

from __future__ import annotations

import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

from ..download import fetch

FILES = {
    "brainTumorDataPublic_1-766.zip": "https://ndownloader.figshare.com/files/3381290",
    "brainTumorDataPublic_767-1532.zip": "https://ndownloader.figshare.com/files/3381296",
    "brainTumorDataPublic_1533-2298.zip": "https://ndownloader.figshare.com/files/3381293",
    "brainTumorDataPublic_2299-3064.zip": "https://ndownloader.figshare.com/files/3381302",
}
LABELS = {1: "meningioma", 2: "glioma", 3: "pituitary"}


def download(raw_dir: str | Path) -> Path:
    """Fetch the four zips (~880 MB) and unpack the 3,064 slices into raw_dir/slices."""
    raw_dir = Path(raw_dir)
    slices = raw_dir / "slices"
    if slices.exists() and len(list(slices.glob("*.mat"))) == 3064:
        print("  already have all 3,064 slices")
        return slices
    for name, url in FILES.items():
        z = fetch(url, raw_dir / name)
        with zipfile.ZipFile(z) as zf:
            zf.extractall(slices)
        z.unlink()
    return slices


def read_slice(path: str | Path) -> dict:
    import h5py

    with h5py.File(path, "r") as f:
        c = f["cjdata"]
        return {
            "image": np.array(c["image"]).T.astype(np.float32),
            "mask": np.array(c["tumorMask"]).T.astype(bool),
            "label": LABELS[int(np.array(c["label"]).ravel()[0])],
            "pid": "".join(chr(int(x)) for x in np.array(c["PID"]).ravel()).strip(),
        }


def build_index(slices_dir: str | Path) -> pd.DataFrame:
    """One row per slice: slice_id, pid, label, path, height, width, tumor_pixels."""
    rows = []
    for p in sorted(Path(slices_dir).glob("*.mat"), key=lambda q: int(q.stem)):
        s = read_slice(p)
        rows.append({
            "slice_id": int(p.stem), "pid": s["pid"], "label": s["label"], "path": str(p),
            "height": s["image"].shape[0], "width": s["image"].shape[1], "tumor_pixels": int(s["mask"].sum()),
        })
    df = pd.DataFrame(rows)
    bad = df.groupby("pid")["label"].nunique()
    if (bad > 1).any():
        raise ValueError(f"patients with more than one label: {list(bad[bad > 1].index)[:5]}")
    return df
