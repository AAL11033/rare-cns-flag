"""Turn MRI slices into embeddings with a frozen pretrained image model.

Views:
  full  the whole slice
  crop  a square around the hand-drawn tumor mask, with 25% margin on each side
        (in practice a segmentation model or a radiologist would supply the region)

Models (weights downloaded from Hugging Face on first use; no remote code is executed):
  dinov2_vits14, dinov2_vitb14   general-purpose self-supervised ViTs (Meta, Apache-2.0),
                                 loaded with transformers from facebook/dinov2-small / -base
  biomedclip                     ViT-B/16 trained on PubMed figure-caption pairs (Microsoft, MIT);
                                 needs `pip install open_clip_torch`

Intensity: each slice is clipped to its 0.5-99.5 percentile range and scaled to [0, 1],
then given the normalisation the model expects.
"""

from __future__ import annotations

import time
from pathlib import Path

import numpy as np
import pandas as pd

from .figshare import read_slice

IMAGENET = ((0.485, 0.456, 0.406), (0.229, 0.224, 0.225))
CLIP = ((0.48145466, 0.4578275, 0.40821073), (0.26862954, 0.26130258, 0.27577711))
MODELS = ("dinov2_vits14", "dinov2_vitb14", "biomedclip")


def scale_intensity(img: np.ndarray) -> np.ndarray:
    lo, hi = np.percentile(img, [0.5, 99.5])
    return np.clip((img - lo) / max(hi - lo, 1e-6), 0, 1).astype(np.float32)


def crop_box(mask: np.ndarray, margin: float = 0.25, min_size: int = 64) -> tuple[int, int, int, int]:
    """Square box (r0, r1, c0, c1) around the mask, padded by `margin` of its size, kept inside the image."""
    rows, cols = np.nonzero(mask)
    h, w = mask.shape
    if len(rows) == 0:
        return 0, h, 0, w
    rc, cc = (rows.min() + rows.max()) / 2, (cols.min() + cols.max()) / 2
    side = max(rows.max() - rows.min() + 1, cols.max() - cols.min() + 1)
    side = int(min(max(side * (1 + 2 * margin), min_size), min(h, w)))
    r0 = int(np.clip(round(rc - side / 2), 0, h - side))
    c0 = int(np.clip(round(cc - side / 2), 0, w - side))
    return r0, r0 + side, c0, c0 + side


def make_view(img: np.ndarray, mask: np.ndarray, view: str) -> np.ndarray:
    img = scale_intensity(img)
    if view == "crop":
        r0, r1, c0, c1 = crop_box(mask)
        img = img[r0:r1, c0:c1]
    elif view != "full":
        raise ValueError(f"unknown view {view!r} (full or crop)")
    return img


HF_DINOV2 = {"dinov2_vits14": "facebook/dinov2-small", "dinov2_vitb14": "facebook/dinov2-base"}


def _load_model(name: str):
    if name in HF_DINOV2:
        # Weights-only load through the transformers library (safetensors, no remote code).
        from transformers import AutoModel

        model = AutoModel.from_pretrained(HF_DINOV2[name], use_safetensors=True)
        # CLS token of the last layer (after layer norm), as in the DINOv2 paper
        return model.eval(), IMAGENET, 224, lambda m, x: m(pixel_values=x).pooler_output
    if name == "biomedclip":
        import open_clip

        model, _ = open_clip.create_model_from_pretrained(
            "hf-hub:microsoft/BiomedCLIP-PubMedBERT_256-vit_base_patch16_224"
        )
        return model.eval(), CLIP, 224, lambda m, x: m.encode_image(x)
    raise ValueError(f"unknown model {name!r}; choose from {MODELS}")


class Embedder:
    """Frozen model that maps a list of 2D views (floats in [0, 1], any size) to embeddings."""

    def __init__(self, model_name: str, device: str | None = None):
        import torch

        self.device = device or ("cuda" if torch.cuda.is_available() else "cpu")
        model, (mean, std), self.size, self.forward = _load_model(model_name)
        self.model = model.to(self.device)
        self.mean = torch.tensor(mean, device=self.device).view(1, 3, 1, 1)
        self.std = torch.tensor(std, device=self.device).view(1, 3, 1, 1)
        self.name = model_name

    def __call__(self, views: list[np.ndarray], batch_size: int = 32) -> np.ndarray:
        import torch
        import torch.nn.functional as F

        out = []
        for b in range(0, len(views), batch_size):
            x = torch.cat([
                F.interpolate(torch.from_numpy(np.ascontiguousarray(v, dtype=np.float32))[None, None],
                              size=(self.size, self.size), mode="bilinear", align_corners=False)
                for v in views[b : b + batch_size]
            ]).to(self.device).expand(-1, 3, -1, -1)
            with torch.inference_mode():
                out.append(self.forward(self.model, (x - self.mean) / self.std).float().cpu().numpy())
        return np.concatenate(out)


def embed_slices(index: pd.DataFrame, model_name: str, view: str, out_path: str | Path,
                 batch_size: int = 32, device: str | None = None) -> dict:
    import torch
    import torch.nn.functional as F

    device = device or ("cuda" if torch.cuda.is_available() else "cpu")
    model, (mean, std), size, forward = _load_model(model_name)
    model = model.to(device)
    mean_t = torch.tensor(mean, device=device).view(1, 3, 1, 1)
    std_t = torch.tensor(std, device=device).view(1, 3, 1, 1)

    feats, t0 = [], time.time()
    paths = index["path"].tolist()
    for b in range(0, len(paths), batch_size):
        imgs = []
        for p in paths[b : b + batch_size]:
            s = read_slice(p)
            v = torch.from_numpy(make_view(s["image"], s["mask"], view))[None, None]
            imgs.append(F.interpolate(v, size=(size, size), mode="bilinear", align_corners=False)[0])
        x = torch.cat(imgs).to(device)[:, None].expand(-1, 3, -1, -1)
        x = (x - mean_t) / std_t
        with torch.inference_mode():
            feats.append(forward(model, x).float().cpu().numpy())
        done = min(b + batch_size, len(paths))
        print(f"\r  {model_name}/{view}: {done}/{len(paths)} slices ({time.time() - t0:.0f}s)", end="", flush=True)
    print()
    emb = np.concatenate(feats)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(out_path, emb=emb, slice_id=index["slice_id"].to_numpy(), model=model_name, view=view)
    return {"n": len(emb), "dim": emb.shape[1], "seconds": round(time.time() - t0, 1), "device": device}
