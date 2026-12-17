import numpy as np
import pandas as pd

from rareflag.mri.bench import MRIConfig, experiments, run_all
from rareflag.mri.embed import crop_box, make_view, scale_intensity


def test_crop_box_square_inside_image_with_margin():
    m = np.zeros((512, 512), bool)
    m[100:140, 200:220] = True                      # 40 x 20 tumor
    r0, r1, c0, c1 = crop_box(m, margin=0.25)
    assert r1 - r0 == c1 - c0 == 64                 # 40 * 1.5 = 60 -> min size 64
    assert r0 <= 100 and r1 >= 140 and c0 <= 200 and c1 >= 220
    m2 = np.zeros((256, 256), bool)
    m2[0:10, 250:256] = True                        # at the corner: box must stay inside
    r0, r1, c0, c1 = crop_box(m2)
    assert 0 <= r0 < r1 <= 256 and 0 <= c0 < c1 <= 256
    assert crop_box(np.zeros((50, 60), bool)) == (0, 50, 0, 60)   # empty mask -> whole image


def test_views_and_intensity_scaling():
    rng = np.random.default_rng(0)
    img = rng.normal(500, 100, (512, 512)).astype(np.float32)
    s = scale_intensity(img)
    assert s.min() >= 0 and s.max() <= 1
    m = np.zeros_like(img, bool)
    m[200:300, 200:300] = True
    assert make_view(img, m, "full").shape == (512, 512)
    assert make_view(img, m, "crop").shape == (150, 150)


def _synthetic_meta(rng, n_pat=(30, 30, 30), slices=5):
    rows = []
    for label, n in zip(["glioma", "meningioma", "pituitary"], n_pat):
        for p in range(n):
            pid = f"MR{p:06d}" if (label == "glioma" and p % 2) else f"{label[0]}{p:05d}".replace(label[0], "1")
            pid = pid if pid.startswith("MR") else f"{hash((label, p)) % 900000 + 100000}"
            rows += [{"slice_id": len(rows) + k, "pid": pid, "label": label} for k in range(slices)]
    meta = pd.DataFrame(rows)
    meta["patient"] = meta["pid"]
    meta["site_proxy"] = np.where(meta["pid"].str.isdigit(), "numeric_ids", "MR_ids")
    return meta


def test_mri_benchmark_separates_distinct_types_and_controls_near_chance(tmp_path):
    rng = np.random.default_rng(1)
    meta = _synthetic_meta(rng)
    centers = {"glioma": rng.normal(0, 1, 64), "meningioma": rng.normal(0, 1, 64), "pituitary": rng.normal(0, 1, 64)}
    patient_offset = {p: rng.normal(0, 0.3, 64) for p in meta["patient"].unique()}
    E = np.stack([centers[l] * 3 + patient_offset[p] + rng.normal(0, 0.5, 64)
                  for l, p in zip(meta["label"], meta["patient"])])
    names = [e[0] for e in experiments(meta)]
    assert "control_site" in names and "hide_glioma/site_matched" in names
    summ = run_all(E, meta, MRIConfig(pca_components=8, n_folds=3), tmp_path, log=lambda *_: None)
    s = summ.set_index(["experiment", "method"])["patient_auroc"]
    assert s.loc["hide_meningioma/all"].max() > 0.9           # a distinct type is flagged
    assert abs(s.loc["control_random_meningioma", "mahalanobis"] - 0.5) < 0.25   # not a new type
    for f in ["per_fold.csv", "summary.csv", "summary.md", "config.json"]:
        assert (tmp_path / f).exists()
