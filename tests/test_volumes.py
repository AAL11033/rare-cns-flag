from pathlib import Path

import numpy as np
import pandas as pd
import pytest

nib = pytest.importorskip("nibabel")

from rareflag.mri.bench import MRIConfig, experiments_by_site, run_all
from rareflag.mri.volumes import case_views, embed_cases, find_cases, index_collection, load_case, tumor_slices


def _write(path, vol):
    path.parent.mkdir(parents=True, exist_ok=True)
    nib.save(nib.Nifti1Image(vol.astype(np.float32), np.eye(4)), str(path))


def _make_case(folder, case, style, shape=(40, 48, 30), seg_shape=None, z=(10, 20), brightness=1.0, rng=None):
    rng = rng or np.random.default_rng(0)
    t1c = rng.normal(100, 10, shape) * brightness
    t2f = rng.normal(80, 10, shape) * brightness
    seg = np.zeros(seg_shape or shape)
    sx, sy, sz = (np.array(seg.shape) / np.array(shape))
    seg[int(15 * sx):int(25 * sx), int(18 * sy):int(30 * sy), int(z[0] * sz):int(z[1] * sz)] = 2
    names = {"brats": ("-t1c", "-t2f", "-seg"), "lung": ("_t1ce_img", "_flair_img", "_seg")}[style]
    for vol, suf in zip((t1c, t2f, seg), names):
        _write(folder / f"{case}{suf}.nii.gz", vol)


def test_find_cases_both_naming_styles_and_incomplete(tmp_path):
    _make_case(tmp_path / "a" / "BraTS-PED-00001-000", "BraTS-PED-00001-000", "brats")
    _make_case(tmp_path / "b", "Mets_005", "lung")
    _write(tmp_path / "c" / "BraTS-PED-00009-000-t1c.nii.gz", np.zeros((4, 4, 4)))  # no FLAIR, no mask
    _write(tmp_path / "c" / "README.nii.gz", np.zeros((4, 4, 4)))                    # unrelated file
    df = find_cases(tmp_path)
    assert sorted(df["case"]) == ["BraTS-PED-00001-000", "Mets_005"]
    assert len(df.attrs["skipped"]) == 1


def test_load_case_resamples_mask_and_picks_tumor_slices(tmp_path):
    _make_case(tmp_path, "X-001", "brats", shape=(40, 48, 30), seg_shape=(20, 24, 15), z=(10, 20))
    vols = load_case(find_cases(tmp_path).iloc[0])
    assert vols["seg"].shape == vols["t1c"].shape and vols["seg"].dtype == bool
    zs = tumor_slices(vols["seg"], n=5)
    assert len(zs) == 5 and zs.min() >= 9 and zs.max() <= 20 and len(set(zs)) == 5
    views = case_views(vols, n_slices=5)
    assert set(views) == {"t1c", "t2f"} and len(views["t1c"]) == 5
    assert all(v.min() >= 0 and v.max() <= 1 for v in views["t1c"])
    assert tumor_slices(np.zeros((5, 5, 5), bool)).size == 0


def test_index_collection_site_from_metadata(tmp_path):
    for i in range(3):
        _make_case(tmp_path / "d", f"BraTS-PED-0000{i}-000", "brats")
    md = tmp_path / "md.tsv"
    pd.DataFrame({"BraTS-SubjectID": ["BraTS-PED-00000-000", "BraTS-PED-00001-000"],
                  "Organization": ["CHOP", "Yale"]}).to_csv(md, sep="\t", index=False)
    df = index_collection(tmp_path / "d", "pediatric_hgg", "BraTS-PEDs", md)
    assert list(df["patient"]) == ["BraTS-PEDs:BraTS-PED-00000", "BraTS-PEDs:BraTS-PED-00001", "BraTS-PEDs:BraTS-PED-00002"]
    assert list(df["site"]) == ["BraTS-PEDs:CHOP", "BraTS-PEDs:Yale", "BraTS-PEDs"]


def test_embed_cases_with_stub_model(tmp_path):
    for i in range(2):
        _make_case(tmp_path / "e", f"C-00{i}", "brats", brightness=1 + i)
    cases = find_cases(tmp_path / "e")
    stub = lambda views: np.stack([[v.mean(), v.std(), v.shape[0]] for v in views])  # 3-dim "embedding"
    info = embed_cases(cases, "stub", tmp_path / "emb.npz", n_slices=3, embedder=stub, log=lambda *a, **k: None)
    assert info["n"] == 2 and info["dim"] == 6
    with np.load(tmp_path / "emb.npz") as z:
        assert list(z["case"]) == ["C-000", "C-001"] and z["emb"].shape == (2, 6)


def test_experiments_by_site_and_end_to_end(tmp_path):
    rng = np.random.default_rng(3)
    rows = []
    for label, sites in [("glioma", ["A", "B"]), ("mets", ["C"]), ("peds", ["D", "E"])]:
        for s in sites:
            rows += [{"case": f"{label}{s}{i}", "label": label, "site": s, "patient": f"{label}{s}{i}"} for i in range(25)]
    meta = pd.DataFrame(rows)
    centers = {l: rng.normal(0, 1, 32) * 3 for l in meta["label"].unique()}
    site_shift = {s: rng.normal(0, 0.3, 32) for s in meta["site"].unique()}
    E = np.stack([centers[l] + site_shift[s] + rng.normal(0, 1, 32) for l, s in zip(meta["label"], meta["site"])])
    names = [e[0] for e in experiments_by_site(meta)]
    assert "site_glioma:A" in names and "site_peds:E" in names and not any(n.startswith("site_mets") for n in names)
    summ = run_all(E, meta, MRIConfig(pca_components=8, n_folds=3), tmp_path / "out", log=lambda *_: None,
                   experiments_fn=experiments_by_site)
    s = summ.set_index(["experiment", "method"])["patient_auroc"]
    assert s.loc["hide_mets", "mahalanobis"] > 0.9
    assert s.loc["hide_mets", "mahalanobis"] > s.loc["site_glioma:A", "mahalanobis"]


def test_single_type_runs_site_and_random_controls_only(tmp_path):
    rng = np.random.default_rng(4)
    meta = pd.DataFrame([{"case": f"{s}{i}", "label": "peds", "site": s, "patient": f"{s}{i}"}
                         for s in ["A", "B", "C"] for i in range(20)])
    shift = {"A": 0.0, "B": 0.0, "C": 3.0}  # site C looks different
    E = np.stack([rng.normal(shift[s], 1, 16) for s in meta["site"]])
    names = [e[0] for e in experiments_by_site(meta)]
    assert not any(n.startswith("hide_") for n in names)
    summ = run_all(E, meta, MRIConfig(pca_components=4, n_folds=3), tmp_path, log=lambda *_: None,
                   experiments_fn=experiments_by_site)
    assert set(summ["method"]) == {"mahalanobis", "knn"}
    s = summ.set_index(["experiment", "method"])["patient_auroc"]
    assert s.loc["site_peds:C", "mahalanobis"] > 0.9 and s.loc["site_peds:A", "mahalanobis"] < 0.8
    assert "–" not in (tmp_path / "summary.md").read_text(encoding="utf-8")


def test_two_types_mixes_distance_only_and_full_rows(tmp_path):
    rng = np.random.default_rng(5)
    meta = pd.DataFrame([{"case": f"{l}{s}{i}", "label": l, "site": s, "patient": f"{l}{s}{i}"}
                         for l, sites in [("a", ["X", "Y"]), ("b", ["Z"])] for s in sites for i in range(15)])
    E = np.stack([rng.normal(3 if l == "b" else 0, 1, 16) for l in meta["label"]])
    summ = run_all(E, meta, MRIConfig(pca_components=4, n_folds=3), tmp_path, log=lambda *_: None,
                   experiments_fn=experiments_by_site)
    assert "msp" not in set(summ.loc[summ.experiment == "hide_a", "method"])
    assert "msp" in set(summ.loc[summ.experiment == "site_a:X", "method"])
    md = (tmp_path / "summary.md").read_text(encoding="utf-8")
    assert "| hide_a |" in md and "–" in md


def test_mets_lung_naming_core_mask_ignored_and_patient_from_folder(tmp_path):
    rng = np.random.default_rng(6)
    pdir = tmp_path / "YG_PATIENT1"
    for study in ["YG_STUDYA", "YG_STUDYB"]:
        _make_case(pdir, study, "lung", rng=rng)                       # writes _t1ce_img, _flair_img, _seg
        (pdir / f"{study}_seg.nii.gz").rename(pdir / f"{study}_whole_seg.nii.gz")
        _write(pdir / f"{study}_core_seg.nii.gz", np.zeros((40, 48, 30)))
    df = find_cases(tmp_path)
    assert sorted(df["case"]) == ["YG_STUDYA", "YG_STUDYB"]
    assert all(Path(x).name.endswith("_whole_seg.nii.gz") for x in df["seg"])
    idx = index_collection(tmp_path, "metastasis", "Mets", patient_from="folder", site="Yale")
    assert set(idx["patient"]) == {"Mets:YG_PATIENT1"} and set(idx["site"]) == {"Yale"}


def test_resampling_to_1mm_and_masked_context(tmp_path):
    # 0.5 mm in-plane case: after loading at 1 mm the grid halves in-plane
    rng = np.random.default_rng(7)
    shape = (80, 96, 30)
    seg = np.zeros(shape); seg[30:50, 36:60, 10:20] = 1
    aff = np.diag([0.5, 0.5, 1.0, 1.0])
    for suf, vol in [("-t1c", rng.normal(100, 10, shape)), ("-t2f", rng.normal(80, 10, shape)), ("-seg", seg)]:
        (tmp_path / "c").mkdir(exist_ok=True)
        nib.save(nib.Nifti1Image(vol.astype(np.float32), aff), str(tmp_path / "c" / f"H-001{suf}.nii.gz"))
    row = find_cases(tmp_path).iloc[0]
    v = load_case(row)
    assert v["t1c"].shape == (40, 48, 30) and v["seg"].shape == (40, 48, 30)
    assert 10 * 12 * 10 * 0.8 < v["seg"].sum() < 10 * 12 * 10 * 1.2       # 10 x 12 mm x 10 slices
    assert load_case(row, spacing=None)["t1c"].shape == shape
    crop = case_views(v, 3, context="crop")["t1c"][0]
    masked = case_views(v, 3, context="masked")["t1c"][0]
    assert crop.shape == masked.shape
    assert (masked == 0).mean() > (crop == 0).mean()                      # outside the margin is blanked
    with pytest.raises(ValueError):
        case_views(v, 3, context="nope")


def test_same_site_hide_experiments(tmp_path):
    rng = np.random.default_rng(8)
    rows = [{"case": f"{l}{s}{i}", "label": l, "site": s, "patient": f"{l}{s}{i}"}
            for l, s in [("glioma", "Africa"), ("other", "Africa"), ("mets", "Yale"), ("peds", "CHOP")] for i in range(15)]
    meta = pd.DataFrame(rows)
    exps = {e[0]: e for e in experiments_by_site(meta)}
    assert "hide_glioma@Africa" in exps and "hide_other@Africa" in exps and not any("@Yale" in k for k in exps)
    _, inc, hid, _ = exps["hide_other@Africa"]
    assert set(meta.loc[inc, "site"]) == {"Africa"} and set(meta.loc[hid, "label"]) == {"other"}
    E = np.stack([rng.normal({"glioma": 0, "other": 3, "mets": -3, "peds": 6}[l], 1, 16) for l in meta["label"]])
    summ = run_all(E, meta, MRIConfig(pca_components=4, n_folds=3), tmp_path, log=lambda *_: None,
                   experiments_fn=experiments_by_site)
    assert summ.set_index(["experiment", "method"]).loc[("hide_other@Africa", "mahalanobis"), "patient_auroc"] > 0.9


def test_shape_features_on_known_shapes():
    from rareflag.mri.features import shape_features

    z, y, x = np.ogrid[:60, :60, :60]
    ball = (z - 30) ** 2 + (y - 30) ** 2 + (x - 30) ** 2 <= 15 ** 2
    f = shape_features(ball)
    assert f["n_lesions"] == 1 and f["largest_frac"] == 1.0
    assert abs(np.exp(f["log_volume"]) - 4 / 3 * np.pi * 15 ** 3 / 1000) < 1.0     # about 14.1 ml
    assert 0.55 < f["sphericity"] < 0.75          # voxel-face surface overestimates area by about 1.5x
    assert f["elongation"] > 0.95 and f["flatness"] > 0.95
    rod = np.zeros((60, 60, 60), bool); rod[5:55, 28:32, 28:32] = True
    assert shape_features(rod)["elongation"] < 0.2
    three = np.zeros((60, 60, 60), bool)
    for c in (10, 30, 50):
        three[c - 4:c + 4, 26:34, 26:34] = True                                      # 3 lesions of 512 voxels
    g = shape_features(three)
    assert g["n_lesions"] == 3 and abs(g["largest_frac"] - 1 / 3) < 0.01


def test_intensity_features_relative_to_ring():
    from rareflag.mri.features import intensity_features

    rng = np.random.default_rng(9)
    img = rng.normal(100, 5, (50, 50, 50))
    mask = np.zeros_like(img, bool); mask[20:30, 20:30, 20:30] = True
    img[mask] = 300                                                                   # bright tumor
    f = intensity_features(img, mask)
    assert abs(f["rel_median"] - 3.0) < 0.1 and f["bright_frac"] == 1.0 and f["dark_frac"] == 0.0
    # scaling the whole image (another scanner) leaves relative features unchanged
    g = intensity_features(img * 7.5, mask)
    assert all(abs(f[k] - g[k]) < 1e-6 for k in ("rel_median", "rel_iqr", "bright_frac", "grad_rel", "rim_core_ratio"))
    shell = mask.copy(); shell[22:28, 22:28, 22:28] = False
    img2 = img.copy(); img2[mask] = 120; img2[shell] = 300                            # ring-enhancing lesion
    assert intensity_features(img2, mask)["rim_core_ratio"] > 2


def test_feature_table_end_to_end(tmp_path):
    from rareflag.mri.features import FEATURES, feature_table

    for i in range(3):
        _make_case(tmp_path / "f", f"F-00{i}", "brats", rng=np.random.default_rng(i))
    info = feature_table(find_cases(tmp_path / "f"), tmp_path / "feat.npz", n_jobs=1, log=lambda *a: None)
    assert info["n"] == 3 and info["features"] == len(FEATURES)
    with np.load(tmp_path / "feat.npz") as z:
        assert z["emb"].shape == (3, len(FEATURES)) and np.isfinite(z["emb"]).all()
        assert list(z["case"]) == ["F-000", "F-001", "F-002"]          # loads without allow_pickle
