import numpy as np
import pandas as pd
import pytest

from rareflag import ood
from rareflag.benchmark import BenchConfig, Holdout, resolve_holdouts, run_benchmark, top_variance_columns
from rareflag.metadata import parse_series_matrix
from rareflag.preprocess import build_feature_pool, load_dataset
from rareflag.synthetic import make_synthetic, write_geo_like


@pytest.fixture(scope="module")
def geo(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("geo")
    X, meta = make_synthetic(n_features=800, seed=1)
    files = write_geo_like(tmp, X, meta)
    return tmp, X, meta, files


def test_series_matrix_parse(geo):
    _, X, meta, files = geo
    s = parse_series_matrix(files["series_matrix"])
    assert len(s) == len(meta)
    assert set(s.columns) >= {"sample_id", "label", "family", "material"}
    merged = s.merge(meta, on="sample_id", suffixes=("", "_true"))
    assert (merged["label"] == merged["label_true"]).all()
    assert (merged["family"] == merged["family_true"]).all()


def test_pool_drops_bad_probes_and_keeps_top_variance(geo):
    tmp, X, meta, files = geo
    exclude = {"cg00000003"}
    stats = build_feature_pool(files["beta"], tmp / "pool.npz", exclude=exclude, pool_size=300, chunksize=97)
    assert stats["dropped_non_cg"] == 2          # rs and ch probes
    assert stats["dropped_excluded"] == 1
    assert stats["dropped_missing"] == 1         # cg99999999 has 20% NaN
    with np.load(tmp / "pool.npz") as z:
        probes, var, Xp = z["probes"], z["variance"], z["X"]
    assert Xp.shape == (len(meta), 300)
    assert "cg00000003" not in set(probes) and "cg99999999" not in set(probes)
    # pool equals the true top-300 by variance (values written at 6 decimals)
    keep = [j for j in range(X.shape[1]) if j != 3]
    true_var = X[:, keep].astype(np.float64).var(0)
    true_top = {f"cg{keep[j]:08d}" for j in np.argsort(-true_var)[:300]}
    assert len(true_top & set(probes)) >= 295
    assert np.all(np.diff(var) <= 1e-12)         # sorted descending


def test_pool_variance_can_ignore_samples(tmp_path):
    X, meta = make_synthetic(n_features=400, seed=4)
    hidden = meta["label"] == "FAR"
    X[hidden.to_numpy(), :50] = 1.0                    # probes 0-49 vary only because of FAR
    X[~hidden.to_numpy(), :50] = 0.0
    files = write_geo_like(tmp_path, X, meta, extra_probes=False)
    build_feature_pool(files["beta"], tmp_path / "with.npz", pool_size=60)
    build_feature_pool(files["beta"], tmp_path / "without.npz", pool_size=60,
                       variance_exclude_samples=set(meta.loc[hidden, "sample_id"]))
    with np.load(tmp_path / "with.npz") as a, np.load(tmp_path / "without.npz") as b:
        target = {f"cg{i:08d}" for i in range(50)}
        assert len(target & set(a["probes"])) == 50
        assert len(target & set(b["probes"])) == 0
        assert b["X"].shape[0] == len(meta)            # hidden samples still in the pool


def test_load_dataset_aligns_labels(geo):
    tmp, X, meta, files = geo
    parse_series_matrix(files["series_matrix"]).to_csv(tmp / "samples.csv", index=False)
    build_feature_pool(files["beta"], tmp / "pool2.npz", pool_size=100)
    Xp, m, probes = load_dataset(tmp / "pool2.npz", tmp / "samples.csv")
    j = int(probes[0][2:])
    order = meta.set_index("sample_id").loc[m["sample_id"]].index
    expect = pd.Series(X[:, j], index=meta["sample_id"]).loc[order].to_numpy()
    assert np.allclose(Xp[:, 0], expect, atol=1e-5)


def test_ood_scores_direction():
    peaked = np.array([[10.0, 0, 0]])
    flat = np.array([[0.0, 0, 0]])
    assert ood.score_msp(flat)[0] > ood.score_msp(peaked)[0]
    assert ood.score_energy(flat)[0] > ood.score_energy(peaked)[0]
    known, unknown = np.zeros(100), np.ones(50)
    assert ood.auroc(known, unknown) == 1.0
    assert ood.detection_at_false_alarm(known + np.linspace(0, 0.1, 100), unknown) == 1.0


def test_top_variance_columns_uses_given_rows():
    X = np.zeros((10, 5), np.float32)
    X[:5, 0] = [0, 1, 0, 1, 0]      # varies only in rows 0-4
    X[5:, 1] = [0, 1, 0, 1, 0]      # varies only in rows 5-9
    assert list(top_variance_columns(X, np.arange(5), 1)) == [0]
    assert list(top_variance_columns(X, np.arange(5, 10), 1)) == [1]


def test_benchmark_end_to_end(tmp_path):
    X, meta = make_synthetic(n_features=1500, seed=2)
    holdouts = resolve_holdouts(meta, classes=["FAR", "FAMA, C1", "NOT_A_CLASS"], families=["FAMB"])
    assert [h.name for h in holdouts] == ["FAR", "FAMA, C1", "FAMB"]
    cfg = BenchConfig(k_features=500, pca_components=16, repeats=2)
    summary = run_benchmark(X, meta, holdouts, cfg, tmp_path, log=lambda *_: None)
    for f in ["config.json", "per_repeat.csv", "predictions.csv", "summary.csv", "summary.md"]:
        assert (tmp_path / f).exists()
    per = pd.read_csv(tmp_path / "per_repeat.csv")
    assert len(per) == 3 * 2 * 4  # holdouts x repeats x methods
    assert (per["known_bal_acc"] > 0.9).all()
    far = summary[(summary.holdout == "FAR")]
    assert far["auroc_mean"].max() > 0.95     # a very distinct hidden class is easy to flag
    preds = pd.read_csv(tmp_path / "predictions.csv")
    # held-out labels never appear as predictions
    for h in holdouts:
        sub = preds[preds.holdout == h.name]
        col = sub["true_label"] if h.kind == "class" else sub["true_label"].str.split(",").str[0]
        assert not set(sub["predicted_label"]) & set(col)


@pytest.mark.parametrize("model,methods", [("rf", 3), ("rf_cal", 4)])
def test_forest_models_run(tmp_path, model, methods):
    X, meta = make_synthetic(n_features=600, seed=5)
    holdouts = resolve_holdouts(meta, classes=["FAR"])
    cfg = BenchConfig(model=model, k_features=300, pca_components=16, repeats=1, n_estimators=100)
    summary = run_benchmark(X, meta, holdouts, cfg, tmp_path, log=lambda *_: None)
    assert summary["method"].nunique() == methods       # rf has no energy score
    assert summary["known_bal_acc"].min() > 0.9
    assert summary.loc[summary.method == "msp", "auroc_mean"].item() > 0.9


def test_calibrated_forest_probabilities_are_sane():
    from rareflag.models import make_model
    from scipy.special import softmax

    X, meta = make_synthetic(n_features=400, seed=6)
    m = make_model("rf_cal", n_estimators=100).fit(X[:300], meta["label"][:300].to_numpy())
    p = softmax(m.logits(X[300:]), axis=1)
    assert np.allclose(p.sum(1), 1)
    acc = (m.classes_[p.argmax(1)] == meta["label"][300:].to_numpy()).mean()
    assert acc > 0.9


def test_tail_combiner():
    rng = np.random.default_rng(0)
    cal = {"a": rng.normal(0, 1, 500), "b": rng.normal(100, 10, 500)}   # very different scales
    comb = ood.TailCombiner(("a", "b")).fit(cal)
    q95 = {"a": np.quantile(cal["a"], 0.95), "b": np.quantile(cal["b"], 0.95)}
    # each score at its own 95th percentile maps to ~1, whichever one it is
    assert np.isclose(comb.score({"a": np.array([q95["a"]]), "b": np.array([100.0])})[0], 1.0)
    assert np.isclose(comb.score({"a": np.array([0.0]), "b": np.array([q95["b"]])})[0], 1.0, atol=0.1)
    # beyond the calibration range values keep growing (no ties)
    far = comb.score({"a": np.array([10.0, 20.0]), "b": np.array([100.0, 100.0])})
    assert far[1] > far[0] > 1


def test_combined_flag_end_to_end(tmp_path):
    X, meta = make_synthetic(n_features=600, seed=7)
    holdouts = resolve_holdouts(meta, classes=["FAR", "FAMA, C1"])
    cfg = BenchConfig(k_features=300, pca_components=16, repeats=1, combine=True)
    summary = run_benchmark(X, meta, holdouts, cfg, tmp_path, log=lambda *_: None)
    assert {"combo_msp_maha", "combo_energy_maha"} <= set(summary["method"])
    per = pd.read_csv(tmp_path / "per_repeat.csv")
    assert (per["n_calib"] > 0).all()
    assert summary.loc[summary.method == "combo_msp_maha", "auroc_mean"].min() > 0.9


def test_pool_include_restricts_probes(geo):
    tmp, X, meta, files = geo
    keep = {f"cg{i:08d}" for i in range(0, 800, 7)}
    build_feature_pool(files["beta"], tmp / "inc.npz", pool_size=1000, include=keep)
    with np.load(tmp / "inc.npz") as z:
        assert set(z["probes"]) == keep
    # together with an exclusion list (the combination used for real data)
    build_feature_pool(files["beta"], tmp / "inc2.npz", pool_size=1000, include=keep, exclude={"cg00000007"})
    with np.load(tmp / "inc2.npz") as z:
        assert set(z["probes"]) == keep - {"cg00000007"}


def test_extract_probes_follows_reference_order(tmp_path):
    X, meta = make_synthetic(n_features=300, seed=8)
    files = write_geo_like(tmp_path, X, meta)          # includes a probe with 20% NaN
    probes = np.array(["cg00000010", "cg00000002", "cg99999999", "cg_not_there"])
    fill = np.array([0.1, 0.2, 0.3, 0.4], np.float32)
    from rareflag.preprocess import extract_probes

    stats = extract_probes(files["beta"], tmp_path / "ext.npz", probes, fill, chunksize=50)
    assert stats["probes_found"] == 3 and stats["probes_missing"] == 1
    with np.load(tmp_path / "ext.npz") as z:
        E, ids = z["X"], z["sample_ids"]
    order = meta.set_index("sample_id").index.get_indexer(ids)
    assert np.allclose(E[:, 0], X[order, 10], atol=1e-5)
    assert np.allclose(E[:, 1], X[order, 2], atol=1e-5)
    assert np.allclose(E[:, 3], 0.4)                   # missing probe filled
    assert not np.isnan(E).any()                       # NaNs filled
    assert np.isclose(E[:, 2], 0.3).sum() == max(1, len(meta) // 5)


def test_external_validation_end_to_end(tmp_path):
    from rareflag.validate import run_validation

    X, meta = make_synthetic(n_features=600, seed=9)
    rng = np.random.default_rng(0)
    is_val = rng.random(len(meta)) < 0.3
    Xr, mr = X[~is_val], meta[~is_val].reset_index(drop=True)
    Xv, mv = X[is_val], meta[is_val].reset_index(drop=True)
    holdouts = resolve_holdouts(mr, classes=["FAR", "FAMA, C1"], families=["FAMB"])
    cfg = BenchConfig(k_features=300, pca_components=16, repeats=1)
    run_validation(Xr, mr, Xv, mv, holdouts, cfg, tmp_path, log=lambda *_: None)
    per = pd.read_csv(tmp_path / "per_repeat.csv")
    pooled = pd.read_csv(tmp_path / "pooled.csv")
    assert set(per["holdout"]) == {"FAR", "FAMA, C1", "FAMB"}
    assert per["val_known_bal_acc"].min() > 0.9
    far = per[(per.holdout == "FAR") & (per.method == "mahalanobis")]
    assert far["val_caught_share"].item() > 0.9
    assert (per["val_false_alarm"] < 0.25).all()       # thresholds transfer within one synthetic cohort
    # pooled counts only single-class holdouts
    n_unknown = int(mv["label"].isin(["FAR", "FAMA, C1"]).sum())
    assert (pooled["unknowns"] == n_unknown).all()
    assert (tmp_path / "summary.md").exists()
    # every score is saved for recalibration, and the recalibration step runs on it
    sc = pd.read_csv(tmp_path / "scores.csv.gz")
    assert set(sc["group"]) == {"ref_known", "val_known", "val_unknown"}
    far_sc = sc[(sc.holdout == "FAR") & (sc.method == "mahalanobis") & (sc.group == "val_unknown")]
    assert len(far_sc) == int((mv["label"] == "FAR").sum()) * cfg.repeats
    from rareflag.recalibrate import run as recal
    summ, md = recal(tmp_path, n_cal=[10], draws=3)
    assert set(summ["rule"]) == {"reference", "local", "shift", "shift_scale"} and (tmp_path / "recalibration.md").exists()


def test_holdout_family_mask():
    meta = pd.DataFrame({"label": ["A, 1", "A, 2", "B"], "family": ["A", "A", "B"]})
    assert Holdout("A", "family").mask(meta).tolist() == [True, True, False]
    assert Holdout("A, 1", "class").mask(meta).tolist() == [True, False, False]
