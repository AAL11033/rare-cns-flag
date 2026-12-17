import numpy as np
from scipy.special import softmax

from rareflag.baselines import Baselines, MLPEmbedder, OneDSubspaces, OpenMax


def _blobs(seed=0, n=60, d=30, k=3):
    rng = np.random.default_rng(seed)
    centers = rng.random((k, d)) * 4
    X = np.vstack([c + 0.1 * rng.normal(size=(n, d)) for c in centers])
    y = np.repeat(np.array([f"c{i}" for i in range(k)]), n)
    return X, y, centers


def test_ssa1d_aligned_low_orthogonal_high():
    Z = np.abs(np.random.default_rng(0).normal(size=(40, 5))) * [5, 0.1, 0.1, 0.1, 0.1]
    m = OneDSubspaces().fit(Z, np.zeros(40))
    s = m.score(np.array([[3.0, 0, 0, 0, 0], [0, 0, 0, 0, 3.0]]))
    assert s[0] < 0.01 and s[1] > 0.9


def test_openmax_near_mav_known_far_unknown():
    X, y, centers = _blobs()
    y_idx = np.searchsorted(np.unique(y), y)
    av = lambda Z: -np.linalg.norm(Z[:, None, :] - centers[None], axis=2)  # one activation per class
    om = OpenMax(tail=10, alpha=2).fit(av(X), y_idx, y_idx, 3)
    p = om.probabilities(av(np.vstack([X[0], X[0] + 50])))  # a real training sample, and one far away
    assert np.allclose(p.sum(1), 1)
    assert p[0, -1] < 0.2 and p[1, -1] > p[0, -1]


def test_mlp_forward_matches_sklearn():
    X, y, _ = _blobs(n=30)
    net = MLPEmbedder(hidden=(16, 8), max_iter=50).fit(X, y)
    B, L = net.forward(X[:5])
    assert B.shape == (5, 8) and (B >= 0).all()
    assert np.allclose(softmax(L, axis=1), net.clf.predict_proba(X[:5]), atol=1e-6)


def test_baselines_flag_a_new_blob():
    X, y, centers = _blobs(n=80)
    b = Baselines().fit(X, y)
    rng = np.random.default_rng(5)
    new = rng.random(X.shape[1]) * 4 + 0.1 * rng.normal(size=(20, X.shape[1]))
    known, unk = b.score(X[::10]), b.score(new)
    for m in ("ssa1d", "maha_mlp"):
        assert np.median(unk[m]) > np.median(known[m]), m
