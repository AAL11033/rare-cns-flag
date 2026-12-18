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


def _snuh_reference(score, om, alpha, as_written):
    """Line-by-line copy of the scoring in SNUH's public codes/MC.py, for one sample."""
    mav, K = om.mav_, len(score)
    asc = score.argsort().ravel()
    ranked = asc[:-1][:alpha] if as_written else asc[::-1][:alpha]
    omega = np.zeros(K)
    omega[ranked] = [((alpha + 1) - i) / float(alpha) for i in range(1, alpha + 1)]
    mod, unk = [], []
    for c in range(K):
        w = om.tail_scores(np.full((1, K), np.linalg.norm(mav[c] - score)))[0, c]
        m = score[c] * (1 - w * omega[c])
        mod.append(m)
        unk.append(score[c] - m)
    e, u = np.exp(mod), np.exp(np.sum(unk))
    return np.append(e / (e.sum() + u), u / (e.sum() + u))


def test_openmax_code_port_matches_snuh_loop():
    X, y, centers = _blobs(k=5)
    y_idx = np.searchsorted(np.unique(y), y)
    av = lambda Z: 3 - np.linalg.norm(Z[:, None, :] - centers[None], axis=2)  # mixed-sign activations
    om = OpenMax(tail=10).fit(av(X), y_idx, y_idx, 5)
    Q = av(np.vstack([X[::37], X[:3] + 1.5, X[:2] + 6]))
    for rank, as_written in (("top", False), ("as_written", True)):
        P = om.code_probabilities(Q, alpha=3, rank=rank)
        ref = np.stack([_snuh_reference(q, om, 3, as_written) for q in Q])
        assert np.allclose(P, ref, atol=1e-9), rank
        assert np.allclose(om.code_score(Q, 3, rank) > 0.5, ref[:, :-1].max(1) < 0.5)
    # libmr-style scores: ~0 well inside a class, ~1 well beyond its tail
    d = np.linalg.norm(av(X)[y_idx == 0] - om.mav_[0], axis=1)
    w = om.tail_scores(np.array([[np.median(d)] * 5, [d.max() * 3] * 5]))[:, 0]
    assert w[0] < 0.05 and w[1] > 0.99


def test_openmax_alpha_argument_and_new_methods():
    X, y, centers = _blobs()
    y_idx = np.searchsorted(np.unique(y), y)
    av = lambda Z: -np.linalg.norm(Z[:, None, :] - centers[None], axis=2)
    om = OpenMax(tail=10, alpha=2).fit(av(X), y_idx, y_idx, 3)
    assert np.allclose(om.score(av(X[:5])), om.score(av(X[:5]), alpha=2))
    s = Baselines().fit(X, y).score(X[:7])
    assert set(s) == {"ssa1d", "openmax", "openmax_a3", "openmax_code", "openmax_asis", "maha_mlp", "msp_mlp"}
    assert all(len(v) == 7 and np.isfinite(v).all() for v in s.values())
