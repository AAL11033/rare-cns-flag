"""Reimplementations of two published unknown-type methods for methylation classifiers, so they
can be compared with this project's scores on identical splits.

  ssa1d     Union of 1-dimensional subspaces (1D-SSA), as used by Alom, Tran, Breuer & Orr,
            arXiv 2610.36344 (2026), following Zaeem Zadeh et al. (CVPR 2021). For each known class,
            the first singular vector of that class's bottleneck features (SVD, no centring) spans a
            1-D subspace. A sample's score is 1 - max over classes of |cos(angle to that subspace)|:
            high when it lines up with no known class. No hyperparameters.
  openmax   OpenMax (Bendale & Boult, CVPR 2016), as used in the SNUH classifier (Lee et al.,
            Clinical Epigenetics 17:47, 2025). Per class: mean activation vector (MAV) of correctly
            classified training samples, and a Weibull fit to the largest `tail` distances to it.
            At test time, as in the SNUH paper's equations, the softmax probabilities of the top
            `alpha` classes are reduced in proportion to how far the sample lies from those classes'
            MAVs (f_k = p_k (1 - w_k)), and the removed mass is the "unknown" probability
            (f_u = sum_k p_k w_k), which is the score. (The original OpenMax revises raw activations
            instead; with negative logits that makes far-away samples look *less* unknown, so the
            probability form is used.)
            The SNUH paper does not state tail size, alpha, distance or which layer is used; we use the
            logits, Euclidean distance, tail 20 and alpha 10 (the OpenMax paper's defaults), and say so.
  maha_mlp  Mahalanobis distance on the same bottleneck features, to separate the effect of the score
            from the effect of the embedding (St. Jude found Mahalanobis weak on deep features).
  msp_mlp   1 - max softmax probability of the same network, for reference.

Both papers use a deep network's bottleneck. Here a small multilayer perceptron (input -> 512 -> 500
bottleneck, ReLU, Adam, early stopping) is trained on the same training split and probes as the main
classifier. It is far smaller than either paper's network and is not tuned: these are faithful
reimplementations of the scores, not of the authors' full pipelines.
"""

from __future__ import annotations

import warnings

import numpy as np
from scipy.special import softmax
from scipy.stats import weibull_min
from sklearn.exceptions import ConvergenceWarning
from sklearn.neural_network import MLPClassifier

from .ood import Mahalanobis, score_msp

BASELINE_METHODS = ("ssa1d", "openmax", "maha_mlp", "msp_mlp")


class MLPEmbedder:
    """Small MLP; exposes its bottleneck (last hidden layer, after ReLU) and its logits."""

    def __init__(self, hidden=(512, 500), seed: int = 0, max_iter: int = 200):
        self.clf = MLPClassifier(hidden_layer_sizes=hidden, activation="relu", solver="adam", alpha=1e-4,
                                 early_stopping=True, validation_fraction=0.1, n_iter_no_change=10,
                                 max_iter=max_iter, random_state=seed)

    def fit(self, X, y):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", ConvergenceWarning)
            self.clf.fit(X, y)
        self.classes_ = self.clf.classes_
        return self

    def forward(self, X):
        """Return (bottleneck features, logits)."""
        h = np.asarray(X, dtype=np.float64)
        W, b = self.clf.coefs_, self.clf.intercepts_
        for i in range(len(W) - 1):
            h = np.maximum(h @ W[i] + b[i], 0.0)
        return h, h @ W[-1] + b[-1]


class OneDSubspaces:
    def fit(self, Z, y):
        self.classes_ = np.unique(y)
        U = []
        for c in self.classes_:
            Zc = Z[y == c]
            u = np.linalg.svd(Zc, full_matrices=False)[2][0]  # first right singular vector, uncentred
            U.append(u / (np.linalg.norm(u) + 1e-12))
        self.U_ = np.stack(U)
        return self

    def score(self, Z):
        norm = np.linalg.norm(Z, axis=1, keepdims=True) + 1e-12
        cos = np.abs((Z / norm) @ self.U_.T)
        return 1.0 - cos.max(axis=1)


class OpenMax:
    def __init__(self, tail: int = 20, alpha: int = 10):
        self.tail, self.alpha = tail, alpha

    def fit(self, AV, y_idx, pred_idx, n_classes: int):
        self.mav_ = np.zeros((n_classes, AV.shape[1]))
        self.weib_ = []
        for k in range(n_classes):
            own = y_idx == k
            right = own & (pred_idx == k)
            sel = right if right.sum() >= 2 else own  # fall back to all samples of the class
            self.mav_[k] = AV[sel].mean(axis=0)
            d = np.linalg.norm(AV[sel] - self.mav_[k], axis=1)
            tail = np.sort(d)[-min(self.tail, len(d)):]
            if len(tail) >= 3 and tail.std() > 0:
                shape, _, scale = weibull_min.fit(tail, floc=0)
            else:  # too few samples to fit: a steep Weibull at the largest distance seen
                shape, scale = 10.0, max(float(tail.max()), 1e-6)
            self.weib_.append((shape, scale))
        return self

    def probabilities(self, AV):
        """OpenMax probabilities: (n, K + 1), the last column is "unknown". Rows sum to 1."""
        n, K = AV.shape
        P = softmax(AV.astype(np.float64), axis=1)
        W = np.zeros_like(P)
        a = min(self.alpha, K)
        order = np.argsort(-AV, axis=1)[:, :a]
        rank_w = (a - np.arange(a)) / a
        for r in range(a):
            k = order[:, r]
            d = np.linalg.norm(AV - self.mav_[k], axis=1)
            shape = np.array([self.weib_[j][0] for j in k])
            scale = np.array([self.weib_[j][1] for j in k])
            W[np.arange(n), k] = rank_w[r] * weibull_min.cdf(d, shape, loc=0, scale=scale)
        return np.hstack([P * (1.0 - W), (P * W).sum(axis=1, keepdims=True)])

    def score(self, AV):
        return self.probabilities(AV)[:, -1]


class Baselines:
    """Fit all baseline scores on one training split; score() returns {method: scores}."""

    def __init__(self, seed: int = 0):
        self.seed = seed

    def fit(self, X, y):
        self.net = MLPEmbedder(seed=self.seed).fit(X, y)
        B, L = self.net.forward(X)
        y_idx = np.searchsorted(self.net.classes_, y)
        self.ssa = OneDSubspaces().fit(B, y)
        self.openmax = OpenMax().fit(L, y_idx, L.argmax(1), len(self.net.classes_))
        self.maha = Mahalanobis().fit(B, y)
        return self

    def score(self, X):
        B, L = self.net.forward(X)
        return {"ssa1d": self.ssa.score(B), "openmax": self.openmax.score(L),
                "maha_mlp": self.maha.score(B), "msp_mlp": score_msp(L)}
