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
            The SNUH paper's text does not state tail size, alpha, distance or layer, so this score
            uses the logits, Euclidean distance, tail 20 and alpha 10 (the OpenMax paper's defaults).
  openmax_a3  The same score with alpha 3. SNUH's public code (github.com/jaeminjj/SH_MC,
            codes/Tutorial.ipynb) sets weibull_alpha=3, weibull_tail=20, distance='euclidean' on the
            logits, and calls a tumor unknown when no OpenMax probability reaches 0.5.
  openmax_code  A port of the scoring in SNUH's public code (codes/MC.py) at those settings. It
            revises raw activations, v_k = a_k (1 - w_k omega_k), gives "unknown" the activation
            sum_k (a_k - v_k), and takes a softmax over the K + 1 values. The score is 1 minus the
            largest known-class probability, so a score above 0.5 is exactly their unknown call.
            The three top-ranked classes are revised, as in the reference OpenMax implementation.
  openmax_asis  The same port, but selecting classes exactly as the public file is written:
            `input_score.argsort().ravel()[:-1][:alpha]`, which picks the three LOWEST activations
            (the reference implementation has `[::-1]`). Reported so the difference is visible.
            SNUH's fitted Weibull models are distributed as a pickle and their fitting code is not
            public. The call `model.w_score(distance)` in their file is the API of libmr, the library
            of the OpenMax authors, whose `fit_high` shifts the tail before fitting so that the score
            is ~0 below the tail and ~1 above it. libmr is not used here; the two ports imitate that
            behaviour with a smallest-extreme-value (Gumbel) fit to the `tail` largest distances,
            which is the limit of a Weibull fitted after a large shift. This is an approximation.
            `openmax` and `openmax_a3` keep the plain Weibull fitted at location 0, as in version 1.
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
from scipy.stats import gumbel_l, weibull_min
from sklearn.exceptions import ConvergenceWarning
from sklearn.neural_network import MLPClassifier

from .ood import Mahalanobis, score_msp

BASELINE_METHODS = ("ssa1d", "openmax", "openmax_a3", "openmax_code", "openmax_asis", "maha_mlp", "msp_mlp")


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
        self.weib_, self.tailfit_ = [], []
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
            if len(tail) >= 3 and tail.std() > 0:
                self.tailfit_.append(gumbel_l.fit(tail))
            else:  # a step at the largest distance seen
                self.tailfit_.append((float(tail.max()), max(1e-6 * float(tail.max()), 1e-9)))
        return self

    def tail_scores(self, D):
        """libmr-style w-scores for an (n, K) matrix of distances to each class's MAV."""
        loc = np.array([t[0] for t in self.tailfit_])[None]
        scale = np.array([t[1] for t in self.tailfit_])[None]
        return gumbel_l.cdf(D, loc=loc, scale=scale)

    def probabilities(self, AV, alpha: int | None = None):
        """OpenMax probabilities: (n, K + 1), the last column is "unknown". Rows sum to 1."""
        n, K = AV.shape
        P = softmax(AV.astype(np.float64), axis=1)
        W = np.zeros_like(P)
        a = min(self.alpha if alpha is None else alpha, K)
        order = np.argsort(-AV, axis=1)[:, :a]
        rank_w = (a - np.arange(a)) / a
        for r in range(a):
            k = order[:, r]
            d = np.linalg.norm(AV - self.mav_[k], axis=1)
            shape = np.array([self.weib_[j][0] for j in k])
            scale = np.array([self.weib_[j][1] for j in k])
            W[np.arange(n), k] = rank_w[r] * weibull_min.cdf(d, shape, loc=0, scale=scale)
        return np.hstack([P * (1.0 - W), (P * W).sum(axis=1, keepdims=True)])

    def score(self, AV, alpha: int | None = None):
        return self.probabilities(AV, alpha)[:, -1]

    def code_probabilities(self, AV, alpha: int = 3, rank: str = "top"):
        """Port of `openmax` + `compute_openmax_prob` in SNUH's public codes/MC.py (one channel).

        rank="top": revise the `alpha` largest activations (reference OpenMax).
        rank="as_written": the classes picked by `argsort()[:-1][:alpha]`, i.e. the `alpha` smallest.
        """
        AV = AV.astype(np.float64)
        n, K = AV.shape
        a = min(alpha, K)
        asc = np.argsort(AV, axis=1)
        order = asc[:, ::-1][:, :a] if rank == "top" else asc[:, :-1][:, :a]
        omega = np.zeros((n, K))
        omega[np.arange(n)[:, None], order] = ((a - np.arange(a)) / a)[:order.shape[1]]  # K - 1 < alpha only in toy cases
        D = np.sqrt(np.maximum((AV ** 2).sum(1)[:, None] - 2 * AV @ self.mav_.T + (self.mav_ ** 2).sum(1)[None], 0))
        W = self.tail_scores(D)
        mod = AV * (1.0 - W * omega)
        return softmax(np.hstack([mod, (AV - mod).sum(axis=1, keepdims=True)]), axis=1)

    def code_score(self, AV, alpha: int = 3, rank: str = "top"):
        """1 - largest known-class probability; > 0.5 is the public code's "unknown" call."""
        return 1.0 - self.code_probabilities(AV, alpha, rank)[:, :-1].max(axis=1)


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
                "openmax_a3": self.openmax.score(L, alpha=3),
                "openmax_code": self.openmax.code_score(L, 3, "top"),
                "openmax_asis": self.openmax.code_score(L, 3, "as_written"),
                "maha_mlp": self.maha.score(B), "msp_mlp": score_msp(L)}
