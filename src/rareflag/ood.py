"""Unknown-class ("out-of-distribution") scores. Convention: HIGHER = MORE LIKELY UNKNOWN.

Logit-based (need only the classifier):
  msp       1 - max softmax probability            (Hendrycks & Gimpel 2017)
  energy    -logsumexp(logits)                      (Liu et al. 2020)

Embedding-based (use a PCA embedding fitted on training data):
  mahalanobis  min over classes of Mahalanobis distance, shared covariance
               with Ledoit-Wolf shrinkage            (Lee et al. 2018)
  knn          distance to k-th nearest training sample, cosine
                                                     (Sun et al. 2022)
"""

from __future__ import annotations

import numpy as np
from scipy.special import logsumexp, softmax
from sklearn.covariance import LedoitWolf
from sklearn.metrics import roc_auc_score
from sklearn.neighbors import NearestNeighbors

LOGIT_METHODS = ("msp", "energy")
EMBED_METHODS = ("mahalanobis", "knn")
ALL_METHODS = LOGIT_METHODS + EMBED_METHODS


def score_msp(logits: np.ndarray) -> np.ndarray:
    return 1.0 - softmax(logits, axis=1).max(axis=1)


def score_energy(logits: np.ndarray, temperature: float = 1.0) -> np.ndarray:
    return -temperature * logsumexp(logits / temperature, axis=1)


class Mahalanobis:
    def fit(self, Z: np.ndarray, y: np.ndarray) -> "Mahalanobis":
        self.classes_ = np.unique(y)
        self.means_ = np.stack([Z[y == c].mean(axis=0) for c in self.classes_])
        centered = Z - self.means_[np.searchsorted(self.classes_, y)]
        self.precision_ = LedoitWolf().fit(centered).precision_
        return self

    def score(self, Z: np.ndarray) -> np.ndarray:
        best = np.full(len(Z), np.inf)
        for mu in self.means_:
            d = Z - mu
            best = np.minimum(best, np.einsum("ij,jk,ik->i", d, self.precision_, d))
        return best


class KNNDistance:
    def __init__(self, k: int = 10):
        self.k = k

    @staticmethod
    def _norm(Z: np.ndarray) -> np.ndarray:
        return Z / (np.linalg.norm(Z, axis=1, keepdims=True) + 1e-12)

    def fit(self, Z: np.ndarray) -> "KNNDistance":
        self.k_ = min(self.k, len(Z))
        self.nn_ = NearestNeighbors(n_neighbors=self.k_).fit(self._norm(Z))
        return self

    def score(self, Z: np.ndarray) -> np.ndarray:
        dist, _ = self.nn_.kneighbors(self._norm(Z))
        return dist[:, -1]


# ---------------------------------------------------------------- combining

# name -> component scores. Flag if ANY component is unusually high.
COMBOS = {
    "combo_msp_maha": ("msp", "mahalanobis"),
    "combo_energy_maha": ("energy", "mahalanobis"),
}


class TailCombiner:
    """Combine scores by "flag if any of them is unusually high".

    Each score is rescaled on a calibration set of KNOWN tumors held back from
    training: z = (s - median) / (q95 - median), so z = 1 sits at the
    calibration set's 95th percentile for every score. The combined score is
    the max z. Unlike percentiles, z keeps growing past the calibration range,
    so samples beyond every calibration value are still ranked, not tied.
    """

    def __init__(self, parts: tuple[str, ...], tail: float = 0.95):
        self.parts, self.tail = tuple(parts), tail

    def fit(self, cal_scores: dict[str, np.ndarray]) -> "TailCombiner":
        self.center_, self.scale_ = {}, {}
        for p in self.parts:
            s = np.asarray(cal_scores[p], dtype=float)
            med, hi = np.median(s), np.quantile(s, self.tail)
            self.center_[p] = med
            self.scale_[p] = hi - med if hi > med else (np.std(s) or 1.0)
        return self

    def score(self, scores: dict[str, np.ndarray]) -> np.ndarray:
        z = [(np.asarray(scores[p], dtype=float) - self.center_[p]) / self.scale_[p] for p in self.parts]
        return np.max(z, axis=0)


# ---------------------------------------------------------------- metrics

def auroc(scores_known: np.ndarray, scores_unknown: np.ndarray) -> float:
    y = np.r_[np.zeros(len(scores_known)), np.ones(len(scores_unknown))]
    return float(roc_auc_score(y, np.r_[scores_known, scores_unknown]))


def detection_at_false_alarm(scores_known: np.ndarray, scores_unknown: np.ndarray, false_alarm: float = 0.05) -> float:
    """Share of unknown tumors flagged when the threshold lets `false_alarm` of known tumors be flagged."""
    thr = np.quantile(scores_known, 1.0 - false_alarm)
    return float((scores_unknown > thr).mean())


def false_alarm_at_detection(scores_known: np.ndarray, scores_unknown: np.ndarray, detection: float = 0.95) -> float:
    """Share of known tumors wrongly flagged when the threshold catches `detection` of unknowns (FPR@95TPR)."""
    thr = np.quantile(scores_unknown, 1.0 - detection)
    return float((scores_known >= thr).mean())
