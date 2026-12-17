"""Closed-set classifiers. Each exposes fit(X, y) and logits(X) -> (n, n_classes).

- logreg: multinomial logistic regression, class-balanced. Fast, gives real logits.
- rf:     random forest, class-balanced; logits = log(probabilities). The energy score
          is constant for this model (log of probabilities summing to 1), so it is skipped.
- rf_cal: random forest + logistic calibration on out-of-bag scores, the closest match
          here to the Heidelberg classifier (Capper et al. 2018).
"""

from __future__ import annotations

import inspect
import warnings

import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression


class LogRegModel:
    name = "logreg"

    def __init__(self, C: float = 0.1, max_iter: int = 300, seed: int = 0):
        # scikit-learn >= 1.10 replaces C with alpha = 1/C (same model)
        reg = {"alpha": 1.0 / C} if "alpha" in inspect.signature(LogisticRegression).parameters else {"C": C}
        self.clf = LogisticRegression(**reg, max_iter=max_iter, class_weight="balanced", random_state=seed)

    def fit(self, X: np.ndarray, y: np.ndarray) -> "LogRegModel":
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", ConvergenceWarning)
            self.clf.fit(X, y)
        self.classes_ = self.clf.classes_
        return self

    def logits(self, X: np.ndarray) -> np.ndarray:
        return self.clf.decision_function(X)


class RandomForestModel:
    name = "rf"

    def __init__(self, n_estimators: int = 500, seed: int = 0, n_jobs: int = -1):
        self.clf = RandomForestClassifier(
            n_estimators=n_estimators, class_weight="balanced_subsample", n_jobs=n_jobs, random_state=seed
        )

    def fit(self, X: np.ndarray, y: np.ndarray) -> "RandomForestModel":
        self.clf.fit(X, y)
        self.classes_ = self.clf.classes_
        return self

    def logits(self, X: np.ndarray) -> np.ndarray:
        return np.log(self.clf.predict_proba(X) + 1e-6)


class CalibratedRandomForestModel:
    """Random forest + multinomial logistic calibration, after Capper et al. 2018.

    The Heidelberg classifier turns raw forest scores into calibrated
    probabilities with a penalised multinomial logistic regression fitted on
    cross-validated forest scores. Here the forest's out-of-bag scores play
    the role of the cross-validated scores, so no extra forests are needed.
    logits = the calibrator's logits, so msp and energy are both meaningful.
    (Heidelberg used 10,000 trees; the default here is 500.)
    """

    name = "rf_cal"

    def __init__(self, n_estimators: int = 500, seed: int = 0, n_jobs: int = -1, cal_C: float = 1.0):
        self.rf = RandomForestClassifier(
            n_estimators=n_estimators, class_weight="balanced_subsample", n_jobs=n_jobs,
            random_state=seed, oob_score=True,
        )
        self.cal = LogRegModel(C=cal_C, max_iter=1000, seed=seed)

    def fit(self, X: np.ndarray, y: np.ndarray) -> "CalibratedRandomForestModel":
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)  # "some inputs do not have OOB scores"
            self.rf.fit(X, y)
        oob = np.nan_to_num(self.rf.oob_decision_function_, nan=1.0 / len(self.rf.classes_))
        self.cal.fit(oob, y)
        assert list(self.cal.classes_) == list(self.rf.classes_)
        self.classes_ = self.rf.classes_
        return self

    def logits(self, X: np.ndarray) -> np.ndarray:
        return self.cal.logits(self.rf.predict_proba(X))


def make_model(kind: str, seed: int = 0, **kw):
    if kind == "logreg":
        return LogRegModel(seed=seed, **{k: v for k, v in kw.items() if k in ("C", "max_iter")})
    if kind == "rf":
        return RandomForestModel(seed=seed, **{k: v for k, v in kw.items() if k in ("n_estimators",)})
    if kind == "rf_cal":
        return CalibratedRandomForestModel(seed=seed, **{k: v for k, v in kw.items() if k in ("n_estimators",)})
    raise ValueError(f"unknown model {kind!r} (use logreg, rf or rf_cal)")
