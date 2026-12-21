import numpy as np
import pandas as pd

from rareflag import intervals as I
from rareflag import ood, orflag


def test_auroc_matches_sklearn_with_ties():
    rng = np.random.default_rng(0)
    k, u = rng.integers(0, 5, 200).astype(float), rng.integers(1, 6, 50).astype(float)
    assert abs(I.auroc(k, u) - ood.auroc(k, u)) < 1e-12


def test_vectorised_matched_thresholds_equal_orflag():
    rng = np.random.default_rng(1)
    a = rng.normal(size=(30, 80))
    cal = np.stack([a, 0.7 * a + 0.7 * rng.normal(size=(30, 80))], axis=2)
    got = I.matched_thresholds(cal, 0.05)
    want = np.stack([orflag.matched_thresholds(c, 0.05) for c in cal])
    assert np.allclose(got, want)


def test_local_stats_equal_orflag_rules_on_the_same_draws():
    rng = np.random.default_rng(2)
    known = rng.normal(size=(300, 3))
    unk = rng.normal(1.5, 1, size=(40, 3))
    cols = [I.CONF, I.DIST, I.COMB]
    out = I.local_stats(known, unk, 50, 7, np.random.default_rng(5), 0.05, cols)
    # same permutations as local_stats draws them
    idx = np.argsort(np.random.default_rng(5).random((7, len(known))), axis=1)
    fa, cg = [], []
    for p in idx:
        cal, ev = known[p[:50]], known[p[50:]]
        t, parts = orflag.rules(cal, cal, 0.05)["or_matched_local"]
        fa.append(orflag.flagged(ev, t, parts).mean())
        cg.append(orflag.flagged(unk, t, parts).mean())
    assert np.isclose(out[I.TWO][0], np.mean(fa)) and np.isclose(out[I.TWO][1], np.mean(cg))
    fa1, cg1 = [], []
    for p in idx:  # single-score local rule (recalibrate "local") for the distance column
        t = np.quantile(known[p[:50], 1], 0.95)
        fa1.append((known[p[50:], 1] > t).mean())
        cg1.append((unk[:, 1] > t).mean())
    assert np.isclose(out[I.DIST][0], np.mean(fa1)) and np.isclose(out[I.DIST][1], np.mean(cg1))


def test_hidden_flags_recover_top_k_and_detect_ties():
    pred = pd.DataFrame({"holdout": "X", "repeat": 0, "sample_id": list("abcd"), "score_msp": [0.9, 0.1, 0.5, 0.3]})
    per = pd.DataFrame({"holdout": ["X"], "repeat": [0], "method": ["msp"], "detect_at_fa": [0.5]})
    f = I.hidden_flags(pred, per, ["msp"])
    assert f.set_index("sample_id")["msp"].to_dict() == {"a": 1, "b": 0, "c": 1, "d": 0}
    pred.loc[3, "score_msp"] = 0.5
    try:
        I.hidden_flags(pred, per, ["msp"])
        raise AssertionError("tie not detected")
    except ValueError:
        pass


def test_clopper_pearson_all_caught():
    lo, hi = I.clopper_pearson(20, 20)
    assert hi == 1.0 and abs(lo - 0.8316) < 1e-3  # 0.025 ** (1/20)


def test_open_world_interval_contains_estimate():
    rng = np.random.default_rng(3)
    rows = []
    for r in range(2):
        for m in I.OPEN_METHODS:
            shift = 2.0 if m == I.CONF else 1.0
            rows += [{"repeat": r, "method": m, "cohort": "reference", "sample_id": None, "status": "reference",
                      "score": v} for v in rng.normal(size=200)]
            rows += [{"repeat": r, "method": m, "cohort": "c1", "sample_id": f"k{i}", "status": "known",
                      "score": v} for i, v in enumerate(rng.normal(size=120))]
            rows += [{"repeat": r, "method": m, "cohort": "c1", "sample_id": f"u{i}", "status": "novel",
                      "score": v} for i, v in enumerate(rng.normal(shift, 1, size=30))]
    ow = I.OpenWorld(pd.DataFrame(rows), I.OPEN_METHODS)
    est, reps = I.bootstrap(lambda r, l: ow.stats(r, 10, 0.05, {"c1": 50}, l), 60, 0)
    key = ("c1", "reference", I.CONF, "auroc")
    lo, hi = np.percentile(reps[key], [2.5, 97.5])
    assert lo <= est[key] <= hi and hi - lo > 0


def test_hidden_with_known_scores_matches_the_benchmark_rule_and_widens_with_the_threshold():
    rng = np.random.default_rng(3)
    pred, known = [], []
    for r in range(3):
        k, u = rng.normal(size=200), rng.normal(1.5, 1, size=30)
        pred.append(pd.DataFrame({"holdout": "X", "repeat": r, "sample_id": [f"h{i}" for i in range(30)], "score_msp": u}))
        known.append(pd.DataFrame({"holdout": "X", "repeat": r, "sample_id": [f"k{r}_{i}" for i in range(200)], "score_msp": k}))
    pred, known = pd.concat(pred), pd.concat(known)
    hid = I.Hidden(pred, known, ["msp"], {"X": "class"})
    est = hid.stats(None, 0.05)
    want_c = np.mean([ood.detection_at_false_alarm(known[known.repeat == r].score_msp.to_numpy(),
                                                   pred[pred.repeat == r].score_msp.to_numpy(), 0.05) for r in range(3)])
    want_a = np.mean([ood.auroc(known[known.repeat == r].score_msp.to_numpy(),
                                pred[pred.repeat == r].score_msp.to_numpy()) for r in range(3)])
    assert np.isclose(est[("GSE90496 hidden: X", "reference", "msp", "caught")], want_c)
    assert np.isclose(est[("GSE90496 hidden: X", "reference", "msp", "auroc")], want_a)
    assert np.isclose(est[(f"GSE90496 hidden: {I.Hidden.MEAN}", "reference", "msp", "caught")], want_c)
    assert hid.n == {"X": 30, I.Hidden.MEAN: 30}
    a, b = hid.stats(np.random.default_rng(0), 0.05), hid.stats(np.random.default_rng(1), 0.05)
    assert a != b and all(0.0 <= v <= 1.0 for v in a.values())


def test_hidden_rejects_repeats_with_different_tumors():
    pred = pd.DataFrame({"holdout": "X", "repeat": [0, 0, 1, 1], "sample_id": ["a", "b", "a", "c"], "score_msp": 0.5})
    known = pd.DataFrame({"holdout": "X", "repeat": [0, 1], "sample_id": ["k", "k"], "score_msp": 0.1})
    try:
        I.Hidden(pred, known, ["msp"], {"X": "class"})
        raise AssertionError("mismatch not detected")
    except ValueError:
        pass


def test_boundary_estimate_gets_the_exact_interval_even_when_replicates_vary():
    key = ("c", "reference", "msp", "caught")
    reps = pd.DataFrame({key: [1.0] * 90 + [0.95] * 10})
    row = I.interval_rows({key: 1.0}, reps, lambda k: 20)[0]
    lo, hi = I.clopper_pearson(20, 20)
    assert row["interval"] == "exact" and np.isclose(row["low"], lo) and row["high"] == 1.0
    row = I.interval_rows({key: 0.9}, pd.DataFrame({key: np.linspace(0.8, 1.0, 100)}), lambda k: 20)[0]
    assert row["interval"] == "bootstrap"
