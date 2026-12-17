import numpy as np
import pandas as pd

from rareflag import orflag


def test_split_union_within_budget_and_matched_uses_more():
    rng = np.random.default_rng(0)
    a = rng.normal(size=4000)
    x = np.c_[a, 0.8 * a + 0.6 * rng.normal(size=4000)]  # correlated parts, as in real scores
    t = orflag.split_thresholds(x, 0.05)
    u_split = (x > t).any(1).mean()
    u_match = (x > orflag.matched_thresholds(x, 0.05)).any(1).mean()
    assert u_split <= 0.051 and u_split < u_match <= 0.05


def test_or_rule_catches_what_either_part_catches():
    rng = np.random.default_rng(1)
    known = np.c_[rng.normal(size=(500, 2)), rng.normal(size=500)]
    # half the unknowns are extreme in part 0 only, half in part 1 only
    unk = np.zeros((40, 3))
    unk[:20, 0] = 8
    unk[20:, 1] = 8
    ref = known.copy()
    sim = orflag.simulate([({"u": 1}, ref, known, unk)], [100], draws=5)
    s = orflag.summarize(sim, ["u"]).set_index("rule")
    assert s.loc["or_split_local", "caught"] == 1.0
    assert s.loc["confidence_local", "caught"] == 0.5 and s.loc["distance_local", "caught"] == 0.5


def test_opentest_units_borrow_for_cohort_without_known():
    rows = []
    for m in ["msp", "mahalanobis", "combo_msp_maha"]:
        rows += [{"repeat": 0, "method": m, "cohort": "reference", "sample_id": "", "status": "reference", "score": v}
                 for v in range(5)]
        rows += [{"repeat": 0, "method": m, "cohort": "a", "sample_id": f"a{i}", "status": "known", "score": i}
                 for i in range(30)]
        rows += [{"repeat": 0, "method": m, "cohort": "p", "sample_id": f"p{i}", "status": "novel", "score": 99}
                 for i in range(3)]
    units = {k["cohort"]: (k, ref, kn, un) for k, ref, kn, un in orflag.opentest_units(pd.DataFrame(rows))}
    k, ref, kn, un = units["p"]
    assert k["calibrated_on"] == "other cohorts" and kn.shape == (30, 3) and un.shape == (3, 3) and ref.shape == (5, 3)
    assert units["a"][0]["calibrated_on"] == "own"
