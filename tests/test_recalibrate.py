import numpy as np
import pandas as pd

from rareflag.recalibrate import simulate, summarize, thresholds, to_markdown


def test_thresholds_recover_shift_and_scale():
    rng = np.random.default_rng(0)
    ref = rng.normal(0, 1, 20000)
    cal = rng.normal(2, 3, 20000)          # the new site: shifted by +2 and 3x wider
    t = thresholds(ref, cal, 0.05)
    q = np.quantile(cal, 0.95)              # the threshold that truly gives 5% at the new site
    assert abs(t["reference"] - 1.645) < 0.05
    assert abs(t["local"] - q) < 0.1 and abs(t["shift_scale"] - q) < 0.15
    assert abs(t["shift"] - (1.645 + 2)) < 0.1   # fixes the shift only, not the spread


def _scores(shift=1.0, n_known=600, n_unknown=10, seed=0):
    rng = np.random.default_rng(seed)
    rows = []
    for h in ["A", "B"]:
        for r in range(2):
            for group, n, mu in [("ref_known", 500, 0.0), ("val_known", n_known, shift), ("val_unknown", n_unknown, 4.0 + shift)]:
                rows.append(pd.DataFrame({"holdout": h, "kind": "class", "repeat": r, "method": "maha",
                                          "group": group, "sample_id": [f"{group}{i}" for i in range(n)],
                                          "score": rng.normal(mu, 1, n)}))
    return pd.concat(rows, ignore_index=True)


def test_recalibration_brings_false_alarms_back_to_target():
    sim = simulate(_scores(shift=1.0), n_cal=[20, 100], draws=20, false_alarm=0.05)
    s = summarize(sim).set_index(["n_cal", "rule"])
    assert s.loc[(100, "reference"), "false_alarm_mean"] > 0.2         # drifted: about 26%
    for rule in ("shift", "shift_scale", "local"):
        assert abs(s.loc[(100, rule), "false_alarm_mean"] - 0.05) < 0.03
    # small N: the plain local quantile is noisier than the median shift
    assert s.loc[(20, "local"), "false_alarm_p90"] >= s.loc[(20, "shift"), "false_alarm_p90"]
    assert s.loc[(100, "shift"), "caught_pooled"] > 0.8
    md = to_markdown(summarize(sim), 0.05, methods=["maha"])
    assert "| 20 | shift |" in md


def test_calibration_tumors_are_never_used_to_measure_false_alarms():
    sc = _scores(n_known=40)
    sim = simulate(sc, n_cal=[10, 25], draws=3)
    assert set(sim["n_cal"]) == {10}           # 25 would leave fewer than 20 to evaluate on
