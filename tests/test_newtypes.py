import numpy as np
import pandas as pd

from rareflag import newtypes as nt


def _world(seed=0, d=200):
    rng = np.random.default_rng(seed)
    centers = rng.random((5, d))  # 3 reference classes, 2 new types
    blob = lambda c, n: np.clip(centers[c] + 0.05 * rng.normal(size=(n, d)), 0, 1)
    Xref = np.vstack([blob(c, 30) for c in range(3)])
    meta = pd.DataFrame({"label": np.repeat(["A", "B", "C"], 30)})

    def lab(n, status, group, platform="EPIC"):
        return pd.DataFrame({"sample_id": [f"{group}{i}" for i in range(n)], "status": status,
                             "group": group, **({"platform": platform} if platform != "none" else {})})
    cohorts = {
        "pinned": (blob(3, 12), lab(12, nt.NOVEL, "PINNED (new pineal tumor)", "450K")),
        "bcor": (np.vstack([blob(4, 12), blob(0, 8)]),
                 pd.concat([lab(12, nt.NOVEL, "CNS tumor, EP300::BCOR fusion", None), lab(8, nt.KNOWN, "A", "none")], ignore_index=True)),
        "stjude": (blob(1, 15), lab(15, nt.KNOWN, "B", "none")),  # no platform column at all
    }
    return Xref, meta, cohorts


def test_fewshot_learns_new_type_without_false_calls():
    Xref, meta, cohorts = _world()
    pred = nt.fewshot(Xref, meta, cohorts, ns=(1, 3), draws=2, k_features=100, n_estimators=50, log=lambda *_: None)
    s = nt.summarize_fewshot(pred).set_index(["new_type", "n_examples", "method"])
    assert s.loc[("EP300::BCOR", 3, "nearest"), "recognised"] == 1.0
    assert s.loc[("PINNED", 3, "retrain"), "recognised"] > 0.8
    assert (s["false_calls_other_labs"] == 0).all() and (s["false_calls_same_lab"] == 0).all()
    assert s.loc[("PINNED", 3, "nearest"), "n_other_new"] == 12   # EP300::BCOR, still unknown
    assert s.loc[("EP300::BCOR", 3, "retrain"), "n_same_lab"] == 8   # the bcor cohort's known tumors
    assert s.loc[("PINNED", 1, "nearest"), "n_test"] == 11


def test_discover_finds_new_groups_as_candidates():
    Xref, meta, cohorts = _world()
    rows = [lab[["sample_id"]].assign(cohort=c) for c, (_, lab) in cohorts.items()
            if c != "stjude"]
    flagged = pd.concat(rows, ignore_index=True)  # new types + bcor's known tumors flagged
    lab, clusters, rec, m = nt.discover(Xref, cohorts, flagged, k_features=100, pca=10, min_cluster=4)
    assert m["n_flagged"] == 32
    r = rec.set_index("group")
    for g in ("PINNED (new pineal tumor)", "CNS tumor, EP300::BCOR fusion"):
        assert r.loc[g, "in_best_cluster"] == 1.0 and r.loc[g, "best_cluster_is_candidate"]
    assert not r.loc["A", "best_cluster_is_candidate"]   # flagged known tumors resemble reference class A


def test_flagged_from_scores_majority_vote():
    rows = []
    for r in range(3):
        rows += [{"repeat": r, "method": "m", "cohort": "reference", "sample_id": "", "score": s} for s in range(100)]
        rows += [{"repeat": r, "method": "m", "cohort": "x", "sample_id": "hi", "score": 200},
                 {"repeat": r, "method": "m", "cohort": "x", "sample_id": "mid", "score": 200 if r == 0 else 0}]
    f = nt.flagged_from_scores(pd.DataFrame(rows), "m")
    assert f["sample_id"].tolist() == ["hi"]
