"""Two-threshold flag: confidence and distance each get their own per-site threshold.

A tumor is flagged "unknown" if EITHER its classifier confidence is low OR its Mahalanobis
distance is high. The combined score (ood.TailCombiner) fuses both into one number, so
re-setting one local threshold moves both parts together; here each part keeps its own.

The false-alarm budget (e.g. 5%) is shared between the two parts:
  split    each part gets half (2.5% each). The union's false alarms are at most the sum,
           and lower when the two parts flag the same tumors.
  matched  both parts get the same level a, raised from half the budget until the union
           would flag more than the full budget of the calibration tumors. With few
           calibration tumors it often cannot be raised at all, and then equals split.
Thresholds come either from the reference cohort ("reference": no local data) or from N
known tumors run at the new site ("local"), as in rareflag.recalibrate. Single-score local
rules are computed on the same calibration draws for comparison.

Works from saved scores (nothing is refitted): a validation run (scores.csv.gz with holdout /
group columns) or an open-world run (rareflag.opentest; cohort / status columns).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

PARTS = ("msp", "mahalanobis")
COMBINED = "combo_msp_maha"


def split_thresholds(x: np.ndarray, false_alarm: float) -> np.ndarray:
    return np.quantile(x, 1.0 - false_alarm / 2, axis=0)


def matched_thresholds(x: np.ndarray, false_alarm: float, steps: int = 41) -> np.ndarray:
    """Largest common level a in [fa/2, fa] whose union flags at most fa of the rows of x."""
    best = split_thresholds(x, false_alarm)
    for a in np.linspace(false_alarm / 2, false_alarm, steps)[1:]:
        t = np.quantile(x, 1.0 - a, axis=0)
        if (x > t).any(axis=1).mean() > false_alarm:
            break
        best = t
    return best


def rules(ref: np.ndarray, cal: np.ndarray, false_alarm: float) -> dict[str, tuple[np.ndarray, list[int]]]:
    """rule -> (thresholds per part, which parts are used). ref/cal columns: PARTS then COMBINED."""
    q = 1.0 - false_alarm
    one = lambda x, j: np.where(np.arange(x.shape[1]) == j, np.quantile(x[:, j], q), np.inf)
    return {
        "confidence_local": (one(cal, 0), [0]),
        "distance_local": (one(cal, 1), [1]),
        "combined_local": (one(cal, 2), [2]),
        "or_split_reference": (np.r_[split_thresholds(ref[:, :2], false_alarm), np.inf], [0, 1]),
        "or_split_local": (np.r_[split_thresholds(cal[:, :2], false_alarm), np.inf], [0, 1]),
        "or_matched_reference": (np.r_[matched_thresholds(ref[:, :2], false_alarm), np.inf], [0, 1]),
        "or_matched_local": (np.r_[matched_thresholds(cal[:, :2], false_alarm), np.inf], [0, 1]),
    }


def flagged(x: np.ndarray, t: np.ndarray, parts: list[int]) -> np.ndarray:
    return (x[:, parts] > t[parts]).any(axis=1)


def simulate(units, n_cal, draws: int = 200, false_alarm: float = 0.05, seed: int = 0) -> pd.DataFrame:
    """units: iterable of (keys dict, ref, known, unknown), each an (n, 3) array of PARTS + COMBINED.

    For each N and draw, N known tumors set the local thresholds; false alarms are measured on
    the remaining known tumors, caught share on the unknown ones.
    """
    rng = np.random.default_rng(seed)
    rows = []
    for keys, ref, known, unk in units:
        for n in n_cal:
            if len(known) - n < 20 or not len(unk):
                continue
            for d in range(draws):
                idx = rng.permutation(len(known))
                cal, ev = known[idx[:n]], known[idx[n:]]
                for rule, (t, parts) in rules(ref, cal, false_alarm).items():
                    rows.append({**keys, "n_cal": n, "draw": d, "rule": rule,
                                 "false_alarm": float(flagged(ev, t, parts).mean()),
                                 "caught": float(flagged(unk, t, parts).mean()), "n_unknown": len(unk)})
    return pd.DataFrame(rows)


def summarize(sim: pd.DataFrame, by: list[str]) -> pd.DataFrame:
    """Mean false alarm, the rate 1 lab in 10 exceeds, and caught share pooled over unknown tumors."""
    def agg(g):
        per_draw = g.groupby("draw").apply(
            lambda d: pd.Series({"fa": d["false_alarm"].mean(), "caught": np.average(d["caught"], weights=d["n_unknown"])}),
            include_groups=False)
        return pd.Series({"false_alarm_mean": g["false_alarm"].mean(), "false_alarm_p90": per_draw["fa"].quantile(0.9),
                          "caught": np.average(g["caught"], weights=g["n_unknown"]),
                          "caught_p10": per_draw["caught"].quantile(0.1)})

    return sim.groupby(by + ["n_cal", "rule"], sort=False).apply(agg, include_groups=False).reset_index()


# ---------------------------------------------------------------- loading saved scores
def _wide(scores: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    """One row per tumor with a column per score. Rows follow the same order for every score
    within a group, so the position inside the group identifies the tumor."""
    s = scores[scores["method"].isin(PARTS + (COMBINED,))].copy()
    s["pos"] = s.groupby(keys + ["method"], sort=False).cumcount()
    w = s.pivot_table(index=keys + ["pos"], columns="method", values="score", sort=False)
    meta = s[s["method"] == PARTS[0]].set_index(keys + ["pos"]).drop(columns=["method", "score"])
    return w.join(meta)


def validation_units(scores: pd.DataFrame):
    """Units from a validation run: one per hidden class and repeat (classes only, as in recalibrate)."""
    sc = scores[scores["kind"] == "class"]
    w = _wide(sc, ["holdout", "repeat", "group"]).reset_index()
    for (h, r), g in w.groupby(["holdout", "repeat"], sort=False):
        arr = lambda grp: g.loc[g["group"] == grp, list(PARTS) + [COMBINED]].to_numpy()
        yield {"holdout": h, "repeat": r}, arr("ref_known"), arr("val_known"), arr("val_unknown")


def opentest_units(scores: pd.DataFrame):
    """Units from an open-world run: one per cohort and repeat. A cohort with no known tumors of
    its own (PINNED) is calibrated on the other cohorts' known tumors ("borrowed")."""
    w = _wide(scores, ["repeat", "cohort"]).reset_index()
    cols = list(PARTS) + [COMBINED]
    for r, g in w.groupby("repeat", sort=False):
        ref = g.loc[g["cohort"] == "reference", cols].to_numpy()
        ext = g[g["cohort"] != "reference"]
        for c, gc in ext.groupby("cohort", sort=False):
            known = gc.loc[gc["status"] == "known", cols].to_numpy()
            borrowed = not len(known)
            if borrowed:
                known = ext.loc[(ext["cohort"] != c) & (ext["status"] == "known"), cols].to_numpy()
            yield ({"cohort": c, "repeat": r, "calibrated_on": "other cohorts" if borrowed else "own"},
                   ref, known, gc.loc[gc["status"] == "novel", cols].to_numpy())


def to_markdown(summ: pd.DataFrame, by: list[str], title: str, false_alarm: float) -> str:
    fa = int(round(false_alarm * 100))
    L = [f"# {title}", "", f"Target false-alarm rate {fa}%. N = known tumors used to set local thresholds; "
         "false alarms measured on the rest. 'p90' = rate 1 lab in 10 exceeds; 'caught p10' = catch rate "
         "1 lab in 10 falls below.", "",
         "| " + "".join(f"{b} | " for b in by) + "N | Rule | False alarms (mean) | False alarms (p90) | Caught | Caught (p10) |",
         "|" + "---|" * (len(by) + 6)]
    for _, r in summ.iterrows():
        L.append("| " + "".join(f"{r[b]} | " for b in by) + f"{int(r.n_cal)} | {r.rule} | {r.false_alarm_mean:.1%} | "
                 f"{r.false_alarm_p90:.1%} | {r.caught:.0%} | {r.caught_p10:.0%} |")
    return "\n".join(L) + "\n"


def run(run_dir: str | Path, n_cal, draws: int = 200, false_alarm: float = 0.05, seed: int = 0):
    run_dir = Path(run_dir)
    scores = pd.read_csv(run_dir / "scores.csv.gz", keep_default_na=False, na_values=[""])
    if "cohort" in scores.columns:
        units, by, title = opentest_units(scores), ["cohort", "calibrated_on"], "Two-threshold flag: open-world cohorts"
    else:
        units, by, title = validation_units(scores), [], "Two-threshold flag: external validation (pooled over hidden classes)"
    sim = simulate(units, n_cal, draws, false_alarm, seed)
    summ = summarize(sim, by)
    summ.to_csv(run_dir / "two_threshold.csv", index=False)
    md = to_markdown(summ, by, title, false_alarm)
    (run_dir / "two_threshold.md").write_text(md, encoding="utf-8")
    return summ, md
