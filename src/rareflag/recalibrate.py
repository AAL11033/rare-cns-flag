"""Per-site threshold recalibration for the "unknown tumor type" flag.

Problem: a threshold set on the reference cohort at 5% false alarms gave 10-16% false alarms
on the external cohort, because scores shift between labs (FFPE vs frozen, scanner/array batch).

Fix studied here: the new site runs N of its own tumors of *known* types through the model and
re-sets the threshold from their scores. This simulation uses the scores saved by a validation
run (scores.csv.gz); nothing is refitted. For each held-out class, repeat and score, and for each
N, it draws `draws` random calibration sets from the external known tumors, sets the threshold,
and measures on the external tumors that were *not* used for calibration:
  false alarm  share of the remaining known tumors flagged (target: the false_alarm setting)
  caught       share of the external tumors of the hidden class flagged

Threshold rules:
  reference     unchanged reference threshold (no local data; the baseline)
  local         (1 - false_alarm) quantile of the N local scores. Unbiased but noisy for small N
                (with N = 20 and 5% the threshold is roughly the 2nd-highest local score)
  shift         reference threshold moved by (local median - reference median). Corrects a
                shift of the whole score distribution with few samples, not a change of spread
  shift_scale   local median + (reference threshold - reference median) x (local IQR / reference IQR).
                Corrects shift and spread
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

RULES = ("reference", "local", "shift", "shift_scale")


def _iqr(x: np.ndarray) -> float:
    q75, q25 = np.percentile(x, [75, 25])
    return max(float(q75 - q25), 1e-12)


def thresholds(ref: np.ndarray, cal: np.ndarray, false_alarm: float) -> dict[str, float]:
    q = 1.0 - false_alarm
    t_ref = float(np.quantile(ref, q))
    m_ref, m_cal = float(np.median(ref)), float(np.median(cal))
    return {
        "reference": t_ref,
        "local": float(np.quantile(cal, q)),
        "shift": t_ref + (m_cal - m_ref),
        "shift_scale": m_cal + (t_ref - m_ref) * _iqr(cal) / _iqr(ref),
    }


def simulate(scores: pd.DataFrame, n_cal: list[int], draws: int = 50, false_alarm: float = 0.05,
             seed: int = 0, kinds=("class",)) -> pd.DataFrame:
    """One row per (holdout, repeat, method, n_cal, draw, rule) with false_alarm and caught share."""
    rng = np.random.default_rng(seed)
    rows = []
    sc = scores[scores["kind"].isin(kinds)]
    for (h, r, m), g in sc.groupby(["holdout", "repeat", "method"], sort=False):
        ref = g.loc[g["group"] == "ref_known", "score"].to_numpy()
        known = g.loc[g["group"] == "val_known", "score"].to_numpy()
        unk = g.loc[g["group"] == "val_unknown", "score"].to_numpy()
        for n in n_cal:
            if n >= len(known) - 20:  # keep at least 20 known tumors to measure false alarms on
                continue
            for d in range(draws):
                idx = rng.permutation(len(known))
                cal, ev = known[idx[:n]], known[idx[n:]]
                for rule, t in thresholds(ref, cal, false_alarm).items():
                    rows.append({"holdout": h, "repeat": r, "method": m, "n_cal": n, "draw": d, "rule": rule,
                                 "false_alarm": float((ev > t).mean()), "caught": float((unk > t).mean()),
                                 "n_unknown": len(unk)})
    return pd.DataFrame(rows)


def summarize(sim: pd.DataFrame, false_alarm: float = 0.05) -> pd.DataFrame:
    """Per method, N and rule: mean false alarm, its spread over calibration draws (how often a lab
    would end up far above target), and caught share pooled over hidden tumors."""
    def agg(g):
        w = g["n_unknown"]
        # one value per draw (pooled over holdouts and repeats), so the spread is "what one lab sees"
        per_draw = g.groupby("draw").apply(
            lambda d: pd.Series({"fa": d["false_alarm"].mean(), "caught": np.average(d["caught"], weights=d["n_unknown"])}),
            include_groups=False)
        return pd.Series({
            "false_alarm_mean": g["false_alarm"].mean(),
            "false_alarm_p90": per_draw["fa"].quantile(0.9),
            "share_of_labs_over_2x_target": float((per_draw["fa"] > 2 * false_alarm).mean()),
            "caught_pooled": np.average(g["caught"], weights=w),
            "caught_p10": per_draw["caught"].quantile(0.1),
        })

    return sim.groupby(["method", "n_cal", "rule"], sort=False).apply(agg, include_groups=False).reset_index()


def to_markdown(summ: pd.DataFrame, false_alarm: float, methods=("mahalanobis", "combo_energy_maha", "energy")) -> str:
    fa = int(round(false_alarm * 100))
    lines = ["# Per-site threshold recalibration", "",
             f"Target false-alarm rate {fa}%. N = known external tumors used to re-set the threshold. "
             "False alarm and caught are measured on external tumors not used for calibration; "
             "'p90' = the false-alarm rate 1 lab in 10 would exceed, from repeated random calibration sets.", ""]
    for m in methods:
        g = summ[summ["method"] == m]
        if g.empty:
            continue
        lines += [f"## {m}", "", "| N local | Rule | False alarm (mean) | False alarm (p90) | Labs >2x target | Caught |",
                  "|---|---|---|---|---|---|"]
        for _, r in g.iterrows():
            lines.append(f"| {r['n_cal']} | {r['rule']} | {r['false_alarm_mean']:.1%} | {r['false_alarm_p90']:.1%} | "
                         f"{r['share_of_labs_over_2x_target']:.0%} | {r['caught_pooled']:.0%} |")
        lines.append("")
    return "\n".join(lines)


def run(run_dir: str | Path, n_cal: list[int], draws: int = 50, false_alarm: float = 0.05, seed: int = 0):
    run_dir = Path(run_dir)
    scores = pd.read_csv(run_dir / "scores.csv.gz")
    sim = simulate(scores, n_cal, draws, false_alarm, seed)
    summ = summarize(sim, false_alarm)
    summ.to_csv(run_dir / "recalibration.csv", index=False)
    md = to_markdown(summ, false_alarm, methods=list(dict.fromkeys(summ["method"])))
    (run_dir / "recalibration.md").write_text(md, encoding="utf-8")
    return summ, md
