"""External validation: train on the reference cohort, test unchanged on a second cohort.

For each held-out class (or family) and repeat:
  1. Fit exactly as in the benchmark on the reference cohort (hidden class excluded).
  2. Fix each score's threshold on the reference: the (1 - false_alarm) quantile of
     scores on reference known-test samples. Nothing is tuned on the new cohort.
  3. Score the external cohort. Its tumors of the hidden class are the unknowns;
     its tumors of classes the model was trained on are the knowns.
  4. Report AUROC on the external cohort, the share of external unknowns caught at
     the reference threshold, and the false-alarm rate that threshold actually gives
     on external knowns (it drifts if the cohorts differ, e.g. FFPE vs frozen).

Because each rare class has only a handful of external tumors, results are also
pooled over all held-out units (a tumor counted once per repeat).

Every score is also written to scores.csv.gz (reference known-test, external known, external
unknown), so per-site threshold recalibration can be studied afterwards without refitting
(see rareflag.recalibrate).
"""

from __future__ import annotations

import json
import time
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import balanced_accuracy_score

from . import ood
from .benchmark import BenchConfig, Fold, Holdout


def run_validation(Xref, meta_ref, Xval, meta_val, holdouts: list[Holdout], cfg: BenchConfig,
                   out_dir: str | Path, log=print) -> pd.DataFrame:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    cfg.holdouts = [{"name": h.name, "kind": h.kind} for h in holdouts]
    (out_dir / "config.json").write_text(json.dumps(asdict(cfg), indent=2))

    rows, per_sample, score_rows = [], [], []
    total, step, t0 = len(holdouts) * cfg.repeats, 0, time.time()
    for h in holdouts:
        val_unknown = h.mask(meta_val)
        if not val_unknown.any():
            log(f"  skip {h.name!r}: no tumors of this type in the validation cohort")
            continue
        for r in range(cfg.repeats):
            step += 1
            t = time.time()
            fold = Fold(Xref, meta_ref, h, cfg, r)
            trained = set(fold.classes_)
            val_known = ~val_unknown & meta_val["label"].isin(trained).to_numpy()

            s_ref, _ = fold.score(Xref[fold.te])
            s_vk, L_vk = fold.score(Xval[val_known])
            s_vu, L_vu = fold.score(Xval[val_unknown])
            val_acc = balanced_accuracy_score(meta_val["label"].to_numpy()[val_known], fold.classes_[L_vk.argmax(1)])

            for m in s_ref:
                thr = np.quantile(s_ref[m], 1.0 - cfg.false_alarm)
                rows.append({
                    "holdout": h.name, "kind": h.kind, "repeat": r, "method": m,
                    "n_val_unknown": int(val_unknown.sum()), "n_val_known": int(val_known.sum()),
                    "val_known_bal_acc": val_acc,
                    "val_auroc": ood.auroc(s_vk[m], s_vu[m]),
                    "val_caught": int((s_vu[m] > thr).sum()),
                    "val_caught_share": float((s_vu[m] > thr).mean()),
                    "val_false_alarm": float((s_vk[m] > thr).mean()),
                    "ref_false_alarm_target": cfg.false_alarm,
                })
            ids = meta_val["sample_id"].to_numpy()
            ref_ids = meta_ref["sample_id"].to_numpy()[fold.te]
            for m in s_ref:
                for group, sid, sc in (("ref_known", ref_ids, s_ref[m]), ("val_known", ids[val_known], s_vk[m]),
                                       ("val_unknown", ids[val_unknown], s_vu[m])):
                    score_rows.append(pd.DataFrame({"holdout": h.name, "kind": h.kind, "repeat": r, "method": m,
                                                    "group": group, "sample_id": sid, "score": sc}))
            pred = fold.classes_[L_vu.argmax(1)]
            per_sample.append(pd.DataFrame({
                "holdout": h.name, "repeat": r,
                "sample_id": meta_val["sample_id"].to_numpy()[val_unknown],
                "true_label": meta_val["label"].to_numpy()[val_unknown],
                "predicted_label": pred,
                **{f"score_{m}": s_vu[m] for m in s_vu},
            }))
            best = max((x for x in rows[-len(s_ref):]), key=lambda d: d["val_caught_share"])
            log(f"  [{step}/{total}] {h.name!r} repeat {r}: {int(val_unknown.sum())} external unknowns, "
                f"external known bal.acc={val_acc:.3f}, best caught={best['val_caught_share']:.0%} "
                f"({best['method']}) [{time.time() - t:.0f}s]")
            pd.DataFrame(rows).to_csv(out_dir / "per_repeat.csv", index=False)

    per = pd.DataFrame(rows)
    pd.concat(per_sample, ignore_index=True).to_csv(out_dir / "predictions.csv", index=False)
    pd.concat(score_rows, ignore_index=True).to_csv(out_dir / "scores.csv.gz", index=False)
    summary = per.groupby(["holdout", "kind", "method"], sort=False).agg(
        n_val_unknown=("n_val_unknown", "first"),
        val_known_bal_acc=("val_known_bal_acc", "mean"),
        val_auroc=("val_auroc", "mean"),
        val_caught_share=("val_caught_share", "mean"),
        val_false_alarm=("val_false_alarm", "mean"),
    ).reset_index()
    pooled = per[per.kind == "class"].groupby("method", sort=False).agg(
        caught=("val_caught", "sum"), unknowns=("n_val_unknown", "sum"),
        val_false_alarm=("val_false_alarm", "mean"), val_auroc_mean=("val_auroc", "mean"),
    ).reset_index()
    pooled["caught_share"] = pooled["caught"] / pooled["unknowns"]
    summary.to_csv(out_dir / "summary.csv", index=False)
    pooled.to_csv(out_dir / "pooled.csv", index=False)
    (out_dir / "summary.md").write_text(_markdown(summary, pooled, cfg), encoding="utf-8")
    log(f"  done in {time.time() - t0:.0f}s -> {out_dir}")
    return summary


def _markdown(summary: pd.DataFrame, pooled: pd.DataFrame, cfg: BenchConfig) -> str:
    fa = int(round(cfg.false_alarm * 100))
    methods = list(dict.fromkeys(summary["method"]))
    lines = [
        "# External validation",
        "",
        f"Trained on the reference cohort; thresholds fixed there at {fa}% false alarms; applied unchanged "
        f"to the external cohort. Model `{cfg.model}`, {cfg.repeats} repeat(s).",
        "",
        "## Pooled over held-out classes (each tumor counted once per repeat)",
        "",
        "| Score | Caught | External false-alarm rate | Mean external AUROC |",
        "|---|---|---|---|",
    ]
    for _, r in pooled.iterrows():
        lines.append(f"| {r['method']} | {int(r['caught'])}/{int(r['unknowns'])} ({r['caught_share']:.0%}) | "
                     f"{r['val_false_alarm']:.1%} (target {fa}%) | {r['val_auroc_mean']:.3f} |")
    lines += ["", "## Per held-out class: share caught at the reference threshold", "",
              "| Held out | n external | " + " | ".join(methods) + " |",
              "|" + "---|" * (2 + len(methods))]
    for (h, kind), g in summary.groupby(["holdout", "kind"], sort=False):
        g = g.set_index("method")
        label = f"{h} (all {kind})" if kind == "family" else h
        lines.append(f"| {label} | {int(g.iloc[0]['n_val_unknown'])} | "
                     + " | ".join(f"{g.loc[m, 'val_caught_share']:.0%}" for m in methods) + " |")
    lines += ["", "External false-alarm rate per score (known external tumors wrongly flagged; target "
              f"{fa}%): see summary.csv column val_false_alarm.", ""]
    return "\n".join(lines) + "\n"
