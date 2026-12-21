"""Leave-one-class-out benchmark: hide a tumor type from training, then ask whether
the model flags those tumors as "unknown" instead of confidently mislabelling them.

For each held-out class (or family) and each repeat:
  1. Known samples (every other class) are split train/test, stratified by class.
  2. The k most variable probes are chosen from the pool using TRAINING samples only.
  3. A closed-set classifier is trained on the known classes.
  4. Every unknown-class score is computed for known-test samples and for all
     held-out samples; we measure how well the score separates the two.

Outputs (in the run directory):
  config.json        settings used
  per_repeat.csv     one row per held-out unit x repeat x method
  predictions.csv    what each hidden tumor was called, with its scores
  known_scores.csv.gz  the scores of the held-out KNOWN tumors of every fold (these set the
                     threshold, so confidence intervals need them)
  summary.csv        mean and sd over repeats
  summary.md         readable table
"""

from __future__ import annotations

import json
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.metrics import balanced_accuracy_score
from sklearn.model_selection import train_test_split

from . import ood
from .models import make_model

# Rare infant / pediatric classes from the project brief, using GSE90496 labels.
PRESETS: dict[str, dict[str, list[str]]] = {
    "infant": {
        "classes": [
            "ETMR",            # embryonal tumor with multilayered rosettes
            "CNS NB, FOXR2",   # CNS neuroblastoma, FOXR2-activated
            "HGNET, BCOR",     # CNS tumor with BCOR alteration
            "ATRT, MYC",
            "ATRT, SHH",
            "ATRT, TYR",
            "HGNET, MN1",      # astroblastoma, MN1-altered
            "EFT, CIC",        # CIC-rearranged sarcoma
            "PLEX, PED A",     # choroid plexus tumor, pediatric A
            "PLEX, PED B",     # choroid plexus tumor, pediatric B
        ],
        "families": ["ATRT"],  # hide all ATRT subclasses at once
    },
}


@dataclass
class BenchConfig:
    model: str = "logreg"
    k_features: int = 10_000
    pca_components: int = 64
    knn_k: int = 10
    repeats: int = 3
    test_frac: float = 0.2
    seed: int = 0
    C: float = 0.1
    n_estimators: int = 500
    false_alarm: float = 0.05
    combine: bool = False      # add combined scores (see ood.COMBOS)
    calib_frac: float = 0.15   # share of training data held back to scale scores for combining
    baselines: bool = False    # also score with published methods (rareflag.baselines: 1D-SSA, OpenMax)
    holdouts: list[dict] = field(default_factory=list)


@dataclass(frozen=True)
class Holdout:
    name: str
    kind: str  # "class" or "family"

    def mask(self, meta: pd.DataFrame) -> np.ndarray:
        col = "label" if self.kind == "class" else "family"
        return (meta[col] == self.name).to_numpy()


def resolve_holdouts(meta: pd.DataFrame, classes=(), families=(), preset: str | None = None, all_classes=False):
    classes, families = list(classes), list(families)
    if preset:
        if preset not in PRESETS:
            raise ValueError(f"unknown preset {preset!r}; choose from {sorted(PRESETS)}")
        classes += PRESETS[preset]["classes"]
        families += PRESETS[preset]["families"]
    if all_classes:
        classes += sorted(meta["label"].unique())
    known_labels, known_fams = set(meta["label"]), set(meta["family"])
    out, missing = [], []
    for c in dict.fromkeys(classes):
        (out.append(Holdout(c, "class")) if c in known_labels else missing.append(c))
    for f in dict.fromkeys(families):
        (out.append(Holdout(f, "family")) if f in known_fams else missing.append(f))
    if missing:
        print(f"  warning: not found in this dataset, skipped: {missing}")
    if not out:
        raise ValueError("nothing to hold out; pass --holdout, --holdout-family, --preset or --all-classes")
    return out


def top_variance_columns(X: np.ndarray, rows: np.ndarray, k: int, block: int = 4096) -> np.ndarray:
    n = X.shape[1]
    if k >= n:
        return np.arange(n)
    var = np.empty(n)
    for s in range(0, n, block):
        var[s : s + block] = X[rows, s : s + block].var(axis=0)
    return np.sort(np.argpartition(var, -k)[-k:])


class Fold:
    """One trained fold: known classes split train/test, model + embedding fitted on train.

    score(Xrows) scores any samples given as rows of the FULL probe pool (same
    probe order as the pool), so it works for held-out reference samples and
    for an external cohort alike.
    """

    def __init__(self, X, meta, holdout: Holdout, cfg: BenchConfig, repeat: int):
        self.cfg, self.holdout, self.repeat = cfg, holdout, repeat
        labels = meta["label"].to_numpy()
        unknown = holdout.mask(meta)
        known_idx = np.flatnonzero(~unknown)
        self.unknown_idx = np.flatnonzero(unknown)

        counts = pd.Series(labels[known_idx]).value_counts()
        too_small = counts[counts < 2].index
        if len(too_small):  # stratified split needs >= 2 per class
            known_idx = known_idx[~np.isin(labels[known_idx], too_small)]

        self.seed = seed = cfg.seed + 1000 * repeat
        tr, te = train_test_split(known_idx, test_size=cfg.test_frac, stratify=labels[known_idx], random_state=seed)
        cal = np.empty(0, dtype=int)
        if cfg.combine:  # hold back part of TRAINING data to put the scores on one scale
            tr, cal = train_test_split(tr, test_size=cfg.calib_frac, stratify=labels[tr], random_state=seed + 1)
        self.tr, self.te, self.cal = tr, te, cal
        self.cols = top_variance_columns(X, tr, cfg.k_features)
        Xtr = X[np.ix_(tr, self.cols)]
        ytr = labels[tr]

        self.model = make_model(cfg.model, seed=seed, C=cfg.C, n_estimators=cfg.n_estimators).fit(Xtr, ytr)
        n_comp = max(2, min(cfg.pca_components, len(tr) - 1, Xtr.shape[1]))
        self.pca = PCA(n_components=n_comp, random_state=seed).fit(Xtr)
        Ztr = self.pca.transform(Xtr)
        self.maha = ood.Mahalanobis().fit(Ztr, ytr)
        self.knn = ood.KNNDistance(cfg.knn_k).fit(Ztr)
        self.base = None
        if cfg.baselines:
            from .baselines import Baselines

            self.base = Baselines(seed).fit(Xtr, ytr)

        self.combiners = {}
        if cfg.combine:
            s_cal, _ = self._base_scores(X[cal])
            for name, parts in ood.COMBOS.items():
                if all(p in s_cal for p in parts):
                    self.combiners[name] = ood.TailCombiner(parts).fit(s_cal)

    @property
    def classes_(self):
        return self.model.classes_

    def _base_scores(self, Xrows: np.ndarray):
        Xs = Xrows[:, self.cols]
        L, Z = self.model.logits(Xs), self.pca.transform(Xs)
        s = {
            "msp": ood.score_msp(L),
            "energy": ood.score_energy(L),
            "mahalanobis": self.maha.score(Z),
            "knn": self.knn.score(Z),
        }
        if self.cfg.model == "rf":  # logits are log-probabilities, so energy is constant
            del s["energy"]
        if self.base is not None:
            s.update(self.base.score(Xs))
        return s, L

    def score(self, Xrows: np.ndarray):
        """Return ({method: scores}, logits) for samples given as full-pool rows."""
        s, L = self._base_scores(Xrows)
        for name, comb in self.combiners.items():
            s[name] = comb.score(s)
        return s, L


def run_one(X, meta, holdout: Holdout, cfg: BenchConfig, repeat: int):
    labels = meta["label"].to_numpy()
    families = meta["family"].to_numpy()
    fold = Fold(X, meta, holdout, cfg, repeat)
    model, tr, te, cal, unknown_idx = fold.model, fold.tr, fold.te, fold.cal, fold.unknown_idx

    s_te, L_te = fold.score(X[te])
    s_un, L_un = fold.score(X[unknown_idx])
    known_bal_acc = balanced_accuracy_score(labels[te], model.classes_[L_te.argmax(1)])
    scores = {m: (s_te[m], s_un[m]) for m in s_te}

    base = {
        "holdout": holdout.name,
        "kind": holdout.kind,
        "repeat": repeat,
        "n_train": len(tr),
        "n_calib": len(cal),
        "n_known_test": len(te),
        "n_unknown": len(unknown_idx),
        "n_known_classes": len(model.classes_),
        "known_bal_acc": known_bal_acc,
    }
    rows = []
    for method, (s_known, s_unknown) in scores.items():
        rows.append(
            {
                **base,
                "method": method,
                "auroc": ood.auroc(s_known, s_unknown),
                "detect_at_fa": ood.detection_at_false_alarm(s_known, s_unknown, cfg.false_alarm),
                "fa_at_95_detect": ood.false_alarm_at_detection(s_known, s_unknown, 0.95),
            }
        )

    probs = np.exp(L_un - L_un.max(1, keepdims=True))
    probs /= probs.sum(1, keepdims=True)
    pred = model.classes_[L_un.argmax(1)]
    pred_family = pd.Series(pred).str.split(",").str[0].str.strip().to_numpy()
    preds = pd.DataFrame(
        {
            "holdout": holdout.name,
            "repeat": repeat,
            "sample_id": meta["sample_id"].to_numpy()[unknown_idx],
            "true_label": labels[unknown_idx],
            "predicted_label": pred,
            "predicted_family_matches": pred_family == families[unknown_idx],
            "max_prob": probs.max(1),
            **{f"score_{m}": s[1] for m, s in scores.items()},
        }
    )
    known = pd.DataFrame(
        {
            "holdout": holdout.name,
            "repeat": repeat,
            "sample_id": meta["sample_id"].to_numpy()[te],
            "true_label": labels[te],
            **{f"score_{m}": s[0] for m, s in scores.items()},
        }
    )
    return rows, preds, known


def summarize(per_repeat: pd.DataFrame, preds: pd.DataFrame) -> pd.DataFrame:
    g = per_repeat.groupby(["holdout", "kind", "method"], sort=False)
    summ = g.agg(
        n_unknown=("n_unknown", "first"),
        known_bal_acc=("known_bal_acc", "mean"),
        auroc_mean=("auroc", "mean"),
        auroc_sd=("auroc", "std"),
        detect_at_fa_mean=("detect_at_fa", "mean"),
        fa_at_95_detect_mean=("fa_at_95_detect", "mean"),
    ).reset_index()
    pp = preds.groupby("holdout").agg(
        usually_called=("predicted_label", lambda s: s.value_counts().index[0]),
        usually_called_share=("predicted_label", lambda s: s.value_counts(normalize=True).iloc[0]),
        median_confidence=("max_prob", "median"),
        same_family_share=("predicted_family_matches", "mean"),
    )
    return summ.merge(pp, left_on="holdout", right_index=True, how="left")


def to_markdown(summary: pd.DataFrame, cfg: BenchConfig, names: dict[str, str] | None = None) -> str:
    names = names or {}
    methods = list(dict.fromkeys(summary["method"]))
    fa = int(round(cfg.false_alarm * 100))
    lines = [
        "# Rare-tumor flag benchmark",
        "",
        f"Model `{cfg.model}`, {cfg.k_features:,} probes, {cfg.repeats} repeat(s), "
        f"PCA {cfg.pca_components} for embedding scores.",
        "",
        "**AUROC**: 0.5 = no better than chance at telling the hidden tumor type from known types; 1.0 = perfect.",
        f"**Caught @{fa}% FA**: share of hidden-type tumors flagged when {fa}% of known tumors are also (wrongly) flagged.",
        "**Usually called**: the known class the model most often assigned to the hidden tumors, with its median confidence.",
        "",
        "| Held out | n | Known-class bal. acc | "
        + " | ".join(f"AUROC {m}" for m in methods)
        + f" | Best caught @{fa}% FA | Usually called (median conf.) |",
        "|" + "---|" * (4 + len(methods) + 1),
    ]
    for (holdout, kind), grp in summary.groupby(["holdout", "kind"], sort=False):
        grp = grp.set_index("method")
        label = f"{holdout} (all {kind})" if kind == "family" else holdout
        if holdout in names:
            label += f"<br><sub>{names[holdout]}</sub>"
        aurocs = " | ".join(
            f"{grp.loc[m, 'auroc_mean']:.3f}" + (f" ± {grp.loc[m, 'auroc_sd']:.3f}" if cfg.repeats > 1 else "")
            for m in methods
        )
        best = grp["detect_at_fa_mean"].idxmax()
        first = grp.iloc[0]
        lines.append(
            f"| {label} | {int(first['n_unknown'])} | {first['known_bal_acc']:.3f} | {aurocs} | "
            f"{grp.loc[best, 'detect_at_fa_mean']:.0%} ({best}) | "
            f"{first['usually_called']} ({first['median_confidence']:.2f}) |"
        )
    lines += [
        "",
        "Caveats: one cohort (GSE90496) with no external validation; the probe pool was pre-selected by "
        "variance over all samples (see preprocess.py); subclasses of a family still in training "
        "(e.g. other ATRT subtypes) make a hidden subclass a *near* unknown, which is expected to be harder.",
    ]
    return "\n".join(lines) + "\n"


def run_benchmark(X, meta, holdouts: list[Holdout], cfg: BenchConfig, out_dir: str | Path, names=None, log=print):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    cfg.holdouts = [{"name": h.name, "kind": h.kind} for h in holdouts]
    (out_dir / "config.json").write_text(json.dumps(asdict(cfg), indent=2))

    all_rows, all_preds, all_known = [], [], []
    t0 = time.time()
    total = len(holdouts) * cfg.repeats
    step = 0
    for h in holdouts:
        for r in range(cfg.repeats):
            step += 1
            t = time.time()
            rows, preds, known = run_one(X, meta, h, cfg, r)
            all_rows += rows
            all_preds.append(preds)
            all_known.append(known)
            best = max(rows, key=lambda d: d["auroc"])
            log(
                f"  [{step}/{total}] {h.name!r} ({h.kind}) repeat {r}: n_unknown={rows[0]['n_unknown']}, "
                f"known bal.acc={rows[0]['known_bal_acc']:.3f}, best AUROC={best['auroc']:.3f} ({best['method']}) "
                f"[{time.time() - t:.0f}s]"
            )
            # write as we go so a long run can be inspected early
            pd.DataFrame(all_rows).to_csv(out_dir / "per_repeat.csv", index=False)

    per_repeat = pd.DataFrame(all_rows)
    preds = pd.concat(all_preds, ignore_index=True)
    summary = summarize(per_repeat, preds)
    preds.to_csv(out_dir / "predictions.csv", index=False)
    pd.concat(all_known, ignore_index=True).to_csv(out_dir / "known_scores.csv.gz", index=False)
    summary.to_csv(out_dir / "summary.csv", index=False)
    (out_dir / "summary.md").write_text(to_markdown(summary, cfg, names), encoding="utf-8")
    log(f"  done in {time.time() - t0:.0f}s -> {out_dir}")
    return summary
