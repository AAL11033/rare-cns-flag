"""Beyond "unknown": naming newly described tumor types, and finding candidate new ones.

Two studies on the public open-world cohorts (see opentest.py):

few-shot   A new tumor type is described in a paper with a handful of cases. How many examples must be
           added before the classifier recognises the next case? For each new type (PINNED pineal
           tumors, EP300::BCOR CNS tumors), n examples (1, 2, 3, 5, 10; several random draws) are added
           to the 91 reference classes and the rest of that type is the test set. Two ways to add them:
             retrain  the calibrated random forest is retrained with the new class (how classifier
                      versions are updated); "confident" = calibrated probability >= 0.9, the cut-off
                      Heidelberg uses for a match.
             nearest  no retraining: a tumor takes the label of its most correlated training tumor
                      (reference tumors + the n new examples).
           False calls: known-type external tumors given the new label. Tumors from the same lab as the
           new type's examples are reported separately, because a class learned from one lab's samples
           can pick up that lab's processing instead of the biology. Absorbed: tumors of *other*
           still-unknown types given the new label (a newly added class can become a catch-all).

discover   Can groups of flagged tumors reveal types nobody has described yet? Tumors flagged as
           unknown in the open-world test (majority of repeats, 5% reference false-alarm threshold) are
           clustered (HDBSCAN on a PCA fitted to reference tumors only). Each cluster is compared with
           the true groups, and called a *candidate new type* when its members resemble each other more
           than they resemble any reference tumor. Good behaviour: each real new group forms its own
           cluster, and the false alarms (known types) stay scattered or join no candidate.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import softmax
from sklearn.cluster import HDBSCAN
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_rand_score

from .benchmark import top_variance_columns
from .models import make_model
from .opentest import KNOWN, NOVEL, SKIP

NEW_TYPES = {  # name -> (cohort, group)
    "PINNED": ("pinned", "PINNED (new pineal tumor)"),
    "EP300::BCOR": ("bcor", "CNS tumor, EP300::BCOR fusion"),
}
CONFIDENT = 0.9


def _rowcorr(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Pearson correlation of every row of A with every row of B."""
    A = A - A.mean(1, keepdims=True)
    B = B - B.mean(1, keepdims=True)
    A /= np.linalg.norm(A, axis=1, keepdims=True) + 1e-12
    B /= np.linalg.norm(B, axis=1, keepdims=True) + 1e-12
    return A @ B.T


def _external(prepared: dict) -> tuple[np.ndarray, pd.DataFrame]:
    Xs, labs = [], []
    for name, (X, lab) in prepared.items():
        keep = (lab["status"] != SKIP).to_numpy()
        Xs.append(X[keep])
        plat = lab["platform"] if "platform" in lab else pd.Series(np.nan, index=lab.index)
        labs.append(lab[keep].assign(cohort=name, platform=plat[keep].astype(object).fillna("unknown").astype(str)))
    return np.vstack(Xs), pd.concat(labs, ignore_index=True)


# ---------------------------------------------------------------- few-shot


def fewshot(Xref, meta_ref, prepared: dict, ns=(1, 2, 3, 5, 10), draws: int = 5, k_features: int = 10_000,
            n_estimators: int = 500, seed: int = 0, types=None, checkpoint_dir=None, log=print) -> pd.DataFrame:
    """Per-tumor predictions for every (new type, n, draw, method). See module docstring.
    With checkpoint_dir, each new type's predictions are saved as soon as they are done and reused on rerun."""
    Xe, le = _external(prepared)
    yref = meta_ref["label"].to_numpy()
    done = []
    for tname in types or NEW_TYPES:
        ck = Path(checkpoint_dir) / f"fewshot_{''.join(ch for ch in tname if ch.isalnum())}.csv.gz" if checkpoint_dir else None
        if ck is not None and ck.exists():
            log(f"  {tname}: reusing {ck.name}")
            done.append(pd.read_csv(ck))
            continue
        rows = []
        cohort, group = NEW_TYPES[tname]
        is_t = ((le["cohort"] == cohort) & (le["group"] == group) & (le["status"] == NOVEL)).to_numpy()
        pool = np.flatnonzero(is_t)
        for n in ns:
            if n >= len(pool):
                continue
            for d in range(draws):
                t = time.time()
                rng = np.random.default_rng([seed, n, d, len(tname)])
                pick = rng.choice(pool, n, replace=False)
                test = np.setdiff1d(np.arange(len(le)), pick)
                Xtr = np.vstack([Xref, Xe[pick]])
                ytr = np.concatenate([yref, np.full(n, tname, dtype=object)]).astype(str)
                cols = top_variance_columns(Xtr, np.arange(len(Xtr)), k_features)
                base = le.iloc[test][["cohort", "sample_id", "status", "group", "platform"]].assign(
                    new_type=tname, n=n, draw=d, is_target=is_t[test],
                    example_platforms=",".join(sorted(set(le["platform"].iloc[pick].astype(str)))))

                model = make_model("rf_cal", seed=seed + d, n_estimators=n_estimators).fit(Xtr[:, cols], ytr)
                P = softmax(model.logits(Xe[test][:, cols]), axis=1)
                rows.append(base.assign(method="retrain", predicted=model.classes_[P.argmax(1)],
                                        probability=P.max(1)))

                C = _rowcorr(Xe[test][:, cols], Xtr[:, cols])
                nn = C.argmax(1)
                rows.append(base.assign(method="nearest", predicted=ytr[nn], probability=C[np.arange(len(nn)), nn]))
                r = rows[-2]
                log(f"  {tname}, n={n}, draw {d}: retrain recognised "
                    f"{(r.loc[r.is_target, 'predicted'] == tname).mean():.0%}, nearest "
                    f"{(rows[-1].loc[rows[-1].is_target, 'predicted'] == tname).mean():.0%} [{time.time() - t:.0f}s]")
        part = pd.concat(rows, ignore_index=True)
        if ck is not None:
            ck.parent.mkdir(parents=True, exist_ok=True)
            part.to_csv(ck, index=False)
        done.append(part)
    return pd.concat(done, ignore_index=True)


def summarize_fewshot(pred: pd.DataFrame) -> pd.DataFrame:
    out = []
    for (tname, n, method), g in pred.groupby(["new_type", "n", "method"], sort=False):
        cohort = NEW_TYPES[tname][0]
        per_draw = []
        for d, gd in g.groupby("draw"):
            tgt = gd[gd.is_target]
            called = (gd["predicted"] == tname).to_numpy()
            known = (gd["status"] == KNOWN).to_numpy()
            same = (gd["cohort"] == cohort).to_numpy()
            other_new = (~gd.is_target & (gd["status"] == NOVEL)).to_numpy()
            per_draw.append({
                "recognised": called[gd.is_target.to_numpy()].mean(),
                "recognised_confident": ((tgt["predicted"] == tname) & (tgt["probability"] >= CONFIDENT)).mean()
                if method == "retrain" else np.nan,
                "false_calls_other_labs": int((called & known & ~same).sum()),
                "false_calls_same_lab": int((called & known & same).sum()),
                "absorbed_other_new": int((called & other_new).sum()),
                "n_other_labs": int((known & ~same).sum()), "n_same_lab": int((known & same).sum()),
                "n_other_new": int(other_new.sum()), "n_test": len(tgt),
            })
        pdf = pd.DataFrame(per_draw)
        out.append({"new_type": tname, "n_examples": n, "method": method, "draws": len(pdf),
                    "n_test": int(pdf["n_test"].iloc[0]),
                    "recognised": pdf["recognised"].mean(), "recognised_min": pdf["recognised"].min(),
                    "recognised_max": pdf["recognised"].max(),
                    "recognised_confident": pdf["recognised_confident"].mean(),
                    "false_calls_other_labs": pdf["false_calls_other_labs"].mean(),
                    "n_other_labs": int(pdf["n_other_labs"].iloc[0]),
                    "false_calls_same_lab": pdf["false_calls_same_lab"].mean(),
                    "n_same_lab": int(pdf["n_same_lab"].iloc[0]),
                    "absorbed_other_new": pdf["absorbed_other_new"].mean(),
                    "n_other_new": int(pdf["n_other_new"].iloc[0])})
    return pd.DataFrame(out)


# ---------------------------------------------------------------- discovery


def flagged_from_scores(scores: pd.DataFrame, method: str, false_alarm: float = 0.05) -> pd.DataFrame:
    """Tumors flagged in the majority of repeats, from an open-world run's scores.csv.gz."""
    s = scores[scores["method"] == method]
    votes = []
    for r, g in s.groupby("repeat"):
        thr = np.quantile(g.loc[g.cohort == "reference", "score"], 1 - false_alarm)
        e = g[g.cohort != "reference"]
        votes.append(e.assign(flag=(e["score"] > thr).astype(int))[["cohort", "sample_id", "flag"]])
    v = pd.concat(votes).groupby(["cohort", "sample_id"])["flag"].mean()
    return v[v > 0.5].reset_index()[["cohort", "sample_id"]]


def discover(Xref, prepared: dict, flagged: pd.DataFrame, k_features: int = 10_000, pca: int = 50,
             min_cluster: int = 5, seed: int = 0):
    """Cluster flagged tumors. Returns (per-tumor table, per-cluster table, metrics dict)."""
    Xe, le = _external(prepared)
    key = le[["cohort", "sample_id"]].astype(str).agg("|".join, axis=1)
    want = set(flagged[["cohort", "sample_id"]].astype(str).agg("|".join, axis=1))
    sel = key.isin(want).to_numpy()
    X, lab = Xe[sel], le[sel].reset_index(drop=True)

    cols = top_variance_columns(Xref, np.arange(len(Xref)), k_features)
    p = PCA(n_components=min(pca, len(Xref) - 1), random_state=seed).fit(Xref[:, cols])
    Z = p.transform(X[:, cols])
    Z /= np.linalg.norm(Z, axis=1, keepdims=True) + 1e-12
    cl = HDBSCAN(min_cluster_size=min_cluster).fit_predict(Z)
    lab["cluster"] = cl

    to_ref = _rowcorr(X[:, cols], Xref[:, cols]).max(1)
    lab["max_corr_reference"] = to_ref
    clusters = []
    for c in sorted(set(cl) - {-1}):
        m = cl == c
        within = _rowcorr(X[m][:, cols], X[m][:, cols])
        within = within[~np.eye(m.sum(), dtype=bool)].reshape(m.sum(), -1).max(1)  # nearest fellow member
        top = lab.loc[m, "group"].value_counts()
        clusters.append({"cluster": c, "size": int(m.sum()), "top_group": top.index[0],
                         "top_share": top.iloc[0] / m.sum(),
                         "groups": "; ".join(f"{g} ({k})" for g, k in top.items()),
                         "status": "; ".join(f"{s} ({k})" for s, k in lab.loc[m, "status"].value_counts().items()),
                         "cohorts": "; ".join(f"{s} ({k})" for s, k in lab.loc[m, "cohort"].value_counts().items()),
                         "platforms": "; ".join(f"{s} ({k})" for s, k in lab.loc[m, "platform"].astype(str).value_counts().items()),
                         "median_corr_nearest_member": float(np.median(within)),
                         "median_corr_nearest_reference": float(np.median(to_ref[m])),
                         })
    cdf = pd.DataFrame(clusters)
    if len(cdf):
        cdf["candidate_new_type"] = cdf["median_corr_nearest_member"] > cdf["median_corr_nearest_reference"]

    # how well real groups are recovered: for each group with >= min_cluster flagged members, the share of its
    # members in the one cluster that holds most of them, and that cluster's purity
    rec = []
    for (status, g), gg in lab.groupby(["status", "group"]):
        if len(gg) < min_cluster:
            continue
        inc = gg[gg.cluster >= 0]["cluster"].value_counts()
        best = inc.index[0] if len(inc) else None
        row = {"status": status, "group": g, "n_flagged": len(gg),
               "in_best_cluster": inc.iloc[0] / len(gg) if len(inc) else 0.0,
               "unclustered": float((gg.cluster == -1).mean()),
               "best_cluster": best,
               "best_cluster_purity": float(cdf.loc[cdf.cluster == best, "top_share"].iloc[0]) if best is not None else np.nan,
               "best_cluster_is_candidate": bool(cdf.loc[cdf.cluster == best, "candidate_new_type"].iloc[0]) if best is not None else False}
        rec.append(row)
    metrics = {
        "n_flagged": int(len(lab)), "n_novel": int((lab.status == NOVEL).sum()), "n_known": int((lab.status == KNOWN).sum()),
        "n_clusters": int(len(cdf)), "n_candidates": int(cdf["candidate_new_type"].sum()) if len(cdf) else 0,
        "unclustered_novel": float((lab.loc[lab.status == NOVEL, "cluster"] == -1).mean()),
        "unclustered_known": float((lab.loc[lab.status == KNOWN, "cluster"] == -1).mean()),
        "ari_novel": float(adjusted_rand_score(lab.loc[lab.status == NOVEL, "group"],
                                               lab.loc[lab.status == NOVEL, "cluster"])),
    }
    return lab, cdf, pd.DataFrame(rec), metrics


# ---------------------------------------------------------------- report


def to_markdown(fs: pd.DataFrame | None, clusters=None, recovery=None, metrics=None) -> str:
    L = ["# New tumor types: recognising them from a few examples, and finding them", ""]
    if fs is not None and len(fs):
        L += ["## Few examples: how many are needed to recognise a new type?", "",
              "Recognised = share of the remaining tumors of the new type given its label (mean over draws, "
              "with the worst and best draw). Confident = also calibrated probability >= 0.9. False calls = "
              "average number of known-type tumors given the new label. Absorbed = average number of tumors of "
              "other, still-unknown types given the new label.", "",
              "| New type | Examples added | Method | Recognised | Worst-best draw | Confident | "
              "False calls, other labs | False calls, same lab | Absorbed |", "|---|---|---|---|---|---|---|---|---|"]
        for _, r in fs.iterrows():
            conf = f"{r.recognised_confident:.0%}" if pd.notna(r.recognised_confident) else "-"
            same = f"{r.false_calls_same_lab:.1f} / {r.n_same_lab}" if r.n_same_lab else "-"
            L.append(f"| {r.new_type} | {r.n_examples} | {r.method} | {r.recognised:.0%} | "
                     f"{r.recognised_min:.0%}-{r.recognised_max:.0%} | {conf} | "
                     f"{r.false_calls_other_labs:.1f} / {r.n_other_labs} | {same} | "
                     f"{r.absorbed_other_new:.1f} / {r.n_other_new} |")
        L.append("")
    if metrics:
        L += ["## Discovery: do flagged tumors group into their true types?", "",
              f"{metrics['n_flagged']} flagged tumors ({metrics['n_novel']} of new types, {metrics['n_known']} "
              f"false alarms of known types) formed {metrics['n_clusters']} clusters, "
              f"{metrics['n_candidates']} of them candidate new types. Unclustered: "
              f"{metrics['unclustered_novel']:.0%} of new-type tumors, {metrics['unclustered_known']:.0%} of false "
              f"alarms. Agreement of clusters with true new groups (adjusted Rand index): {metrics['ari_novel']:.2f}.", ""]
        if recovery is not None and len(recovery):
            L += ["| Group | Status | Flagged | In its main cluster | Unclustered | Cluster purity | Candidate? |",
                  "|---|---|---|---|---|---|---|"]
            for _, r in recovery.sort_values(["status", "n_flagged"], ascending=[False, False]).iterrows():
                pur = f"{r.best_cluster_purity:.0%}" if pd.notna(r.best_cluster_purity) else "-"
                L.append(f"| {r.group} | {r.status} | {r.n_flagged} | {r.in_best_cluster:.0%} | {r.unclustered:.0%} "
                         f"| {pur} | {'yes' if r.best_cluster_is_candidate else 'no'} |")
            L.append("")
        if clusters is not None and len(clusters):
            L += ["| Cluster | Size | Main group (share) | Arrays | Nearest member r | Nearest reference r | Candidate? |",
                  "|---|---|---|---|---|---|---|"]
            for _, c in clusters.iterrows():
                L.append(f"| {c.cluster} | {c['size']} | {c.top_group} ({c.top_share:.0%}) | {c.platforms} | "
                         f"{c.median_corr_nearest_member:.2f} | {c.median_corr_nearest_reference:.2f} | "
                         f"{'yes' if c.candidate_new_type else 'no'} |")
            L.append("")
    return "\n".join(L)


def save(out_dir: Path, **frames):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    for name, obj in frames.items():
        if isinstance(obj, pd.DataFrame):
            obj.to_csv(out_dir / f"{name}.csv{'.gz' if name.endswith('predictions') else ''}", index=False)
        elif obj is not None:
            (out_dir / f"{name}.json").write_text(json.dumps(obj, indent=2))
