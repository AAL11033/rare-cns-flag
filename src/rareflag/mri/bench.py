"""Leave-one-tumor-type-out benchmark on MRI slice embeddings, with patient-grouped splits.

Experiments (each run with 5 patient-grouped, class-stratified folds):
  hide_<type>/all            hide one tumor type, use every patient
  hide_<type>/site_matched   same, but only patients with numeric IDs. Most gliomas
                             have "MR..." IDs and visibly different intensities
                             (probably the second hospital), so this subset removes
                             the easiest shortcut: "different scanner = unknown"
  control_site               train on numeric-ID patients; "unknown" = MR-ID gliomas,
                             compared with held-out numeric-ID gliomas only.
                             Measures how easily the embedding detects the site alone
  control_random_<type>      hide a random half of one type's patients (other half
                             stays in training), compared with held-out patients of the
                             same type only: not a new type, should be near chance

Controls compare against known test patients of the same type, because the scores
differ by type (gliomas are less confidently classified than pituitary tumors), and a
mixed comparison would measure that difference instead of novelty.

Scores: msp / energy from a logistic regression on standardised embeddings;
mahalanobis / knn in a PCA space of the training embeddings (see rareflag.ood).
Metrics at slice level and at patient level (mean of a patient's slice scores).
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from ..models import LogRegModel
from sklearn.metrics import balanced_accuracy_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler

from .. import ood


@dataclass
class MRIConfig:
    pca_components: int = 32
    C: float = 0.1
    knn_k: int = 10
    n_folds: int = 5
    seed: int = 0
    false_alarm: float = 0.05


def load(index_csv: str | Path, emb_npz: str | Path):
    idx = pd.read_csv(index_csv, dtype={"pid": str})
    with np.load(emb_npz) as z:
        E, ids = z["emb"], z["slice_id"]
    pos = {s: i for i, s in enumerate(ids)}
    idx = idx[idx["slice_id"].isin(pos)].reset_index(drop=True)
    E = E[[pos[s] for s in idx["slice_id"]]].astype(np.float64)
    idx["patient"] = idx["pid"].str.replace(r"B$", "", regex=True)  # MR048294B = second exam of MR048294
    idx["site_proxy"] = np.where(idx["pid"].str.isdigit(), "numeric_ids", "MR_ids")
    return E, idx


def _patient_mean(values: np.ndarray, patients: np.ndarray) -> pd.Series:
    return pd.Series(values).groupby(patients).mean()


def run_experiment(E, meta, include: np.ndarray, hidden: np.ndarray, name: str, cfg: MRIConfig,
                   ref_label: str | None = None):
    """include: rows used at all; hidden: rows treated as the unknown type (subset of include).
    ref_label: if set, the unknowns are compared only with known test patients of this type."""
    labels, patients = meta["label"].to_numpy(), meta["patient"].to_numpy()
    known_idx = np.flatnonzero(include & ~hidden)
    hidden_idx = np.flatnonzero(include & hidden)
    sgkf = StratifiedGroupKFold(n_splits=cfg.n_folds, shuffle=True, random_state=cfg.seed)
    rows = []
    for fold, (a, b) in enumerate(sgkf.split(known_idx, labels[known_idx], patients[known_idx])):
        tr, te = known_idx[a], known_idx[b]
        scaler = StandardScaler().fit(E[tr])
        Xtr, Xte, Xun = scaler.transform(E[tr]), scaler.transform(E[te]), scaler.transform(E[hidden_idx])
        # with a single known type there is no classifier: only the distance scores apply
        clf = (LogRegModel(C=cfg.C, max_iter=5000, seed=cfg.seed).fit(Xtr, labels[tr]).clf
               if len(np.unique(labels[tr])) > 1 else None)
        pca = PCA(n_components=min(cfg.pca_components, len(tr) - 1, Xtr.shape[1]), random_state=cfg.seed).fit(Xtr)
        Ztr = pca.transform(Xtr)
        maha = ood.Mahalanobis().fit(Ztr, labels[tr])
        knn = ood.KNNDistance(cfg.knn_k).fit(Ztr)

        def scores(X):
            Z = pca.transform(X)
            dist = {"mahalanobis": maha.score(Z), "knn": knn.score(Z)}
            if clf is None:
                return dist, None
            L = clf.decision_function(X)
            if L.ndim == 1:  # binary: turn the single margin into two logits
                L = np.c_[-L / 2, L / 2]
            return {"msp": ood.score_msp(L), "energy": ood.score_energy(L), **dist}, L

        s_te, L_te = scores(Xte)
        s_un, _ = scores(Xun)
        # known-class accuracy at patient level (mean logits per patient)
        if clf is None:
            pat_acc = np.nan
        else:
            pl = pd.DataFrame(L_te).groupby(patients[te]).mean()
            truth = pd.Series(labels[te]).groupby(patients[te]).first().loc[pl.index]
            pat_acc = balanced_accuracy_score(truth, clf.classes_[pl.to_numpy().argmax(1)])
        ref = np.ones(len(te), bool) if ref_label is None else labels[te] == ref_label
        for m in s_te:
            pk = _patient_mean(s_te[m][ref], patients[te][ref])
            pu = _patient_mean(s_un[m], patients[hidden_idx])
            rows.append({
                "experiment": name, "fold": fold, "method": m,
                "n_known_test_patients": len(pk), "n_unknown_patients": len(pu),
                "known_patient_bal_acc": pat_acc,
                "slice_auroc": ood.auroc(s_te[m][ref], s_un[m]),
                "patient_auroc": ood.auroc(pk.to_numpy(), pu.to_numpy()),
                "patient_caught_at_fa": ood.detection_at_false_alarm(pk.to_numpy(), pu.to_numpy(), cfg.false_alarm),
            })
    return rows


def experiments(meta: pd.DataFrame, seed: int = 0):
    """Yield (name, include_mask, hidden_mask, ref_label)."""
    everyone = np.ones(len(meta), bool)
    matched = (meta["site_proxy"] == "numeric_ids").to_numpy()
    for t in sorted(meta["label"].unique()):
        hidden = (meta["label"] == t).to_numpy()
        yield f"hide_{t}/all", everyone, hidden, None
        yield f"hide_{t}/site_matched", matched, hidden, None
    mr_glioma = ((meta["site_proxy"] == "MR_ids") & (meta["label"] == "glioma")).to_numpy()
    yield "control_site", matched | mr_glioma, mr_glioma, "glioma"
    rng = np.random.default_rng(seed)
    for t in sorted(meta["label"].unique()):
        pats = meta.loc[matched & (meta["label"] == t).to_numpy(), "patient"].unique()
        half = set(rng.choice(pats, len(pats) // 2, replace=False))
        yield f"control_random_{t}", matched, (matched & meta["patient"].isin(half).to_numpy()), t


def experiments_by_site(meta: pd.DataFrame, seed: int = 0, min_patients: int = 10):
    """Experiments for multi-collection 3D data. meta needs label, patient and site columns.

    hide_<type>             hide one tumor type, all sites
    hide_<type>@<site>      same, using only one site's patients, where that site has at least two
                            types with enough patients: the hospital cannot give the answer away
    site_<type>:<site>      control: within one type, hide one site's patients; compared with
                            held-out patients of the same type from the other sites. This is how
                            easily the embedding spots a new hospital without a new tumor type.
                            Compare it with the hide_<type> numbers: a hidden type should score
                            clearly higher than a hidden site.
    control_random_<type>   hide a random half of one type's patients: should be near chance
    """
    everyone = np.ones(len(meta), bool)
    labels = sorted(meta["label"].unique())
    for t in labels if len(labels) > 1 else []:  # hiding the only type would leave nothing known
        yield f"hide_{t}", everyone, (meta["label"] == t).to_numpy(), None
    for site, sub in meta.groupby("site"):
        per_type = sub.groupby("label")["patient"].nunique()
        ok = per_type[per_type >= min_patients].index
        if len(ok) < 2:
            continue
        inc = ((meta["site"] == site) & meta["label"].isin(ok)).to_numpy()
        for t in ok:
            yield f"hide_{t}@{site}", inc, inc & (meta["label"] == t).to_numpy(), None
    for t in labels:
        sub = meta[meta["label"] == t]
        counts = sub.groupby("site")["patient"].nunique()
        if (counts >= min_patients).sum() < 2:
            continue
        for site in counts[counts >= min_patients].index:
            hid = ((meta["label"] == t) & (meta["site"] == site)).to_numpy()
            yield f"site_{t}:{site}", everyone, hid, t
    rng = np.random.default_rng(seed)
    for t in labels:
        pats = meta.loc[meta["label"] == t, "patient"].unique()
        half = set(rng.choice(pats, len(pats) // 2, replace=False))
        yield f"control_random_{t}", everyone, meta["patient"].isin(half).to_numpy(), t


def run_all(E, meta, cfg: MRIConfig, out_dir: str | Path, log=print, experiments_fn=None) -> pd.DataFrame:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "config.json").write_text(json.dumps(asdict(cfg), indent=2))
    rows = []
    for name, inc, hid, ref in (experiments_fn or experiments)(meta, cfg.seed):
        r = run_experiment(E, meta, inc, hid, name, cfg, ref_label=ref)
        rows += r
        best = max(r, key=lambda d: d["patient_auroc"])
        log(f"  {name}: unknown patients={r[0]['n_unknown_patients']}, known acc={np.mean([x['known_patient_bal_acc'] for x in r]):.3f}, "
            f"best patient AUROC={np.mean([x['patient_auroc'] for x in r if x['method'] == best['method']]):.3f} ({best['method']})")
    per = pd.DataFrame(rows)
    per.to_csv(out_dir / "per_fold.csv", index=False)
    summ = per.groupby(["experiment", "method"], sort=False).agg(
        unknown_patients=("n_unknown_patients", "first"),
        known_patient_bal_acc=("known_patient_bal_acc", "mean"),
        slice_auroc=("slice_auroc", "mean"),
        patient_auroc=("patient_auroc", "mean"),
        patient_auroc_sd=("patient_auroc", "std"),
        patient_caught_at_fa=("patient_caught_at_fa", "mean"),
    ).reset_index()
    summ.to_csv(out_dir / "summary.csv", index=False)
    (out_dir / "summary.md").write_text(_markdown(summ, cfg), encoding="utf-8")
    return summ


def _markdown(summ: pd.DataFrame, cfg: MRIConfig) -> str:
    order = ["msp", "energy", "mahalanobis", "knn"]
    methods = sorted(dict.fromkeys(summ["method"]), key=lambda m: order.index(m) if m in order else 99)
    fa = int(round(cfg.false_alarm * 100))
    lines = ["# MRI rare-type flag benchmark", "",
             f"{cfg.n_folds} patient-grouped folds; scores averaged per patient. Patient-level AUROC (mean ± sd), "
             f"and share of unknown patients caught at {fa}% false alarms on known test patients.", "",
             "| Experiment | Unknown patients | Known acc | " + " | ".join(f"AUROC {m}" for m in methods)
             + f" | Best caught @{fa}% FA |", "|" + "---|" * (4 + len(methods))]
    for exp, g in summ.groupby("experiment", sort=False):
        g = g.set_index("method")
        best = g["patient_caught_at_fa"].idxmax()
        lines.append(f"| {exp} | {int(g.iloc[0]['unknown_patients'])} | {g.iloc[0]['known_patient_bal_acc']:.3f} | "
                     + " | ".join(f"{g.loc[m, 'patient_auroc']:.3f} ± {g.loc[m, 'patient_auroc_sd']:.3f}"
                                  if m in g.index else "–" for m in methods)
                     + f" | {g.loc[best, 'patient_caught_at_fa']:.0%} ({best}) |")
    return "\n".join(lines) + "\n"
