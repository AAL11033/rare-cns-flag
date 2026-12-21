"""How much do near-duplicate tumors matter in the external validation (GSE109379)?

    python scripts/validation_checks.py     # needs the two probe pools and results/validation_baselines

The open-world test drops external tumors that correlate at r >= 0.98 with a reference tumor; the
external validation does not. This counts such tumors in GSE109379 and recomputes its false alarms
without them, from the saved scores. A tumor close to a reference tumor also has a low distance score,
so dropping such tumors from the external side alone must raise the rate; the like-for-like figure
drops them from the held-out reference tumors that set the threshold as well. The cut-off is generous here: both series come from one group,
so it also marks tumors that are merely similar (see the count within the reference itself).
"""
import numpy as np
import pandas as pd

from rareflag.opentest import near_duplicates
from rareflag.preprocess import load_dataset

CUT = 0.98
Xr, mr, pr = load_dataset("data/processed/pool_shared.npz", "data/processed/samples.csv")
Xv, mv, pv = load_dataset("data/processed/val_pool.npz", "data/processed/val_samples.csv")
assert list(pr) == list(pv)
close = set(mv.sample_id[near_duplicates(Xr, Xv) >= CUT])
Z = Xr - Xr.mean(1, keepdims=True)
Z /= np.linalg.norm(Z, axis=1, keepdims=True)
C = Z @ Z.T
np.fill_diagonal(C, -1)
close_ref = set(mr.sample_id[C.max(1) >= CUT])
print(f"r >= {CUT} with a reference sample: {len(close)} of {len(mv)} external tumors; "
      f"{len(close_ref)} of {len(mr)} reference samples (against another reference sample)")

s = pd.read_csv("results/validation_baselines/scores.csv.gz")
s = s[(s.kind == "class") & s.method.isin(["msp", "mahalanobis", "combo_msp_maha"])]
rows = []
for (h, r, m), g in s.groupby(["holdout", "repeat", "method"], sort=False):
    ref = g[g.group == "ref_known"]
    thr = np.quantile(ref.score, 0.95)
    thr_like = np.quantile(ref.score[~ref.sample_id.isin(close_ref)], 0.95)
    k = g[g.group == "val_known"]
    far = k.score[~k.sample_id.isin(close)]
    rows.append((m, (k.score > thr).mean(), (far > thr).mean(), (far > thr_like).mean()))
print("False alarms on known external tumors, reference threshold (mean over hidden classes and repeats):")
for m, d in pd.DataFrame(rows, columns=["method", "all", "without", "like"]).groupby("method", sort=False):
    print(f"  {m:15s} all {d['all'].mean():.1%}, without the close tumors {d['without'].mean():.1%}, "
          f"like for like {d['like'].mean():.1%}")
