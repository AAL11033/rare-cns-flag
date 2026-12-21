"""Negative control: hide a random half of a COMMON class (the other half stays in training).
The hidden samples are not a new tumor type, so a sound pipeline should give AUROC near 0.5."""
import sys, numpy as np, pandas as pd
from dataclasses import dataclass
from rareflag.preprocess import load_dataset
from rareflag.benchmark import BenchConfig, run_one

X, meta, _ = load_dataset("data/processed/pool.npz", "data/processed/samples.csv")

@dataclass(frozen=True)
class RandomHalf:
    name: str
    seed: int
    kind: str = "class"
    def mask(self, m):
        idx = np.flatnonzero(m["label"].to_numpy() == self.name)
        pick = np.random.default_rng(self.seed).choice(idx, len(idx) // 2, replace=False)
        out = np.zeros(len(m), bool); out[pick] = True
        return out

rows = []
for cls in ["MB, G4", "GBM, RTK II", "MNG", "LGG, PA PF", "EPN, PF A", "MB, SHH INF"]:
    for r in range(2):
        rr, *_ = run_one(X, meta, RandomHalf(cls, r), BenchConfig(repeats=1), r)
        rows += rr
df = pd.DataFrame(rows)
print(df.groupby(["holdout", "method"])["auroc"].mean().unstack().round(3).to_string())
