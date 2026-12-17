# Rare-tumor flag benchmark

Model `logreg`, 10,000 probes, 3 repeat(s), PCA 64 for embedding scores.

**AUROC**: 0.5 = no better than chance at telling the hidden tumor type from known types; 1.0 = perfect.
**Caught @5% FA**: share of hidden-type tumors flagged when 5% of known tumors are also (wrongly) flagged.
**Usually called**: the known class the model most often assigned to the hidden tumors, with its median confidence.

| Held out | n | Known-class bal. acc | AUROC msp | AUROC energy | AUROC mahalanobis | AUROC knn | Best caught @5% FA | Usually called (median conf.) |
|---|---|---|---|---|---|---|---|---|
| ATRT, TYR<br><sub>atypical teratoid/rhabdoid tumor, subclass TYR</sub> | 37 | 0.981 | 0.798 ± 0.013 | 0.899 ± 0.007 | 0.980 ± 0.001 | 0.911 ± 0.002 | 97% (mahalanobis) | ATRT, SHH (0.86) |

Caveats: one cohort (GSE90496) with no external validation; the probe pool was pre-selected by variance over all samples (see preprocess.py); subclasses of a family still in training (e.g. other ATRT subtypes) make a hidden subclass a *near* unknown, which is expected to be harder.
