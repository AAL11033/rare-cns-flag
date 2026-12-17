# MRI rare-type flag benchmark

5 patient-grouped folds; scores averaged per patient. Patient-level AUROC (mean ± sd), and share of unknown patients caught at 5% false alarms on known test patients.

| Experiment | Unknown patients | Known acc | AUROC mahalanobis | AUROC knn | Best caught @5% FA |
|---|---|---|---|---|---|
| site_pediatric_hgg:BraTS-PEDs:Children's National Hospital (CNH) | 36 | nan | 0.308 ± 0.059 | 0.460 ± 0.031 | 6% (knn) |
| site_pediatric_hgg:BraTS-PEDs:DFCI-BCH-BWH-PEDs-HGG | 61 | nan | 0.793 ± 0.065 | 0.455 ± 0.069 | 34% (mahalanobis) |
| site_pediatric_hgg:BraTS-PEDs:DIPGr | 80 | nan | 0.270 ± 0.025 | 0.260 ± 0.033 | 1% (knn) |
| site_pediatric_hgg:BraTS-PEDs:The Children's Hospital of Philadelphia | 75 | nan | 0.699 ± 0.045 | 0.512 ± 0.046 | 7% (knn) |
| control_random_pediatric_hgg | 128 | nan | 0.527 ± 0.105 | 0.426 ± 0.081 | 12% (mahalanobis) |
