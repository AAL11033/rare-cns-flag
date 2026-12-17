# MRI rare-type flag benchmark

5 patient-grouped folds; scores averaged per patient. Patient-level AUROC (mean ± sd), and share of unknown patients caught at 5% false alarms on known test patients.

| Experiment | Unknown patients | Known acc | AUROC mahalanobis | AUROC knn | Best caught @5% FA |
|---|---|---|---|---|---|
| site_pediatric_hgg:BraTS-PEDs:Children's National Hospital (CNH) | 36 | nan | 0.305 ± 0.036 | 0.459 ± 0.036 | 6% (knn) |
| site_pediatric_hgg:BraTS-PEDs:DFCI-BCH-BWH-PEDs-HGG | 61 | nan | 0.788 ± 0.049 | 0.444 ± 0.050 | 30% (mahalanobis) |
| site_pediatric_hgg:BraTS-PEDs:DIPGr | 80 | nan | 0.270 ± 0.039 | 0.257 ± 0.041 | 2% (knn) |
| site_pediatric_hgg:BraTS-PEDs:The Children's Hospital of Philadelphia | 75 | nan | 0.697 ± 0.043 | 0.519 ± 0.036 | 9% (knn) |
| control_random_pediatric_hgg | 128 | nan | 0.445 ± 0.049 | 0.446 ± 0.087 | 6% (knn) |
