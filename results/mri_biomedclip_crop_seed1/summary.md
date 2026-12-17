# MRI rare-type flag benchmark

5 patient-grouped folds; scores averaged per patient. Patient-level AUROC (mean ± sd), and share of unknown patients caught at 5% false alarms on known test patients.

| Experiment | Unknown patients | Known acc | AUROC msp | AUROC energy | AUROC mahalanobis | AUROC knn | Best caught @5% FA |
|---|---|---|---|---|---|---|---|
| hide_glioma/all | 78 | 0.950 | 0.660 ± 0.064 | 0.586 ± 0.069 | 0.959 ± 0.009 | 0.765 ± 0.027 | 81% (mahalanobis) |
| hide_glioma/site_matched | 22 | 0.950 | 0.597 ± 0.074 | 0.585 ± 0.076 | 0.952 ± 0.015 | 0.651 ± 0.044 | 75% (mahalanobis) |
| hide_meningioma/all | 82 | 1.000 | 0.782 ± 0.039 | 0.831 ± 0.024 | 0.638 ± 0.031 | 0.846 ± 0.030 | 53% (energy) |
| hide_meningioma/site_matched | 82 | 1.000 | 0.754 ± 0.032 | 0.818 ± 0.037 | 0.810 ± 0.033 | 0.775 ± 0.078 | 57% (energy) |
| hide_pituitary/all | 62 | 0.981 | 0.843 ± 0.054 | 0.843 ± 0.064 | 0.890 ± 0.029 | 0.410 ± 0.024 | 52% (mahalanobis) |
| hide_pituitary/site_matched | 62 | 0.974 | 0.595 ± 0.123 | 0.575 ± 0.160 | 0.874 ± 0.059 | 0.358 ± 0.070 | 46% (mahalanobis) |
| control_site | 56 | 0.936 | 0.636 ± 0.123 | 0.545 ± 0.185 | 0.746 ± 0.059 | 0.704 ± 0.181 | 48% (mahalanobis) |
| control_random_glioma | 11 | 0.874 | 0.445 ± 0.222 | 0.333 ± 0.107 | 0.536 ± 0.233 | 0.327 ± 0.197 | 33% (mahalanobis) |
| control_random_meningioma | 41 | 0.949 | 0.569 ± 0.124 | 0.572 ± 0.111 | 0.460 ± 0.088 | 0.428 ± 0.067 | 20% (energy) |
| control_random_pituitary | 31 | 0.930 | 0.511 ± 0.165 | 0.530 ± 0.170 | 0.442 ± 0.112 | 0.414 ± 0.138 | 26% (energy) |
