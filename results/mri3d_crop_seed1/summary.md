# MRI rare-type flag benchmark

5 patient-grouped folds; scores averaged per patient. Patient-level AUROC (mean ± sd), and share of unknown patients caught at 5% false alarms on known test patients.

| Experiment | Unknown patients | Known acc | AUROC msp | AUROC energy | AUROC mahalanobis | AUROC knn | Best caught @5% FA |
|---|---|---|---|---|---|---|---|
| hide_adult_glioma | 95 | 0.912 | 0.720 ± 0.018 | 0.705 ± 0.027 | 0.561 ± 0.056 | 0.559 ± 0.096 | 19% (energy) |
| hide_metastasis | 92 | 0.703 | 0.710 ± 0.073 | 0.757 ± 0.081 | 0.750 ± 0.028 | 0.573 ± 0.065 | 23% (energy) |
| hide_other_neoplasm | 51 | 0.931 | 0.657 ± 0.026 | 0.619 ± 0.022 | 0.604 ± 0.030 | 0.628 ± 0.020 | 14% (msp) |
| hide_pediatric_hgg | 257 | 0.650 | 0.677 ± 0.039 | 0.705 ± 0.031 | 0.942 ± 0.013 | 0.374 ± 0.073 | 72% (mahalanobis) |
| hide_adult_glioma@BraTS-Africa | 95 | nan | – | – | 0.407 ± 0.086 | 0.385 ± 0.107 | 7% (knn) |
| hide_other_neoplasm@BraTS-Africa | 51 | nan | – | – | 0.559 ± 0.067 | 0.518 ± 0.058 | 7% (knn) |
| site_pediatric_hgg:BraTS-PEDs:Children's National Hospital (CNH) | 36 | 0.742 | 0.360 ± 0.063 | 0.343 ± 0.039 | 0.275 ± 0.036 | 0.269 ± 0.044 | 2% (mahalanobis) |
| site_pediatric_hgg:BraTS-PEDs:DFCI-BCH-BWH-PEDs-HGG | 61 | 0.746 | 0.684 ± 0.057 | 0.658 ± 0.064 | 0.782 ± 0.024 | 0.797 ± 0.010 | 31% (mahalanobis) |
| site_pediatric_hgg:BraTS-PEDs:DIPGr | 80 | 0.712 | 0.469 ± 0.050 | 0.475 ± 0.054 | 0.303 ± 0.055 | 0.194 ± 0.045 | 4% (msp) |
| site_pediatric_hgg:BraTS-PEDs:The Children's Hospital of Philadelphia | 75 | 0.747 | 0.772 ± 0.030 | 0.784 ± 0.019 | 0.734 ± 0.061 | 0.734 ± 0.061 | 37% (energy) |
| control_random_adult_glioma | 47 | 0.763 | 0.489 ± 0.103 | 0.463 ± 0.100 | 0.491 ± 0.039 | 0.577 ± 0.077 | 14% (energy) |
| control_random_metastasis | 46 | 0.719 | 0.550 ± 0.081 | 0.558 ± 0.095 | 0.538 ± 0.054 | 0.600 ± 0.060 | 20% (knn) |
| control_random_other_neoplasm | 25 | 0.724 | 0.540 ± 0.089 | 0.574 ± 0.133 | 0.459 ± 0.102 | 0.547 ± 0.129 | 22% (knn) |
| control_random_pediatric_hgg | 128 | 0.753 | 0.514 ± 0.030 | 0.519 ± 0.018 | 0.540 ± 0.085 | 0.547 ± 0.068 | 10% (knn) |
