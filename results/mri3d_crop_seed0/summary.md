# MRI rare-type flag benchmark

5 patient-grouped folds; scores averaged per patient. Patient-level AUROC (mean ± sd), and share of unknown patients caught at 5% false alarms on known test patients.

| Experiment | Unknown patients | Known acc | AUROC msp | AUROC energy | AUROC mahalanobis | AUROC knn | Best caught @5% FA |
|---|---|---|---|---|---|---|---|
| hide_adult_glioma | 95 | 0.901 | 0.720 ± 0.054 | 0.708 ± 0.056 | 0.564 ± 0.044 | 0.554 ± 0.039 | 20% (msp) |
| hide_metastasis | 92 | 0.736 | 0.737 ± 0.074 | 0.780 ± 0.048 | 0.760 ± 0.031 | 0.573 ± 0.030 | 21% (energy) |
| hide_other_neoplasm | 51 | 0.932 | 0.651 ± 0.037 | 0.613 ± 0.032 | 0.605 ± 0.039 | 0.623 ± 0.034 | 11% (msp) |
| hide_pediatric_hgg | 257 | 0.628 | 0.646 ± 0.073 | 0.674 ± 0.094 | 0.945 ± 0.015 | 0.381 ± 0.060 | 74% (mahalanobis) |
| hide_adult_glioma@BraTS-Africa | 95 | nan | – | – | 0.417 ± 0.104 | 0.408 ± 0.080 | 8% (mahalanobis) |
| hide_other_neoplasm@BraTS-Africa | 51 | nan | – | – | 0.589 ± 0.026 | 0.526 ± 0.068 | 12% (knn) |
| site_pediatric_hgg:BraTS-PEDs:Children's National Hospital (CNH) | 36 | 0.732 | 0.340 ± 0.053 | 0.338 ± 0.069 | 0.274 ± 0.048 | 0.271 ± 0.075 | 1% (mahalanobis) |
| site_pediatric_hgg:BraTS-PEDs:DFCI-BCH-BWH-PEDs-HGG | 61 | 0.745 | 0.689 ± 0.026 | 0.655 ± 0.028 | 0.786 ± 0.043 | 0.793 ± 0.046 | 35% (mahalanobis) |
| site_pediatric_hgg:BraTS-PEDs:DIPGr | 80 | 0.707 | 0.456 ± 0.058 | 0.499 ± 0.058 | 0.303 ± 0.040 | 0.192 ± 0.037 | 2% (msp) |
| site_pediatric_hgg:BraTS-PEDs:The Children's Hospital of Philadelphia | 75 | 0.760 | 0.769 ± 0.036 | 0.784 ± 0.046 | 0.735 ± 0.029 | 0.729 ± 0.032 | 35% (energy) |
| control_random_adult_glioma | 47 | 0.751 | 0.499 ± 0.096 | 0.426 ± 0.068 | 0.505 ± 0.099 | 0.474 ± 0.145 | 13% (msp) |
| control_random_metastasis | 46 | 0.771 | 0.534 ± 0.128 | 0.539 ± 0.113 | 0.525 ± 0.127 | 0.482 ± 0.106 | 24% (mahalanobis) |
| control_random_other_neoplasm | 25 | 0.737 | 0.409 ± 0.086 | 0.473 ± 0.175 | 0.667 ± 0.089 | 0.537 ± 0.175 | 24% (mahalanobis) |
| control_random_pediatric_hgg | 128 | 0.739 | 0.527 ± 0.061 | 0.519 ± 0.061 | 0.498 ± 0.059 | 0.503 ± 0.067 | 12% (msp) |
