# MRI rare-type flag benchmark

5 patient-grouped folds; scores averaged per patient. Patient-level AUROC (mean ± sd), and share of unknown patients caught at 5% false alarms on known test patients.

| Experiment | Unknown patients | Known acc | AUROC msp | AUROC energy | AUROC mahalanobis | AUROC knn | Best caught @5% FA |
|---|---|---|---|---|---|---|---|
| hide_adult_glioma | 95 | 0.815 | 0.702 ± 0.073 | 0.728 ± 0.060 | 0.539 ± 0.032 | 0.492 ± 0.031 | 20% (energy) |
| hide_metastasis | 92 | 0.700 | 0.625 ± 0.031 | 0.624 ± 0.030 | 0.741 ± 0.014 | 0.625 ± 0.047 | 18% (mahalanobis) |
| hide_other_neoplasm | 51 | 0.803 | 0.639 ± 0.022 | 0.647 ± 0.026 | 0.588 ± 0.011 | 0.565 ± 0.019 | 11% (energy) |
| hide_pediatric_hgg | 257 | 0.629 | 0.608 ± 0.045 | 0.613 ± 0.040 | 0.705 ± 0.042 | 0.312 ± 0.046 | 14% (msp) |
| hide_adult_glioma@BraTS-Africa | 95 | nan | – | – | 0.489 ± 0.028 | 0.427 ± 0.141 | 12% (mahalanobis) |
| hide_other_neoplasm@BraTS-Africa | 51 | nan | – | – | 0.561 ± 0.071 | 0.540 ± 0.066 | 12% (knn) |
| site_pediatric_hgg:BraTS-PEDs:Children's National Hospital (CNH) | 36 | 0.674 | 0.472 ± 0.035 | 0.487 ± 0.049 | 0.393 ± 0.060 | 0.419 ± 0.082 | 3% (msp) |
| site_pediatric_hgg:BraTS-PEDs:DFCI-BCH-BWH-PEDs-HGG | 61 | 0.659 | 0.681 ± 0.045 | 0.674 ± 0.047 | 0.703 ± 0.038 | 0.731 ± 0.054 | 29% (knn) |
| site_pediatric_hgg:BraTS-PEDs:DIPGr | 80 | 0.653 | 0.426 ± 0.028 | 0.443 ± 0.034 | 0.341 ± 0.055 | 0.179 ± 0.055 | 5% (energy) |
| site_pediatric_hgg:BraTS-PEDs:The Children's Hospital of Philadelphia | 75 | 0.659 | 0.602 ± 0.038 | 0.589 ± 0.046 | 0.615 ± 0.064 | 0.667 ± 0.056 | 10% (knn) |
| control_random_adult_glioma | 47 | 0.634 | 0.469 ± 0.096 | 0.498 ± 0.127 | 0.445 ± 0.111 | 0.439 ± 0.097 | 11% (knn) |
| control_random_metastasis | 46 | 0.660 | 0.539 ± 0.064 | 0.591 ± 0.039 | 0.556 ± 0.066 | 0.440 ± 0.132 | 10% (energy) |
| control_random_other_neoplasm | 25 | 0.659 | 0.432 ± 0.171 | 0.425 ± 0.117 | 0.565 ± 0.079 | 0.502 ± 0.094 | 26% (mahalanobis) |
| control_random_pediatric_hgg | 128 | 0.635 | 0.477 ± 0.041 | 0.467 ± 0.041 | 0.537 ± 0.070 | 0.501 ± 0.055 | 9% (mahalanobis) |
