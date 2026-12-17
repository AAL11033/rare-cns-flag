# MRI rare-type flag benchmark

5 patient-grouped folds; scores averaged per patient. Patient-level AUROC (mean ± sd), and share of unknown patients caught at 5% false alarms on known test patients.

| Experiment | Unknown patients | Known acc | AUROC msp | AUROC energy | AUROC mahalanobis | AUROC knn | Best caught @5% FA |
|---|---|---|---|---|---|---|---|
| hide_adult_glioma | 95 | 0.824 | 0.652 ± 0.035 | 0.690 ± 0.022 | 0.498 ± 0.028 | 0.635 ± 0.026 | 15% (msp) |
| hide_metastasis | 92 | 0.713 | 0.464 ± 0.053 | 0.486 ± 0.035 | 0.708 ± 0.046 | 0.717 ± 0.068 | 22% (mahalanobis) |
| hide_other_neoplasm | 51 | 0.800 | 0.492 ± 0.028 | 0.496 ± 0.007 | 0.686 ± 0.045 | 0.482 ± 0.041 | 17% (mahalanobis) |
| hide_pediatric_hgg | 257 | 0.692 | 0.585 ± 0.034 | 0.625 ± 0.043 | 0.622 ± 0.049 | 0.633 ± 0.043 | 11% (msp) |
| hide_adult_glioma@BraTS-Africa | 95 | nan | – | – | 0.368 ± 0.069 | 0.325 ± 0.085 | 5% (mahalanobis) |
| hide_other_neoplasm@BraTS-Africa | 51 | nan | – | – | 0.724 ± 0.020 | 0.603 ± 0.032 | 29% (mahalanobis) |
| site_pediatric_hgg:BraTS-PEDs:Children's National Hospital (CNH) | 36 | 0.674 | 0.391 ± 0.044 | 0.435 ± 0.037 | 0.337 ± 0.052 | 0.412 ± 0.024 | 1% (energy) |
| site_pediatric_hgg:BraTS-PEDs:DFCI-BCH-BWH-PEDs-HGG | 61 | 0.705 | 0.730 ± 0.053 | 0.746 ± 0.031 | 0.640 ± 0.032 | 0.676 ± 0.028 | 26% (energy) |
| site_pediatric_hgg:BraTS-PEDs:DIPGr | 80 | 0.670 | 0.515 ± 0.024 | 0.521 ± 0.050 | 0.396 ± 0.022 | 0.309 ± 0.043 | 2% (msp) |
| site_pediatric_hgg:BraTS-PEDs:The Children's Hospital of Philadelphia | 75 | 0.688 | 0.526 ± 0.053 | 0.476 ± 0.052 | 0.666 ± 0.029 | 0.650 ± 0.045 | 15% (mahalanobis) |
| control_random_adult_glioma | 47 | 0.658 | 0.418 ± 0.051 | 0.478 ± 0.059 | 0.509 ± 0.110 | 0.427 ± 0.108 | 18% (mahalanobis) |
| control_random_metastasis | 46 | 0.684 | 0.498 ± 0.059 | 0.556 ± 0.062 | 0.390 ± 0.066 | 0.544 ± 0.073 | 19% (energy) |
| control_random_other_neoplasm | 25 | 0.694 | 0.429 ± 0.121 | 0.408 ± 0.099 | 0.498 ± 0.055 | 0.575 ± 0.095 | 30% (mahalanobis) |
| control_random_pediatric_hgg | 128 | 0.700 | 0.493 ± 0.014 | 0.500 ± 0.056 | 0.472 ± 0.058 | 0.438 ± 0.038 | 8% (knn) |
