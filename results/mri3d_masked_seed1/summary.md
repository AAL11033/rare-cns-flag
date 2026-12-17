# MRI rare-type flag benchmark

5 patient-grouped folds; scores averaged per patient. Patient-level AUROC (mean ± sd), and share of unknown patients caught at 5% false alarms on known test patients.

| Experiment | Unknown patients | Known acc | AUROC msp | AUROC energy | AUROC mahalanobis | AUROC knn | Best caught @5% FA |
|---|---|---|---|---|---|---|---|
| hide_adult_glioma | 95 | 0.795 | 0.689 ± 0.023 | 0.720 ± 0.014 | 0.531 ± 0.022 | 0.495 ± 0.075 | 22% (energy) |
| hide_metastasis | 92 | 0.667 | 0.618 ± 0.047 | 0.614 ± 0.058 | 0.739 ± 0.024 | 0.624 ± 0.039 | 19% (mahalanobis) |
| hide_other_neoplasm | 51 | 0.803 | 0.645 ± 0.043 | 0.647 ± 0.041 | 0.583 ± 0.042 | 0.568 ± 0.025 | 13% (msp) |
| hide_pediatric_hgg | 257 | 0.634 | 0.602 ± 0.058 | 0.603 ± 0.071 | 0.695 ± 0.013 | 0.295 ± 0.031 | 12% (mahalanobis) |
| hide_adult_glioma@BraTS-Africa | 95 | nan | – | – | 0.476 ± 0.058 | 0.468 ± 0.108 | 11% (mahalanobis) |
| hide_other_neoplasm@BraTS-Africa | 51 | nan | – | – | 0.574 ± 0.033 | 0.550 ± 0.050 | 11% (knn) |
| site_pediatric_hgg:BraTS-PEDs:Children's National Hospital (CNH) | 36 | 0.662 | 0.462 ± 0.038 | 0.482 ± 0.046 | 0.386 ± 0.051 | 0.410 ± 0.022 | 4% (msp) |
| site_pediatric_hgg:BraTS-PEDs:DFCI-BCH-BWH-PEDs-HGG | 61 | 0.653 | 0.669 ± 0.058 | 0.659 ± 0.057 | 0.706 ± 0.019 | 0.729 ± 0.037 | 23% (knn) |
| site_pediatric_hgg:BraTS-PEDs:DIPGr | 80 | 0.692 | 0.410 ± 0.048 | 0.443 ± 0.036 | 0.361 ± 0.032 | 0.183 ± 0.046 | 6% (energy) |
| site_pediatric_hgg:BraTS-PEDs:The Children's Hospital of Philadelphia | 75 | 0.674 | 0.607 ± 0.059 | 0.603 ± 0.070 | 0.608 ± 0.065 | 0.664 ± 0.039 | 18% (energy) |
| control_random_adult_glioma | 47 | 0.660 | 0.477 ± 0.085 | 0.442 ± 0.108 | 0.495 ± 0.055 | 0.553 ± 0.103 | 15% (msp) |
| control_random_metastasis | 46 | 0.633 | 0.656 ± 0.062 | 0.637 ± 0.051 | 0.540 ± 0.101 | 0.507 ± 0.062 | 31% (msp) |
| control_random_other_neoplasm | 25 | 0.615 | 0.587 ± 0.148 | 0.549 ± 0.151 | 0.472 ± 0.169 | 0.420 ± 0.093 | 30% (msp) |
| control_random_pediatric_hgg | 128 | 0.658 | 0.537 ± 0.059 | 0.562 ± 0.053 | 0.490 ± 0.047 | 0.536 ± 0.068 | 17% (energy) |
