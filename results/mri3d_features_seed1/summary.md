# MRI rare-type flag benchmark

5 patient-grouped folds; scores averaged per patient. Patient-level AUROC (mean ± sd), and share of unknown patients caught at 5% false alarms on known test patients.

| Experiment | Unknown patients | Known acc | AUROC msp | AUROC energy | AUROC mahalanobis | AUROC knn | Best caught @5% FA |
|---|---|---|---|---|---|---|---|
| hide_adult_glioma | 95 | 0.814 | 0.650 ± 0.032 | 0.692 ± 0.031 | 0.499 ± 0.041 | 0.636 ± 0.034 | 16% (msp) |
| hide_metastasis | 92 | 0.654 | 0.457 ± 0.031 | 0.474 ± 0.039 | 0.714 ± 0.047 | 0.729 ± 0.060 | 22% (mahalanobis) |
| hide_other_neoplasm | 51 | 0.807 | 0.481 ± 0.039 | 0.490 ± 0.035 | 0.685 ± 0.020 | 0.487 ± 0.026 | 19% (mahalanobis) |
| hide_pediatric_hgg | 257 | 0.710 | 0.584 ± 0.050 | 0.631 ± 0.039 | 0.623 ± 0.044 | 0.634 ± 0.038 | 8% (msp) |
| hide_adult_glioma@BraTS-Africa | 95 | nan | – | – | 0.355 ± 0.066 | 0.364 ± 0.066 | 6% (mahalanobis) |
| hide_other_neoplasm@BraTS-Africa | 51 | nan | – | – | 0.729 ± 0.025 | 0.596 ± 0.053 | 29% (mahalanobis) |
| site_pediatric_hgg:BraTS-PEDs:Children's National Hospital (CNH) | 36 | 0.698 | 0.409 ± 0.063 | 0.467 ± 0.049 | 0.337 ± 0.058 | 0.409 ± 0.025 | 2% (mahalanobis) |
| site_pediatric_hgg:BraTS-PEDs:DFCI-BCH-BWH-PEDs-HGG | 61 | 0.686 | 0.747 ± 0.045 | 0.734 ± 0.036 | 0.639 ± 0.044 | 0.668 ± 0.045 | 24% (energy) |
| site_pediatric_hgg:BraTS-PEDs:DIPGr | 80 | 0.661 | 0.532 ± 0.071 | 0.532 ± 0.048 | 0.402 ± 0.047 | 0.302 ± 0.048 | 5% (msp) |
| site_pediatric_hgg:BraTS-PEDs:The Children's Hospital of Philadelphia | 75 | 0.694 | 0.519 ± 0.021 | 0.464 ± 0.030 | 0.664 ± 0.072 | 0.651 ± 0.051 | 20% (mahalanobis) |
| control_random_adult_glioma | 47 | 0.693 | 0.420 ± 0.073 | 0.404 ± 0.073 | 0.567 ± 0.101 | 0.456 ± 0.030 | 15% (mahalanobis) |
| control_random_metastasis | 46 | 0.711 | 0.615 ± 0.062 | 0.603 ± 0.082 | 0.446 ± 0.112 | 0.465 ± 0.109 | 23% (energy) |
| control_random_other_neoplasm | 25 | 0.656 | 0.623 ± 0.142 | 0.661 ± 0.039 | 0.347 ± 0.067 | 0.391 ± 0.190 | 30% (energy) |
| control_random_pediatric_hgg | 128 | 0.697 | 0.550 ± 0.067 | 0.545 ± 0.053 | 0.519 ± 0.072 | 0.534 ± 0.086 | 12% (energy) |
