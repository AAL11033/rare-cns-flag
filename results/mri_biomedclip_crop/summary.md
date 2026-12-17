# MRI rare-type flag benchmark

5 patient-grouped folds; scores averaged per patient. Patient-level AUROC (mean ± sd), and share of unknown patients caught at 5% false alarms on known test patients.

| Experiment | Unknown patients | Known acc | AUROC msp | AUROC energy | AUROC mahalanobis | AUROC knn | Best caught @5% FA |
|---|---|---|---|---|---|---|---|
| hide_glioma/all | 78 | 0.956 | 0.651 ± 0.054 | 0.585 ± 0.058 | 0.963 ± 0.011 | 0.768 ± 0.027 | 83% (mahalanobis) |
| hide_glioma/site_matched | 22 | 0.956 | 0.593 ± 0.051 | 0.586 ± 0.081 | 0.955 ± 0.013 | 0.652 ± 0.022 | 75% (mahalanobis) |
| hide_meningioma/all | 82 | 1.000 | 0.794 ± 0.049 | 0.840 ± 0.047 | 0.635 ± 0.040 | 0.848 ± 0.034 | 60% (energy) |
| hide_meningioma/site_matched | 82 | 1.000 | 0.755 ± 0.060 | 0.819 ± 0.062 | 0.798 ± 0.034 | 0.782 ± 0.065 | 56% (energy) |
| hide_pituitary/all | 62 | 0.988 | 0.830 ± 0.047 | 0.835 ± 0.037 | 0.883 ± 0.024 | 0.418 ± 0.043 | 51% (mahalanobis) |
| hide_pituitary/site_matched | 62 | 0.963 | 0.570 ± 0.081 | 0.582 ± 0.087 | 0.881 ± 0.077 | 0.363 ± 0.097 | 47% (mahalanobis) |
| control_site | 56 | 0.945 | 0.597 ± 0.136 | 0.544 ± 0.216 | 0.761 ± 0.116 | 0.713 ± 0.155 | 51% (mahalanobis) |
| control_random_glioma | 11 | 0.907 | 0.545 ± 0.229 | 0.473 ± 0.175 | 0.488 ± 0.182 | 0.464 ± 0.165 | 40% (msp) |
| control_random_meningioma | 41 | 0.923 | 0.508 ± 0.096 | 0.527 ± 0.068 | 0.509 ± 0.054 | 0.517 ± 0.078 | 17% (knn) |
| control_random_pituitary | 31 | 0.939 | 0.496 ± 0.116 | 0.511 ± 0.096 | 0.584 ± 0.125 | 0.495 ± 0.107 | 28% (mahalanobis) |
