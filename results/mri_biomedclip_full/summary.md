# MRI rare-type flag benchmark

5 patient-grouped folds; scores averaged per patient. Patient-level AUROC (mean ± sd), and share of unknown patients caught at 5% false alarms on known test patients.

| Experiment | Unknown patients | Known acc | AUROC msp | AUROC energy | AUROC mahalanobis | AUROC knn | Best caught @5% FA |
|---|---|---|---|---|---|---|---|
| hide_glioma/all | 78 | 0.961 | 0.753 ± 0.052 | 0.643 ± 0.027 | 0.844 ± 0.038 | 0.875 ± 0.056 | 43% (knn) |
| hide_glioma/site_matched | 22 | 0.961 | 0.591 ± 0.058 | 0.504 ± 0.014 | 0.735 ± 0.041 | 0.812 ± 0.083 | 16% (knn) |
| hide_meningioma/all | 82 | 0.988 | 0.624 ± 0.034 | 0.665 ± 0.033 | 0.834 ± 0.026 | 0.788 ± 0.036 | 41% (mahalanobis) |
| hide_meningioma/site_matched | 82 | 0.935 | 0.635 ± 0.015 | 0.648 ± 0.034 | 0.899 ± 0.031 | 0.883 ± 0.034 | 54% (mahalanobis) |
| hide_pituitary/all | 62 | 0.944 | 0.832 ± 0.023 | 0.837 ± 0.030 | 0.761 ± 0.072 | 0.063 ± 0.023 | 25% (energy) |
| hide_pituitary/site_matched | 62 | 0.905 | 0.740 ± 0.113 | 0.715 ± 0.115 | 0.728 ± 0.106 | 0.064 ± 0.042 | 15% (mahalanobis) |
| control_site | 56 | 0.864 | 0.529 ± 0.335 | 0.659 ± 0.187 | 0.812 ± 0.068 | 0.792 ± 0.081 | 56% (knn) |
| control_random_glioma | 11 | 0.862 | 0.664 ± 0.232 | 0.706 ± 0.147 | 0.421 ± 0.146 | 0.582 ± 0.140 | 56% (energy) |
| control_random_meningioma | 41 | 0.818 | 0.509 ± 0.132 | 0.561 ± 0.151 | 0.460 ± 0.127 | 0.586 ± 0.137 | 27% (knn) |
| control_random_pituitary | 31 | 0.870 | 0.494 ± 0.081 | 0.473 ± 0.136 | 0.480 ± 0.062 | 0.474 ± 0.116 | 17% (knn) |
