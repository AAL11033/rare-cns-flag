# MRI rare-type flag benchmark

5 patient-grouped folds; scores averaged per patient. Patient-level AUROC (mean ± sd), and share of unknown patients caught at 5% false alarms on known test patients.

| Experiment | Unknown patients | Known acc | AUROC msp | AUROC energy | AUROC mahalanobis | AUROC knn | Best caught @5% FA |
|---|---|---|---|---|---|---|---|
| hide_glioma/all | 78 | 0.973 | 0.603 ± 0.049 | 0.511 ± 0.057 | 0.827 ± 0.045 | 0.771 ± 0.050 | 36% (mahalanobis) |
| hide_glioma/site_matched | 22 | 0.973 | 0.432 ± 0.024 | 0.397 ± 0.036 | 0.615 ± 0.056 | 0.716 ± 0.052 | 15% (knn) |
| hide_meningioma/all | 82 | 0.994 | 0.805 ± 0.023 | 0.834 ± 0.023 | 0.698 ± 0.029 | 0.744 ± 0.074 | 41% (energy) |
| hide_meningioma/site_matched | 82 | 1.000 | 0.742 ± 0.051 | 0.759 ± 0.056 | 0.824 ± 0.039 | 0.763 ± 0.099 | 58% (mahalanobis) |
| hide_pituitary/all | 62 | 0.931 | 0.559 ± 0.042 | 0.549 ± 0.047 | 0.523 ± 0.048 | 0.766 ± 0.079 | 21% (knn) |
| hide_pituitary/site_matched | 62 | 0.721 | 0.329 ± 0.114 | 0.236 ± 0.082 | 0.603 ± 0.095 | 0.632 ± 0.076 | 8% (knn) |
| control_site | 56 | 0.764 | 0.557 ± 0.286 | 0.509 ± 0.261 | 0.927 ± 0.086 | 0.625 ± 0.141 | 78% (mahalanobis) |
| control_random_glioma | 11 | 0.695 | 0.276 ± 0.217 | 0.421 ± 0.126 | 0.400 ± 0.092 | 0.452 ± 0.091 | 31% (mahalanobis) |
| control_random_meningioma | 41 | 0.831 | 0.493 ± 0.048 | 0.523 ± 0.109 | 0.421 ± 0.130 | 0.530 ± 0.133 | 14% (energy) |
| control_random_pituitary | 31 | 0.799 | 0.571 ± 0.183 | 0.578 ± 0.206 | 0.524 ± 0.071 | 0.474 ± 0.101 | 21% (msp) |
