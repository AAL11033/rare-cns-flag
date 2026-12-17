# MRI rare-type flag benchmark

5 patient-grouped folds; scores averaged per patient. Patient-level AUROC (mean ± sd), and share of unknown patients caught at 5% false alarms on known test patients.

| Experiment | Unknown patients | Known acc | AUROC msp | AUROC energy | AUROC mahalanobis | AUROC knn | Best caught @5% FA |
|---|---|---|---|---|---|---|---|
| hide_glioma/all | 78 | 0.980 | 0.593 ± 0.082 | 0.539 ± 0.073 | 0.752 ± 0.049 | 0.665 ± 0.027 | 19% (knn) |
| hide_glioma/site_matched | 22 | 0.980 | 0.405 ± 0.071 | 0.414 ± 0.075 | 0.650 ± 0.044 | 0.585 ± 0.021 | 23% (knn) |
| hide_meningioma/all | 82 | 1.000 | 0.762 ± 0.043 | 0.833 ± 0.024 | 0.687 ± 0.032 | 0.760 ± 0.013 | 56% (energy) |
| hide_meningioma/site_matched | 82 | 1.000 | 0.801 ± 0.067 | 0.836 ± 0.049 | 0.721 ± 0.079 | 0.660 ± 0.077 | 58% (energy) |
| hide_pituitary/all | 62 | 0.938 | 0.814 ± 0.035 | 0.791 ± 0.048 | 0.531 ± 0.064 | 0.336 ± 0.077 | 18% (energy) |
| hide_pituitary/site_matched | 62 | 0.862 | 0.532 ± 0.075 | 0.498 ± 0.091 | 0.517 ± 0.041 | 0.320 ± 0.095 | 2% (msp) |
| control_site | 56 | 0.914 | 0.606 ± 0.167 | 0.771 ± 0.111 | 0.675 ± 0.070 | 0.596 ± 0.174 | 45% (energy) |
| control_random_glioma | 11 | 0.810 | 0.512 ± 0.212 | 0.548 ± 0.105 | 0.564 ± 0.175 | 0.494 ± 0.145 | 42% (msp) |
| control_random_meningioma | 41 | 0.907 | 0.515 ± 0.115 | 0.552 ± 0.053 | 0.431 ± 0.098 | 0.504 ± 0.047 | 16% (energy) |
| control_random_pituitary | 31 | 0.879 | 0.519 ± 0.108 | 0.511 ± 0.101 | 0.491 ± 0.157 | 0.423 ± 0.167 | 17% (mahalanobis) |
