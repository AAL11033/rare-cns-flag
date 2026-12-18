# External validation

Trained on the reference cohort; thresholds fixed there at 5% false alarms; applied unchanged to the external cohort. Model `rf_cal`, 3 repeat(s).

## Pooled over held-out classes (each tumor counted once per repeat)

| Score | Caught | External false-alarm rate | Mean external AUROC |
|---|---|---|---|
| msp | 71/93 (76%) | 16.2% (target 5%) | 0.876 |
| energy | 74/93 (80%) | 14.9% (target 5%) | 0.899 |
| mahalanobis | 88/93 (95%) | 10.2% (target 5%) | 0.958 |
| knn | 70/93 (75%) | 11.0% (target 5%) | 0.914 |
| ssa1d | 65/93 (70%) | 14.2% (target 5%) | 0.876 |
| openmax | 12/93 (13%) | 6.8% (target 5%) | 0.785 |
| openmax_a3 | 11/93 (12%) | 5.7% (target 5%) | 0.762 |
| openmax_code | 5/93 (5%) | 4.2% (target 5%) | 0.770 |
| openmax_asis | 36/93 (39%) | 12.2% (target 5%) | 0.732 |
| maha_mlp | 68/93 (73%) | 8.8% (target 5%) | 0.925 |
| msp_mlp | 36/93 (39%) | 12.2% (target 5%) | 0.732 |
| combo_msp_maha | 90/93 (97%) | 13.3% (target 5%) | 0.960 |
| combo_energy_maha | 89/93 (96%) | 12.0% (target 5%) | 0.962 |

## Per held-out class: share caught at the reference threshold

| Held out | n external | msp | energy | mahalanobis | knn | ssa1d | openmax | openmax_a3 | openmax_code | openmax_asis | maha_mlp | msp_mlp | combo_msp_maha | combo_energy_maha |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ETMR | 6 | 100% | 100% | 100% | 100% | 100% | 17% | 17% | 0% | 61% | 100% | 61% | 100% | 100% |
| CNS NB, FOXR2 | 4 | 100% | 100% | 100% | 100% | 83% | 0% | 0% | 0% | 0% | 92% | 0% | 100% | 100% |
| HGNET, BCOR | 3 | 100% | 100% | 100% | 100% | 11% | 0% | 0% | 0% | 44% | 78% | 44% | 100% | 100% |
| ATRT, MYC | 2 | 83% | 83% | 100% | 50% | 83% | 17% | 17% | 33% | 50% | 100% | 50% | 100% | 100% |
| ATRT, SHH | 5 | 33% | 40% | 100% | 20% | 53% | 27% | 20% | 13% | 20% | 80% | 20% | 100% | 100% |
| ATRT, TYR | 2 | 0% | 0% | 100% | 17% | 100% | 33% | 50% | 0% | 0% | 0% | 0% | 100% | 100% |
| HGNET, MN1 | 5 | 100% | 100% | 87% | 93% | 73% | 7% | 0% | 0% | 60% | 60% | 60% | 100% | 87% |
| PLEX, PED A | 1 | 0% | 0% | 100% | 33% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 100% | 100% |
| PLEX, PED B | 3 | 78% | 100% | 67% | 100% | 67% | 11% | 11% | 11% | 67% | 56% | 67% | 67% | 78% |
| ATRT (all family) | 9 | 100% | 100% | 100% | 89% | 89% | 0% | 0% | 0% | 70% | 89% | 70% | 100% | 100% |

External false-alarm rate per score (known external tumors wrongly flagged; target 5%): see summary.csv column val_false_alarm.

