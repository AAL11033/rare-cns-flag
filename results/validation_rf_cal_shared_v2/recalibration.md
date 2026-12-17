# Per-site threshold recalibration

Target false-alarm rate 5%. N = known external tumors used to re-set the threshold. False alarm and caught are measured on external tumors not used for calibration; 'p90' = the false-alarm rate 1 lab in 10 would exceed, from repeated random calibration sets.

## msp

| N local | Rule | False alarm (mean) | False alarm (p90) | Labs >2x target | Caught |
|---|---|---|---|---|---|
| 10 | reference | 16.2% | 16.2% | 100% | 76% |
| 10 | local | 13.8% | 15.8% | 100% | 69% |
| 10 | shift | 6.0% | 9.0% | 4% | 21% |
| 10 | shift_scale | 13.1% | 17.3% | 82% | 42% |
| 20 | reference | 16.2% | 16.3% | 100% | 76% |
| 20 | local | 9.3% | 10.9% | 24% | 61% |
| 20 | shift | 3.5% | 5.2% | 0% | 16% |
| 20 | shift_scale | 7.2% | 10.5% | 14% | 28% |
| 50 | reference | 16.2% | 16.3% | 100% | 76% |
| 50 | local | 7.0% | 8.1% | 0% | 59% |
| 50 | shift | 1.1% | 2.1% | 0% | 6% |
| 50 | shift_scale | 3.3% | 4.9% | 0% | 16% |
| 100 | reference | 16.2% | 16.3% | 100% | 76% |
| 100 | local | 5.9% | 6.6% | 0% | 57% |
| 100 | shift | 0.2% | 0.6% | 0% | 1% |
| 100 | shift_scale | 1.0% | 1.7% | 0% | 6% |
| 200 | reference | 16.2% | 16.3% | 100% | 76% |
| 200 | local | 5.4% | 5.8% | 0% | 56% |
| 200 | shift | 0.0% | 0.0% | 0% | 0% |
| 200 | shift_scale | 0.2% | 0.4% | 0% | 1% |

## energy

| N local | Rule | False alarm (mean) | False alarm (p90) | Labs >2x target | Caught |
|---|---|---|---|---|---|
| 10 | reference | 14.9% | 14.9% | 100% | 80% |
| 10 | local | 14.0% | 16.1% | 98% | 74% |
| 10 | shift | 8.4% | 11.8% | 30% | 30% |
| 10 | shift_scale | 17.4% | 22.5% | 92% | 55% |
| 20 | reference | 14.9% | 14.9% | 100% | 80% |
| 20 | local | 9.2% | 10.8% | 36% | 66% |
| 20 | shift | 5.6% | 7.7% | 2% | 24% |
| 20 | shift_scale | 12.2% | 15.1% | 80% | 44% |
| 50 | reference | 14.9% | 14.9% | 100% | 80% |
| 50 | local | 6.6% | 7.5% | 0% | 62% |
| 50 | shift | 2.5% | 3.8% | 0% | 13% |
| 50 | shift_scale | 6.6% | 9.0% | 2% | 33% |
| 100 | reference | 14.8% | 14.9% | 100% | 80% |
| 100 | local | 5.8% | 6.5% | 0% | 62% |
| 100 | shift | 1.1% | 2.0% | 0% | 8% |
| 100 | shift_scale | 4.1% | 5.7% | 0% | 25% |
| 200 | reference | 14.9% | 15.0% | 100% | 80% |
| 200 | local | 5.5% | 6.1% | 0% | 62% |
| 200 | shift | 0.3% | 0.9% | 0% | 3% |
| 200 | shift_scale | 2.3% | 3.3% | 0% | 18% |

## mahalanobis

| N local | Rule | False alarm (mean) | False alarm (p90) | Labs >2x target | Caught |
|---|---|---|---|---|---|
| 10 | reference | 10.2% | 10.3% | 100% | 95% |
| 10 | local | 11.8% | 13.6% | 86% | 83% |
| 10 | shift | 9.0% | 9.5% | 2% | 91% |
| 10 | shift_scale | 12.6% | 14.9% | 96% | 84% |
| 20 | reference | 10.2% | 10.3% | 100% | 95% |
| 20 | local | 9.1% | 10.5% | 22% | 82% |
| 20 | shift | 9.0% | 9.3% | 0% | 91% |
| 20 | shift_scale | 10.3% | 11.9% | 58% | 87% |
| 50 | reference | 10.2% | 10.3% | 100% | 95% |
| 50 | local | 6.5% | 7.4% | 0% | 80% |
| 50 | shift | 9.1% | 9.3% | 0% | 91% |
| 50 | shift_scale | 8.6% | 9.3% | 6% | 87% |
| 100 | reference | 10.2% | 10.3% | 100% | 95% |
| 100 | local | 5.9% | 6.6% | 0% | 78% |
| 100 | shift | 9.1% | 9.4% | 0% | 91% |
| 100 | shift_scale | 8.1% | 8.7% | 0% | 88% |
| 200 | reference | 10.2% | 10.3% | 100% | 95% |
| 200 | local | 5.4% | 5.8% | 0% | 79% |
| 200 | shift | 9.2% | 9.3% | 0% | 91% |
| 200 | shift_scale | 7.8% | 8.4% | 0% | 89% |

## knn

| N local | Rule | False alarm (mean) | False alarm (p90) | Labs >2x target | Caught |
|---|---|---|---|---|---|
| 10 | reference | 10.9% | 11.0% | 100% | 75% |
| 10 | local | 12.2% | 14.2% | 88% | 70% |
| 10 | shift | 9.7% | 11.2% | 42% | 67% |
| 10 | shift_scale | 9.4% | 12.5% | 32% | 52% |
| 20 | reference | 10.9% | 11.0% | 100% | 75% |
| 20 | local | 9.2% | 10.4% | 22% | 66% |
| 20 | shift | 9.7% | 10.9% | 32% | 69% |
| 20 | shift_scale | 6.5% | 8.7% | 0% | 48% |
| 50 | reference | 10.9% | 11.0% | 100% | 75% |
| 50 | local | 6.7% | 7.4% | 0% | 62% |
| 50 | shift | 9.4% | 10.0% | 12% | 69% |
| 50 | shift_scale | 4.1% | 4.8% | 0% | 44% |
| 100 | reference | 11.0% | 11.0% | 100% | 75% |
| 100 | local | 5.9% | 6.5% | 0% | 60% |
| 100 | shift | 9.5% | 10.2% | 20% | 70% |
| 100 | shift_scale | 3.5% | 4.2% | 0% | 44% |
| 200 | reference | 10.9% | 11.1% | 100% | 75% |
| 200 | local | 5.4% | 5.9% | 0% | 60% |
| 200 | shift | 9.5% | 9.8% | 6% | 70% |
| 200 | shift_scale | 2.9% | 3.4% | 0% | 44% |

## combo_msp_maha

| N local | Rule | False alarm (mean) | False alarm (p90) | Labs >2x target | Caught |
|---|---|---|---|---|---|
| 10 | reference | 13.3% | 13.4% | 100% | 97% |
| 10 | local | 11.5% | 14.2% | 76% | 81% |
| 10 | shift | 10.2% | 12.1% | 44% | 86% |
| 10 | shift_scale | 14.0% | 17.2% | 96% | 87% |
| 20 | reference | 13.3% | 13.4% | 100% | 97% |
| 20 | local | 8.7% | 9.6% | 6% | 82% |
| 20 | shift | 9.1% | 10.6% | 26% | 87% |
| 20 | shift_scale | 10.1% | 12.0% | 56% | 85% |
| 50 | reference | 13.3% | 13.4% | 100% | 97% |
| 50 | local | 6.6% | 7.5% | 0% | 80% |
| 50 | shift | 7.7% | 8.2% | 0% | 88% |
| 50 | shift_scale | 7.0% | 7.9% | 0% | 84% |
| 100 | reference | 13.3% | 13.4% | 100% | 97% |
| 100 | local | 5.8% | 6.3% | 0% | 79% |
| 100 | shift | 7.1% | 7.6% | 0% | 88% |
| 100 | shift_scale | 6.1% | 6.5% | 0% | 83% |
| 200 | reference | 13.4% | 13.5% | 100% | 97% |
| 200 | local | 5.5% | 5.8% | 0% | 78% |
| 200 | shift | 6.8% | 7.0% | 0% | 89% |
| 200 | shift_scale | 5.8% | 6.1% | 0% | 83% |

## combo_energy_maha

| N local | Rule | False alarm (mean) | False alarm (p90) | Labs >2x target | Caught |
|---|---|---|---|---|---|
| 10 | reference | 12.0% | 12.0% | 100% | 96% |
| 10 | local | 11.6% | 13.8% | 74% | 82% |
| 10 | shift | 11.8% | 13.9% | 86% | 87% |
| 10 | shift_scale | 15.8% | 18.9% | 100% | 88% |
| 20 | reference | 12.0% | 12.0% | 100% | 96% |
| 20 | local | 8.4% | 9.6% | 8% | 81% |
| 20 | shift | 10.3% | 12.3% | 60% | 88% |
| 20 | shift_scale | 10.9% | 13.3% | 70% | 86% |
| 50 | reference | 12.0% | 12.1% | 100% | 96% |
| 50 | local | 6.6% | 7.6% | 0% | 80% |
| 50 | shift | 8.8% | 10.0% | 10% | 89% |
| 50 | shift_scale | 8.1% | 9.5% | 4% | 85% |
| 100 | reference | 12.0% | 12.1% | 100% | 96% |
| 100 | local | 5.8% | 6.6% | 0% | 79% |
| 100 | shift | 8.0% | 9.0% | 0% | 89% |
| 100 | shift_scale | 6.8% | 7.4% | 0% | 85% |
| 200 | reference | 12.0% | 12.1% | 100% | 96% |
| 200 | local | 5.4% | 5.8% | 0% | 78% |
| 200 | shift | 7.7% | 8.0% | 0% | 89% |
| 200 | shift_scale | 6.4% | 6.7% | 0% | 85% |
