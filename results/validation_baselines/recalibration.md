# Per-site threshold recalibration

Target false-alarm rate 5%. N = known external tumors used to re-set the threshold. False alarm and caught are measured on external tumors not used for calibration; 'p90' = the false-alarm rate 1 lab in 10 would exceed, from repeated random calibration sets.

## msp

| N local | Rule | False alarm (mean) | False alarm (p90) | Labs >2x target | Caught |
|---|---|---|---|---|---|
| 10 | reference | 16.2% | 16.3% | 100% | 76% |
| 10 | local | 14.1% | 16.5% | 98% | 70% |
| 10 | shift | 5.9% | 8.5% | 4% | 21% |
| 10 | shift_scale | 13.0% | 16.5% | 86% | 41% |
| 20 | reference | 16.2% | 16.3% | 100% | 76% |
| 20 | local | 9.3% | 10.9% | 26% | 62% |
| 20 | shift | 3.4% | 5.4% | 0% | 14% |
| 20 | shift_scale | 7.3% | 10.2% | 11% | 28% |
| 50 | reference | 16.2% | 16.3% | 100% | 76% |
| 50 | local | 6.7% | 7.5% | 0% | 57% |
| 50 | shift | 1.0% | 2.0% | 0% | 6% |
| 50 | shift_scale | 3.1% | 4.8% | 0% | 15% |
| 100 | reference | 16.2% | 16.3% | 100% | 76% |
| 100 | local | 5.9% | 6.6% | 0% | 57% |
| 100 | shift | 0.3% | 0.7% | 0% | 1% |
| 100 | shift_scale | 1.1% | 2.1% | 0% | 6% |
| 200 | reference | 16.2% | 16.4% | 100% | 76% |
| 200 | local | 5.4% | 5.9% | 0% | 56% |
| 200 | shift | 0.0% | 0.0% | 0% | 0% |
| 200 | shift_scale | 0.2% | 0.5% | 0% | 1% |

## energy

| N local | Rule | False alarm (mean) | False alarm (p90) | Labs >2x target | Caught |
|---|---|---|---|---|---|
| 10 | reference | 14.9% | 14.9% | 100% | 80% |
| 10 | local | 14.0% | 16.5% | 99% | 74% |
| 10 | shift | 8.7% | 12.0% | 28% | 30% |
| 10 | shift_scale | 17.5% | 21.8% | 98% | 56% |
| 20 | reference | 14.9% | 14.9% | 100% | 80% |
| 20 | local | 9.2% | 10.6% | 21% | 66% |
| 20 | shift | 5.6% | 8.2% | 2% | 23% |
| 20 | shift_scale | 11.4% | 15.3% | 68% | 44% |
| 50 | reference | 14.9% | 14.9% | 100% | 80% |
| 50 | local | 6.7% | 7.7% | 0% | 63% |
| 50 | shift | 2.6% | 4.5% | 0% | 15% |
| 50 | shift_scale | 6.8% | 9.3% | 6% | 33% |
| 100 | reference | 14.9% | 14.9% | 100% | 80% |
| 100 | local | 5.9% | 6.6% | 0% | 62% |
| 100 | shift | 1.1% | 2.1% | 0% | 7% |
| 100 | shift_scale | 4.2% | 6.1% | 0% | 25% |
| 200 | reference | 14.9% | 15.0% | 100% | 80% |
| 200 | local | 5.5% | 5.9% | 0% | 62% |
| 200 | shift | 0.2% | 0.6% | 0% | 2% |
| 200 | shift_scale | 2.2% | 3.3% | 0% | 17% |

## mahalanobis

| N local | Rule | False alarm (mean) | False alarm (p90) | Labs >2x target | Caught |
|---|---|---|---|---|---|
| 10 | reference | 10.2% | 10.3% | 100% | 95% |
| 10 | local | 11.5% | 13.7% | 80% | 82% |
| 10 | shift | 9.0% | 9.5% | 1% | 90% |
| 10 | shift_scale | 12.2% | 14.6% | 91% | 84% |
| 20 | reference | 10.2% | 10.3% | 100% | 95% |
| 20 | local | 9.0% | 10.4% | 14% | 82% |
| 20 | shift | 9.1% | 9.5% | 0% | 91% |
| 20 | shift_scale | 10.2% | 11.8% | 57% | 86% |
| 50 | reference | 10.2% | 10.3% | 100% | 95% |
| 50 | local | 6.7% | 7.5% | 0% | 80% |
| 50 | shift | 9.1% | 9.4% | 0% | 91% |
| 50 | shift_scale | 8.7% | 9.6% | 2% | 87% |
| 100 | reference | 10.2% | 10.3% | 100% | 95% |
| 100 | local | 5.9% | 6.5% | 0% | 79% |
| 100 | shift | 9.2% | 9.4% | 0% | 91% |
| 100 | shift_scale | 8.2% | 8.8% | 0% | 88% |
| 200 | reference | 10.2% | 10.3% | 98% | 95% |
| 200 | local | 5.4% | 5.9% | 0% | 78% |
| 200 | shift | 9.2% | 9.4% | 0% | 91% |
| 200 | shift_scale | 7.8% | 8.3% | 0% | 89% |

## knn

| N local | Rule | False alarm (mean) | False alarm (p90) | Labs >2x target | Caught |
|---|---|---|---|---|---|
| 10 | reference | 11.0% | 11.0% | 100% | 75% |
| 10 | local | 12.4% | 14.5% | 91% | 71% |
| 10 | shift | 9.7% | 11.0% | 35% | 67% |
| 10 | shift_scale | 9.1% | 11.7% | 30% | 52% |
| 20 | reference | 11.0% | 11.0% | 100% | 75% |
| 20 | local | 9.2% | 10.8% | 22% | 66% |
| 20 | shift | 9.7% | 10.8% | 33% | 69% |
| 20 | shift_scale | 6.4% | 8.1% | 0% | 48% |
| 50 | reference | 10.9% | 11.0% | 100% | 75% |
| 50 | local | 6.7% | 7.7% | 0% | 62% |
| 50 | shift | 9.5% | 10.2% | 22% | 70% |
| 50 | shift_scale | 4.3% | 5.3% | 0% | 45% |
| 100 | reference | 11.0% | 11.0% | 100% | 75% |
| 100 | local | 5.9% | 6.5% | 0% | 60% |
| 100 | shift | 9.6% | 10.1% | 16% | 70% |
| 100 | shift_scale | 3.5% | 4.1% | 0% | 44% |
| 200 | reference | 11.0% | 11.1% | 100% | 75% |
| 200 | local | 5.5% | 5.9% | 0% | 60% |
| 200 | shift | 9.5% | 10.0% | 7% | 70% |
| 200 | shift_scale | 2.9% | 3.3% | 0% | 44% |

## ssa1d

| N local | Rule | False alarm (mean) | False alarm (p90) | Labs >2x target | Caught |
|---|---|---|---|---|---|
| 10 | reference | 14.2% | 14.2% | 100% | 70% |
| 10 | local | 12.0% | 14.2% | 89% | 61% |
| 10 | shift | 11.6% | 12.3% | 100% | 65% |
| 10 | shift_scale | 9.9% | 12.0% | 46% | 54% |
| 20 | reference | 14.2% | 14.2% | 100% | 70% |
| 20 | local | 9.2% | 10.8% | 25% | 57% |
| 20 | shift | 11.8% | 12.3% | 100% | 65% |
| 20 | shift_scale | 7.7% | 9.3% | 4% | 50% |
| 50 | reference | 14.2% | 14.3% | 100% | 70% |
| 50 | local | 6.7% | 7.6% | 0% | 50% |
| 50 | shift | 11.8% | 12.2% | 100% | 66% |
| 50 | shift_scale | 6.3% | 7.1% | 0% | 47% |
| 100 | reference | 14.2% | 14.3% | 100% | 70% |
| 100 | local | 5.9% | 6.5% | 0% | 47% |
| 100 | shift | 11.8% | 12.1% | 100% | 66% |
| 100 | shift_scale | 5.8% | 6.5% | 0% | 45% |
| 200 | reference | 14.2% | 14.3% | 100% | 70% |
| 200 | local | 5.5% | 5.9% | 0% | 45% |
| 200 | shift | 11.8% | 12.1% | 100% | 67% |
| 200 | shift_scale | 5.6% | 6.0% | 0% | 45% |

## openmax

| N local | Rule | False alarm (mean) | False alarm (p90) | Labs >2x target | Caught |
|---|---|---|---|---|---|
| 10 | reference | 6.8% | 6.8% | 0% | 13% |
| 10 | local | 13.3% | 15.1% | 98% | 34% |
| 10 | shift | 8.3% | 10.3% | 14% | 22% |
| 10 | shift_scale | 14.5% | 18.3% | 93% | 35% |
| 20 | reference | 6.8% | 6.8% | 0% | 13% |
| 20 | local | 9.1% | 10.6% | 26% | 23% |
| 20 | shift | 7.9% | 9.9% | 9% | 22% |
| 20 | shift_scale | 10.5% | 13.3% | 56% | 27% |
| 50 | reference | 6.8% | 6.8% | 0% | 13% |
| 50 | local | 6.7% | 7.5% | 0% | 14% |
| 50 | shift | 7.3% | 8.7% | 2% | 19% |
| 50 | shift_scale | 6.9% | 9.1% | 5% | 17% |
| 100 | reference | 6.8% | 6.8% | 0% | 13% |
| 100 | local | 5.9% | 6.6% | 0% | 11% |
| 100 | shift | 7.1% | 8.3% | 0% | 17% |
| 100 | shift_scale | 5.0% | 6.5% | 0% | 11% |
| 200 | reference | 6.8% | 6.9% | 0% | 13% |
| 200 | local | 5.5% | 5.9% | 0% | 9% |
| 200 | shift | 7.1% | 7.9% | 0% | 17% |
| 200 | shift_scale | 3.9% | 4.8% | 0% | 8% |

## maha_mlp

| N local | Rule | False alarm (mean) | False alarm (p90) | Labs >2x target | Caught |
|---|---|---|---|---|---|
| 10 | reference | 8.8% | 8.9% | 0% | 73% |
| 10 | local | 11.6% | 13.8% | 80% | 70% |
| 10 | shift | 7.7% | 8.1% | 0% | 67% |
| 10 | shift_scale | 10.8% | 13.2% | 68% | 68% |
| 20 | reference | 8.8% | 8.9% | 0% | 73% |
| 20 | local | 9.1% | 10.5% | 22% | 65% |
| 20 | shift | 7.8% | 8.2% | 0% | 67% |
| 20 | shift_scale | 8.8% | 10.2% | 14% | 65% |
| 50 | reference | 8.8% | 8.9% | 0% | 73% |
| 50 | local | 6.7% | 7.5% | 0% | 59% |
| 50 | shift | 7.9% | 8.1% | 0% | 68% |
| 50 | shift_scale | 7.8% | 8.6% | 0% | 65% |
| 100 | reference | 8.8% | 8.9% | 0% | 73% |
| 100 | local | 5.9% | 6.5% | 0% | 56% |
| 100 | shift | 7.9% | 8.1% | 0% | 68% |
| 100 | shift_scale | 7.3% | 7.8% | 0% | 64% |
| 200 | reference | 8.8% | 8.9% | 0% | 73% |
| 200 | local | 5.4% | 5.9% | 0% | 54% |
| 200 | shift | 7.9% | 8.0% | 0% | 68% |
| 200 | shift_scale | 7.1% | 7.6% | 0% | 64% |

## msp_mlp

| N local | Rule | False alarm (mean) | False alarm (p90) | Labs >2x target | Caught |
|---|---|---|---|---|---|
| 10 | reference | 12.2% | 12.2% | 100% | 39% |
| 10 | local | 12.4% | 14.7% | 92% | 38% |
| 10 | shift | 9.8% | 10.5% | 38% | 34% |
| 10 | shift_scale | 7.0% | 10.0% | 10% | 18% |
| 20 | reference | 12.2% | 12.2% | 100% | 39% |
| 20 | local | 9.2% | 10.6% | 22% | 31% |
| 20 | shift | 10.3% | 10.9% | 76% | 35% |
| 20 | shift_scale | 3.8% | 5.6% | 0% | 12% |
| 50 | reference | 12.2% | 12.2% | 100% | 39% |
| 50 | local | 6.7% | 7.6% | 0% | 26% |
| 50 | shift | 10.7% | 11.0% | 100% | 36% |
| 50 | shift_scale | 1.5% | 2.4% | 0% | 5% |
| 100 | reference | 12.2% | 12.2% | 100% | 39% |
| 100 | local | 5.9% | 6.4% | 0% | 24% |
| 100 | shift | 10.8% | 11.1% | 100% | 36% |
| 100 | shift_scale | 0.6% | 1.1% | 0% | 3% |
| 200 | reference | 12.2% | 12.3% | 100% | 39% |
| 200 | local | 5.5% | 5.9% | 0% | 23% |
| 200 | shift | 10.8% | 11.0% | 100% | 36% |
| 200 | shift_scale | 0.2% | 0.4% | 0% | 1% |

## combo_msp_maha

| N local | Rule | False alarm (mean) | False alarm (p90) | Labs >2x target | Caught |
|---|---|---|---|---|---|
| 10 | reference | 13.3% | 13.4% | 100% | 97% |
| 10 | local | 11.6% | 14.1% | 78% | 81% |
| 10 | shift | 10.2% | 12.5% | 52% | 86% |
| 10 | shift_scale | 13.9% | 17.3% | 96% | 87% |
| 20 | reference | 13.3% | 13.4% | 100% | 97% |
| 20 | local | 8.8% | 10.3% | 14% | 81% |
| 20 | shift | 8.9% | 10.9% | 19% | 87% |
| 20 | shift_scale | 10.0% | 12.4% | 48% | 85% |
| 50 | reference | 13.3% | 13.4% | 100% | 97% |
| 50 | local | 6.5% | 7.3% | 0% | 79% |
| 50 | shift | 7.6% | 8.4% | 0% | 88% |
| 50 | shift_scale | 6.9% | 7.8% | 0% | 84% |
| 100 | reference | 13.3% | 13.4% | 100% | 97% |
| 100 | local | 5.9% | 6.5% | 0% | 79% |
| 100 | shift | 7.1% | 7.7% | 0% | 88% |
| 100 | shift_scale | 6.2% | 6.6% | 0% | 83% |
| 200 | reference | 13.3% | 13.5% | 100% | 97% |
| 200 | local | 5.4% | 5.9% | 0% | 78% |
| 200 | shift | 6.8% | 7.0% | 0% | 88% |
| 200 | shift_scale | 5.8% | 6.1% | 0% | 83% |

## combo_energy_maha

| N local | Rule | False alarm (mean) | False alarm (p90) | Labs >2x target | Caught |
|---|---|---|---|---|---|
| 10 | reference | 12.0% | 12.0% | 100% | 96% |
| 10 | local | 11.6% | 13.9% | 80% | 82% |
| 10 | shift | 11.9% | 14.5% | 88% | 88% |
| 10 | shift_scale | 15.7% | 18.7% | 98% | 88% |
| 20 | reference | 12.0% | 12.1% | 100% | 96% |
| 20 | local | 8.7% | 10.3% | 12% | 81% |
| 20 | shift | 10.6% | 12.5% | 65% | 89% |
| 20 | shift_scale | 11.5% | 14.1% | 72% | 87% |
| 50 | reference | 12.0% | 12.1% | 100% | 96% |
| 50 | local | 6.4% | 7.2% | 0% | 78% |
| 50 | shift | 8.8% | 9.9% | 8% | 89% |
| 50 | shift_scale | 7.9% | 9.0% | 0% | 86% |
| 100 | reference | 12.0% | 12.1% | 100% | 96% |
| 100 | local | 5.8% | 6.4% | 0% | 78% |
| 100 | shift | 8.0% | 8.7% | 0% | 89% |
| 100 | shift_scale | 6.8% | 7.4% | 0% | 85% |
| 200 | reference | 12.0% | 12.1% | 100% | 96% |
| 200 | local | 5.4% | 5.9% | 0% | 79% |
| 200 | shift | 7.6% | 8.0% | 0% | 89% |
| 200 | shift_scale | 6.4% | 6.6% | 0% | 85% |
