# Two-threshold flag: external validation (pooled over hidden classes)

Target false-alarm rate 5%. N = known tumors used to set local thresholds; false alarms measured on the rest. 'p90' = rate 1 lab in 10 exceeds; 'caught p10' = catch rate 1 lab in 10 falls below.

| N | Rule | False alarms (mean) | False alarms (p90) | Caught | Caught (p10) |
|---|---|---|---|---|---|
| 20 | confidence_local | 9.3% | 10.6% | 62% | 57% |
| 20 | distance_local | 9.0% | 10.5% | 82% | 75% |
| 20 | combined_local | 8.6% | 10.0% | 81% | 75% |
| 20 | or_split_reference | 14.8% | 14.8% | 95% | 95% |
| 20 | or_split_local | 10.8% | 12.4% | 83% | 77% |
| 20 | or_matched_reference | 15.1% | 15.1% | 95% | 95% |
| 20 | or_matched_local | 12.2% | 13.8% | 86% | 81% |
| 50 | confidence_local | 6.8% | 7.6% | 58% | 54% |
| 50 | distance_local | 6.7% | 7.5% | 80% | 75% |
| 50 | combined_local | 6.6% | 7.4% | 79% | 74% |
| 50 | or_split_reference | 14.8% | 14.8% | 95% | 95% |
| 50 | or_split_local | 7.2% | 8.2% | 78% | 72% |
| 50 | or_matched_reference | 15.1% | 15.2% | 95% | 95% |
| 50 | or_matched_local | 7.4% | 8.3% | 79% | 73% |
| 100 | confidence_local | 5.9% | 6.4% | 56% | 53% |
| 100 | distance_local | 5.9% | 6.3% | 78% | 74% |
| 100 | combined_local | 5.8% | 6.3% | 78% | 74% |
| 100 | or_split_reference | 14.7% | 14.8% | 95% | 95% |
| 100 | or_split_local | 5.8% | 6.3% | 74% | 70% |
| 100 | or_matched_reference | 15.1% | 15.2% | 95% | 95% |
| 100 | or_matched_local | 6.4% | 7.0% | 78% | 73% |
