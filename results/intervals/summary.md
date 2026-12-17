# 95% confidence intervals

Tumor-level bootstrap, 1000 replicates (local thresholds: 50 calibration draws per replicate; estimates use 200). Target false-alarm rate 5%. Estimate (2.5th-97.5th percentile). * = exact Clopper-Pearson interval, used when every replicate gave 0% or 100%. False alarms under local thresholds get no interval (set to target by construction; see the code). GSE90496 hidden-type intervals resample hidden tumors only (thresholds not saved), so they are too narrow.

| Cohort | Threshold | Method | Statistic | Estimate (95% CI) | Tumors |
|---|---|---|---|---|---|
| bcor | reference | Confidence | caught | 85.0% (68.3%-96.7%) | 20 |
| bcor | reference | Confidence | false_alarm | 24.4% (14.7%-35.9%) | 52 |
| bcor | reference | Confidence | auroc | 0.874 (0.783-0.945) | 20 |
| bcor | reference | Mahalanobis | caught | 100.0% (83.2%-100.0%)* | 20 |
| bcor | reference | Mahalanobis | false_alarm | 21.8% (10.9%-32.7%) | 52 |
| bcor | reference | Mahalanobis | auroc | 0.965 (0.923-0.993) | 20 |
| bcor | reference | Single combined | caught | 100.0% (83.2%-100.0%)* | 20 |
| bcor | reference | Single combined | false_alarm | 19.9% (10.9%-29.5%) | 52 |
| bcor | reference | Single combined | auroc | 0.965 (0.923-0.993) | 20 |
| bcor | reference | 1D-SSA | caught | 35.0% (16.6%-56.7%) | 20 |
| bcor | reference | 1D-SSA | false_alarm | 31.4% (19.2%-43.6%) | 52 |
| bcor | reference | 1D-SSA | auroc | 0.611 (0.486-0.729) | 20 |
| bcor | reference | OpenMax | caught | 11.7% (0.0%-21.7%) | 20 |
| bcor | reference | OpenMax | false_alarm | 7.7% (3.2%-14.1%) | 52 |
| bcor | reference | OpenMax | auroc | 0.599 (0.478-0.719) | 20 |
| bcor | reference | Mahalanobis (network) | caught | 88.3% (73.3%-100.0%) | 20 |
| bcor | reference | Mahalanobis (network) | false_alarm | 20.5% (11.5%-32.1%) | 52 |
| bcor | reference | Mahalanobis (network) | auroc | 0.892 (0.817-0.954) | 20 |
| bcor | reference | Network confidence | caught | 43.3% (26.7%-61.7%) | 20 |
| bcor | reference | Network confidence | false_alarm | 16.7% (9.0%-25.6%) | 52 |
| bcor | reference | Network confidence | auroc | 0.778 (0.677-0.868) | 20 |
| bcor | local N=20 | Confidence | false_alarm | 9.6% (no interval) |  |
| bcor | local N=20 | Confidence | caught | 48.6% (26.1%-74.0%) | 20 |
| bcor | local N=20 | Mahalanobis | false_alarm | 9.4% (no interval) |  |
| bcor | local N=20 | Mahalanobis | caught | 79.2% (55.7%-98.1%) | 20 |
| bcor | local N=20 | Single combined | false_alarm | 9.2% (no interval) |  |
| bcor | local N=20 | Single combined | caught | 79.2% (55.7%-98.1%) | 20 |
| bcor | local N=20 | 1D-SSA | false_alarm | 9.0% (no interval) |  |
| bcor | local N=20 | 1D-SSA | caught | 3.0% (0.1%-14.4%) | 20 |
| bcor | local N=20 | OpenMax | false_alarm | 9.1% (no interval) |  |
| bcor | local N=20 | OpenMax | caught | 9.1% (1.7%-23.9%) | 20 |
| bcor | local N=20 | Mahalanobis (network) | false_alarm | 9.6% (no interval) |  |
| bcor | local N=20 | Mahalanobis (network) | caught | 45.1% (22.3%-76.2%) | 20 |
| bcor | local N=20 | Network confidence | false_alarm | 9.6% (no interval) |  |
| bcor | local N=20 | Network confidence | caught | 18.0% (5.3%-41.4%) | 20 |
| bcor | local N=20 | Two thresholds | false_alarm | 11.2% (no interval) |  |
| bcor | local N=20 | Two thresholds | caught | 87.9% (71.7%-100.0%) | 20 |
| pinned | reference | Confidence | caught | 98.8% (96.3%-100.0%) | 27 |
| pinned | reference | Mahalanobis | caught | 100.0% (87.2%-100.0%)* | 27 |
| pinned | reference | Single combined | caught | 100.0% (87.2%-100.0%)* | 27 |
| pinned | reference | 1D-SSA | caught | 81.5% (65.4%-93.8%) | 27 |
| pinned | reference | OpenMax | caught | 1.2% (0.0%-7.4%) | 27 |
| pinned | reference | Mahalanobis (network) | caught | 100.0% (87.2%-100.0%)* | 27 |
| pinned | reference | Network confidence | caught | 61.7% (46.9%-74.1%) | 27 |
| pinned | local N=100 | Confidence | false_alarm | 5.8% (no interval) |  |
| pinned | local N=100 | Confidence | caught | 97.9% (92.7%-100.0%) | 27 |
| pinned | local N=100 | Mahalanobis | false_alarm | 5.7% (no interval) |  |
| pinned | local N=100 | Mahalanobis | caught | 95.7% (88.2%-99.5%) | 27 |
| pinned | local N=100 | Single combined | false_alarm | 5.7% (no interval) |  |
| pinned | local N=100 | Single combined | caught | 95.7% (88.2%-99.5%) | 27 |
| pinned | local N=100 | 1D-SSA | false_alarm | 5.9% (no interval) |  |
| pinned | local N=100 | 1D-SSA | caught | 69.1% (53.5%-83.3%) | 27 |
| pinned | local N=100 | OpenMax | false_alarm | 5.9% (no interval) |  |
| pinned | local N=100 | OpenMax | caught | 5.1% (1.6%-11.1%) | 27 |
| pinned | local N=100 | Mahalanobis (network) | false_alarm | 5.8% (no interval) |  |
| pinned | local N=100 | Mahalanobis (network) | caught | 99.8% (98.7%-100.0%) | 27 |
| pinned | local N=100 | Network confidence | false_alarm | 5.9% (no interval) |  |
| pinned | local N=100 | Network confidence | caught | 54.7% (41.4%-67.9%) | 27 |
| pinned | local N=100 | Two thresholds | false_alarm | 6.3% (no interval) |  |
| pinned | local N=100 | Two thresholds | caught | 96.1% (90.1%-99.9%) | 27 |
| stjude | reference | Confidence | caught | 100.0% (98.5%-100.0%)* | 250 |
| stjude | reference | Confidence | false_alarm | 5.4% (3.8%-7.5%) | 670 |
| stjude | reference | Confidence | auroc | 0.999 (0.997-1.000) | 250 |
| stjude | reference | Mahalanobis | caught | 85.3% (80.4%-89.2%) | 250 |
| stjude | reference | Mahalanobis | false_alarm | 11.5% (8.3%-14.7%) | 670 |
| stjude | reference | Mahalanobis | auroc | 0.945 (0.928-0.958) | 250 |
| stjude | reference | Single combined | caught | 99.6% (92.5%-100.0%) | 250 |
| stjude | reference | Single combined | false_alarm | 9.8% (7.5%-12.0%) | 670 |
| stjude | reference | Single combined | auroc | 0.972 (0.963-0.980) | 250 |
| stjude | reference | 1D-SSA | caught | 81.3% (73.5%-86.5%) | 250 |
| stjude | reference | 1D-SSA | false_alarm | 7.2% (4.4%-9.9%) | 670 |
| stjude | reference | 1D-SSA | auroc | 0.958 (0.945-0.969) | 250 |
| stjude | reference | OpenMax | caught | 0.0% (0.0%-0.7%) | 250 |
| stjude | reference | OpenMax | false_alarm | 4.9% (3.4%-6.9%) | 670 |
| stjude | reference | OpenMax | auroc | 0.772 (0.744-0.798) | 250 |
| stjude | reference | Mahalanobis (network) | caught | 87.2% (83.6%-91.7%) | 250 |
| stjude | reference | Mahalanobis (network) | false_alarm | 6.1% (4.5%-8.9%) | 670 |
| stjude | reference | Mahalanobis (network) | auroc | 0.971 (0.961-0.979) | 250 |
| stjude | reference | Network confidence | caught | 94.5% (91.6%-96.8%) | 250 |
| stjude | reference | Network confidence | false_alarm | 6.4% (4.5%-8.4%) | 670 |
| stjude | reference | Network confidence | auroc | 0.988 (0.983-0.991) | 250 |
| stjude | local N=100 | Confidence | false_alarm | 5.8% (no interval) |  |
| stjude | local N=100 | Confidence | caught | 100.0% (99.9%-100.0%) | 250 |
| stjude | local N=100 | Mahalanobis | false_alarm | 5.8% (no interval) |  |
| stjude | local N=100 | Mahalanobis | caught | 75.4% (68.1%-81.4%) | 250 |
| stjude | local N=100 | Single combined | false_alarm | 5.8% (no interval) |  |
| stjude | local N=100 | Single combined | caught | 79.9% (71.0%-88.7%) | 250 |
| stjude | local N=100 | 1D-SSA | false_alarm | 5.9% (no interval) |  |
| stjude | local N=100 | 1D-SSA | caught | 77.2% (70.8%-83.1%) | 250 |
| stjude | local N=100 | OpenMax | false_alarm | 5.8% (no interval) |  |
| stjude | local N=100 | OpenMax | caught | 0.4% (0.1%-1.3%) | 250 |
| stjude | local N=100 | Mahalanobis (network) | false_alarm | 6.0% (no interval) |  |
| stjude | local N=100 | Mahalanobis (network) | caught | 85.7% (80.7%-89.9%) | 250 |
| stjude | local N=100 | Network confidence | false_alarm | 5.9% (no interval) |  |
| stjude | local N=100 | Network confidence | caught | 93.0% (89.7%-95.6%) | 250 |
| stjude | local N=100 | Two thresholds | false_alarm | 6.6% (no interval) |  |
| stjude | local N=100 | Two thresholds | caught | 99.9% (99.5%-100.0%) | 250 |
| GSE109379 hidden classes | reference | Confidence | false_alarm | 16.2% (13.7%-18.4%) |  |
| GSE109379 hidden classes | reference | Confidence | caught | 76.3% (60.2%-89.3%) | 31 |
| GSE109379 hidden classes | reference | Mahalanobis | false_alarm | 10.2% (8.3%-12.4%) |  |
| GSE109379 hidden classes | reference | Mahalanobis | caught | 94.6% (84.9%-100.0%) | 31 |
| GSE109379 hidden classes | reference | Single combined | false_alarm | 13.3% (10.8%-15.9%) |  |
| GSE109379 hidden classes | reference | Single combined | caught | 96.8% (87.1%-100.0%) | 31 |
| GSE109379 hidden classes | reference | 1D-SSA | false_alarm | 14.2% (12.1%-16.9%) |  |
| GSE109379 hidden classes | reference | 1D-SSA | caught | 69.9% (57.0%-87.1%) | 31 |
| GSE109379 hidden classes | reference | OpenMax | false_alarm | 6.8% (5.6%-8.5%) |  |
| GSE109379 hidden classes | reference | OpenMax | caught | 12.9% (6.5%-23.7%) | 31 |
| GSE109379 hidden classes | reference | Mahalanobis (network) | false_alarm | 8.8% (7.0%-11.0%) |  |
| GSE109379 hidden classes | reference | Mahalanobis (network) | caught | 73.1% (57.0%-87.1%) | 31 |
| GSE109379 hidden classes | reference | Network confidence | false_alarm | 12.2% (10.3%-14.2%) |  |
| GSE109379 hidden classes | reference | Network confidence | caught | 38.7% (25.8%-52.7%) | 31 |
| GSE109379 hidden classes | local N=50 | Confidence | false_alarm | 6.7% (no interval) |  |
| GSE109379 hidden classes | local N=50 | Confidence | caught | 57.8% (42.5%-72.4%) | 31 |
| GSE109379 hidden classes | local N=50 | Mahalanobis | false_alarm | 6.6% (no interval) |  |
| GSE109379 hidden classes | local N=50 | Mahalanobis | caught | 79.2% (67.9%-88.9%) | 31 |
| GSE109379 hidden classes | local N=50 | Single combined | false_alarm | 6.5% (no interval) |  |
| GSE109379 hidden classes | local N=50 | Single combined | caught | 79.0% (67.7%-88.8%) | 31 |
| GSE109379 hidden classes | local N=50 | 1D-SSA | false_alarm | 6.7% (no interval) |  |
| GSE109379 hidden classes | local N=50 | 1D-SSA | caught | 49.7% (36.1%-64.2%) | 31 |
| GSE109379 hidden classes | local N=50 | OpenMax | false_alarm | 6.8% (no interval) |  |
| GSE109379 hidden classes | local N=50 | OpenMax | caught | 14.7% (8.1%-22.7%) | 31 |
| GSE109379 hidden classes | local N=50 | Mahalanobis (network) | false_alarm | 6.6% (no interval) |  |
| GSE109379 hidden classes | local N=50 | Mahalanobis (network) | caught | 58.4% (44.0%-71.7%) | 31 |
| GSE109379 hidden classes | local N=50 | Network confidence | false_alarm | 6.7% (no interval) |  |
| GSE109379 hidden classes | local N=50 | Network confidence | caught | 25.7% (16.4%-36.8%) | 31 |
| GSE109379 hidden classes | local N=50 | Two thresholds | false_alarm | 7.3% (no interval) |  |
| GSE109379 hidden classes | local N=50 | Two thresholds | caught | 78.5% (67.6%-88.7%) | 31 |
| GSE109379 hidden classes | local N=100 | Confidence | false_alarm | 5.9% (no interval) |  |
| GSE109379 hidden classes | local N=100 | Confidence | caught | 56.5% (40.0%-71.3%) | 31 |
| GSE109379 hidden classes | local N=100 | Mahalanobis | false_alarm | 5.8% (no interval) |  |
| GSE109379 hidden classes | local N=100 | Mahalanobis | caught | 78.4% (66.1%-89.0%) | 31 |
| GSE109379 hidden classes | local N=100 | Single combined | false_alarm | 5.8% (no interval) |  |
| GSE109379 hidden classes | local N=100 | Single combined | caught | 78.4% (65.9%-89.1%) | 31 |
| GSE109379 hidden classes | local N=100 | 1D-SSA | false_alarm | 5.9% (no interval) |  |
| GSE109379 hidden classes | local N=100 | 1D-SSA | caught | 46.8% (33.4%-61.5%) | 31 |
| GSE109379 hidden classes | local N=100 | OpenMax | false_alarm | 5.9% (no interval) |  |
| GSE109379 hidden classes | local N=100 | OpenMax | caught | 11.3% (5.2%-18.7%) | 31 |
| GSE109379 hidden classes | local N=100 | Mahalanobis (network) | false_alarm | 5.9% (no interval) |  |
| GSE109379 hidden classes | local N=100 | Mahalanobis (network) | caught | 55.9% (40.8%-69.7%) | 31 |
| GSE109379 hidden classes | local N=100 | Network confidence | false_alarm | 5.9% (no interval) |  |
| GSE109379 hidden classes | local N=100 | Network confidence | caught | 23.5% (14.6%-35.0%) | 31 |
| GSE109379 hidden classes | local N=100 | Two thresholds | false_alarm | 6.4% (no interval) |  |
| GSE109379 hidden classes | local N=100 | Two thresholds | caught | 78.1% (65.1%-89.0%) | 31 |
| GSE90496 hidden: ETMR | reference | Confidence | caught | 100.0% (91.8%-100.0%)* | 43 |
| GSE90496 hidden: ETMR | reference | Mahalanobis | caught | 100.0% (91.8%-100.0%)* | 43 |
| GSE90496 hidden: ETMR | reference | Single combined | caught | 100.0% (91.8%-100.0%)* | 43 |
| GSE90496 hidden: CNS NB, FOXR2 | reference | Confidence | caught | 100.0% (91.0%-100.0%)* | 39 |
| GSE90496 hidden: CNS NB, FOXR2 | reference | Mahalanobis | caught | 100.0% (91.0%-100.0%)* | 39 |
| GSE90496 hidden: CNS NB, FOXR2 | reference | Single combined | caught | 100.0% (91.0%-100.0%)* | 39 |
| GSE90496 hidden: HGNET, BCOR | reference | Confidence | caught | 100.0% (85.2%-100.0%)* | 23 |
| GSE90496 hidden: HGNET, BCOR | reference | Mahalanobis | caught | 100.0% (85.2%-100.0%)* | 23 |
| GSE90496 hidden: HGNET, BCOR | reference | Single combined | caught | 100.0% (85.2%-100.0%)* | 23 |
| GSE90496 hidden: ATRT, MYC | reference | Confidence | caught | 17.2% (5.7%-29.9%) | 29 |
| GSE90496 hidden: ATRT, MYC | reference | Mahalanobis | caught | 100.0% (88.1%-100.0%)* | 29 |
| GSE90496 hidden: ATRT, MYC | reference | Single combined | caught | 100.0% (88.1%-100.0%)* | 29 |
| GSE90496 hidden: ATRT, SHH | reference | Confidence | caught | 53.6% (41.3%-67.4%) | 46 |
| GSE90496 hidden: ATRT, SHH | reference | Mahalanobis | caught | 100.0% (92.3%-100.0%)* | 46 |
| GSE90496 hidden: ATRT, SHH | reference | Single combined | caught | 100.0% (92.3%-100.0%)* | 46 |
| GSE90496 hidden: ATRT, TYR | reference | Confidence | caught | 1.8% (0.0%-5.4%) | 37 |
| GSE90496 hidden: ATRT, TYR | reference | Mahalanobis | caught | 95.5% (91.0%-99.1%) | 37 |
| GSE90496 hidden: ATRT, TYR | reference | Single combined | caught | 90.1% (82.9%-96.4%) | 37 |
| GSE90496 hidden: HGNET, MN1 | reference | Confidence | caught | 100.0% (83.9%-100.0%)* | 21 |
| GSE90496 hidden: HGNET, MN1 | reference | Mahalanobis | caught | 100.0% (83.9%-100.0%)* | 21 |
| GSE90496 hidden: HGNET, MN1 | reference | Single combined | caught | 100.0% (83.9%-100.0%)* | 21 |
| GSE90496 hidden: EFT, CIC | reference | Confidence | caught | 100.0% (75.3%-100.0%)* | 13 |
| GSE90496 hidden: EFT, CIC | reference | Mahalanobis | caught | 84.6% (61.5%-100.0%) | 13 |
| GSE90496 hidden: EFT, CIC | reference | Single combined | caught | 100.0% (75.3%-100.0%)* | 13 |
| GSE90496 hidden: PLEX, PED A | reference | Confidence | caught | 37.8% (17.8%-57.8%) | 15 |
| GSE90496 hidden: PLEX, PED A | reference | Mahalanobis | caught | 86.7% (66.7%-100.0%) | 15 |
| GSE90496 hidden: PLEX, PED A | reference | Single combined | caught | 86.7% (66.7%-100.0%) | 15 |
| GSE90496 hidden: PLEX, PED B | reference | Confidence | caught | 78.3% (65.9%-89.1%) | 46 |
| GSE90496 hidden: PLEX, PED B | reference | Mahalanobis | caught | 85.5% (76.1%-94.2%) | 46 |
| GSE90496 hidden: PLEX, PED B | reference | Single combined | caught | 83.3% (72.4%-93.5%) | 46 |
| GSE90496 hidden: ATRT | reference | Confidence | caught | 100.0% (96.8%-100.0%)* | 112 |
| GSE90496 hidden: ATRT | reference | Mahalanobis | caught | 100.0% (96.8%-100.0%)* | 112 |
| GSE90496 hidden: ATRT | reference | Single combined | caught | 100.0% (96.8%-100.0%)* | 112 |

## Paired differences (same resampled tumors)

| Comparison | Difference (95% CI) | Replicates above 0 |
|---|---|---|
| EP300::BCOR caught, local N=20: Mahalanobis - confidence | +30.6 pts (+4.7 pts to +52.5 pts) | 99.2% |
| EP300::BCOR caught, local N=20: Mahalanobis - 1D-SSA | +76.2 pts (+50.2 pts to +95.0 pts) | 100.0% |
| EP300::BCOR AUROC: Mahalanobis - confidence | +0.091 (+0.028 to +0.163) | 99.6% |
| EP300::BCOR AUROC: Mahalanobis (PCA) - Mahalanobis (network) | +0.073 (+0.031 to +0.129) | 100.0% |
| St. Jude non-CNS caught, local N=100: two thresholds - single combined | +20.0 pts (+11.3 pts to +28.8 pts) | 100.0% |
| St. Jude non-CNS caught, local N=100: confidence - Mahalanobis | +24.6 pts (+18.6 pts to +31.8 pts) | 100.0% |
| GSE109379 hidden caught, reference threshold: Mahalanobis - confidence | +18.3 pts (+3.2 pts to +33.3 pts) | 98.8% |
| GSE109379 hidden caught, local N=100: two thresholds - single combined | -0.2 pts (-10.0 pts to +10.1 pts) | 45.7% |
