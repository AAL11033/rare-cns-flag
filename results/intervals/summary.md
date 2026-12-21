# 95% confidence intervals

Tumor-level bootstrap, 1000 replicates (local thresholds: 50 calibration draws per replicate; estimates use 200). Target false-alarm rate 5%. Estimate (2.5th-97.5th percentile). * = exact Clopper-Pearson interval, used when the estimate is 0% or 100% (widened by the bootstrap where replicates varied). False alarms under local thresholds get no interval (set to target by construction; see the code). GSE90496 hidden-type intervals resample the hidden tumors and each repeat's held-out known tumors, so they include the threshold's uncertainty.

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
| stjude | reference | OpenMax | caught | 0.0% (0.0%-1.5%)* | 250 |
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
| boldrini | reference | Confidence | caught | 91.7% (74.9%-100.0%) | 12 |
| boldrini | reference | Confidence | false_alarm | 23.6% (17.4%-29.7%) | 167 |
| boldrini | reference | Confidence | auroc | 0.931 (0.870-0.976) | 12 |
| boldrini | reference | Mahalanobis | caught | 66.7% (41.7%-91.7%) | 12 |
| boldrini | reference | Mahalanobis | false_alarm | 11.2% (6.8%-16.4%) | 167 |
| boldrini | reference | Mahalanobis | auroc | 0.857 (0.739-0.952) | 12 |
| boldrini | reference | Single combined | caught | 94.4% (75.0%-100.0%) | 12 |
| boldrini | reference | Single combined | false_alarm | 21.2% (14.0%-27.5%) | 167 |
| boldrini | reference | Single combined | auroc | 0.941 (0.885-0.982) | 12 |
| boldrini | reference | 1D-SSA | caught | 61.1% (36.1%-86.1%) | 12 |
| boldrini | reference | 1D-SSA | false_alarm | 14.2% (8.8%-20.2%) | 167 |
| boldrini | reference | 1D-SSA | auroc | 0.860 (0.776-0.929) | 12 |
| boldrini | reference | OpenMax | caught | 11.1% (0.0%-30.6%) | 12 |
| boldrini | reference | OpenMax | false_alarm | 4.2% (2.0%-7.2%) | 167 |
| boldrini | reference | OpenMax | auroc | 0.776 (0.692-0.853) | 12 |
| boldrini | reference | Mahalanobis (network) | caught | 72.2% (47.2%-97.2%) | 12 |
| boldrini | reference | Mahalanobis (network) | false_alarm | 16.0% (11.0%-22.2%) | 167 |
| boldrini | reference | Mahalanobis (network) | auroc | 0.910 (0.838-0.968) | 12 |
| boldrini | reference | Network confidence | caught | 75.0% (52.8%-91.7%) | 12 |
| boldrini | reference | Network confidence | false_alarm | 15.0% (10.8%-21.4%) | 167 |
| boldrini | reference | Network confidence | auroc | 0.890 (0.818-0.948) | 12 |
| boldrini | local N=100 | Confidence | false_alarm | 6.2% (no interval) |  |
| boldrini | local N=100 | Confidence | caught | 64.5% (30.3%-90.4%) | 12 |
| boldrini | local N=100 | Mahalanobis | false_alarm | 5.9% (no interval) |  |
| boldrini | local N=100 | Mahalanobis | caught | 58.8% (33.3%-83.3%) | 12 |
| boldrini | local N=100 | Single combined | false_alarm | 5.9% (no interval) |  |
| boldrini | local N=100 | Single combined | caught | 59.9% (34.1%-87.8%) | 12 |
| boldrini | local N=100 | 1D-SSA | false_alarm | 6.1% (no interval) |  |
| boldrini | local N=100 | 1D-SSA | caught | 37.2% (12.9%-62.4%) | 12 |
| boldrini | local N=100 | OpenMax | false_alarm | 6.2% (no interval) |  |
| boldrini | local N=100 | OpenMax | caught | 13.2% (1.0%-33.3%) | 12 |
| boldrini | local N=100 | Mahalanobis (network) | false_alarm | 5.9% (no interval) |  |
| boldrini | local N=100 | Mahalanobis (network) | caught | 60.9% (33.2%-84.4%) | 12 |
| boldrini | local N=100 | Network confidence | false_alarm | 6.2% (no interval) |  |
| boldrini | local N=100 | Network confidence | caught | 41.9% (18.1%-66.7%) | 12 |
| boldrini | local N=100 | Two thresholds | false_alarm | 7.1% (no interval) |  |
| boldrini | local N=100 | Two thresholds | caught | 79.5% (52.4%-98.1%) | 12 |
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
| GSE90496 hidden: ETMR | reference | Confidence | auroc | 1.000 (1.000-1.000) | 43 |
| GSE90496 hidden: ETMR | reference | Mahalanobis | caught | 100.0% (91.8%-100.0%)* | 43 |
| GSE90496 hidden: ETMR | reference | Mahalanobis | auroc | 0.998 (0.996-0.999) | 43 |
| GSE90496 hidden: ETMR | reference | Single combined | caught | 100.0% (91.8%-100.0%)* | 43 |
| GSE90496 hidden: ETMR | reference | Single combined | auroc | 0.998 (0.996-0.999) | 43 |
| GSE90496 hidden: ETMR | reference | 1D-SSA | caught | 97.7% (95.3%-100.0%) | 43 |
| GSE90496 hidden: ETMR | reference | 1D-SSA | auroc | 0.993 (0.989-0.996) | 43 |
| GSE90496 hidden: ETMR | reference | OpenMax | caught | 2.3% (0.0%-6.2%) | 43 |
| GSE90496 hidden: ETMR | reference | OpenMax | auroc | 0.843 (0.821-0.863) | 43 |
| GSE90496 hidden: ETMR | reference | Mahalanobis (network) | caught | 100.0% (91.8%-100.0%)* | 43 |
| GSE90496 hidden: ETMR | reference | Mahalanobis (network) | auroc | 0.999 (0.998-1.000) | 43 |
| GSE90496 hidden: ETMR | reference | Network confidence | caught | 10.9% (6.2%-16.3%) | 43 |
| GSE90496 hidden: ETMR | reference | Network confidence | auroc | 0.809 (0.777-0.839) | 43 |
| GSE90496 hidden: CNS NB, FOXR2 | reference | Confidence | caught | 100.0% (91.0%-100.0%)* | 39 |
| GSE90496 hidden: CNS NB, FOXR2 | reference | Confidence | auroc | 0.999 (0.998-1.000) | 39 |
| GSE90496 hidden: CNS NB, FOXR2 | reference | Mahalanobis | caught | 100.0% (91.0%-100.0%)* | 39 |
| GSE90496 hidden: CNS NB, FOXR2 | reference | Mahalanobis | auroc | 0.993 (0.989-0.996) | 39 |
| GSE90496 hidden: CNS NB, FOXR2 | reference | Single combined | caught | 100.0% (91.0%-100.0%)* | 39 |
| GSE90496 hidden: CNS NB, FOXR2 | reference | Single combined | auroc | 0.993 (0.989-0.996) | 39 |
| GSE90496 hidden: CNS NB, FOXR2 | reference | 1D-SSA | caught | 98.3% (94.9%-100.0%) | 39 |
| GSE90496 hidden: CNS NB, FOXR2 | reference | 1D-SSA | auroc | 0.991 (0.987-0.995) | 39 |
| GSE90496 hidden: CNS NB, FOXR2 | reference | OpenMax | caught | 3.4% (0.0%-12.0%) | 39 |
| GSE90496 hidden: CNS NB, FOXR2 | reference | OpenMax | auroc | 0.861 (0.841-0.880) | 39 |
| GSE90496 hidden: CNS NB, FOXR2 | reference | Mahalanobis (network) | caught | 100.0% (91.0%-100.0%)* | 39 |
| GSE90496 hidden: CNS NB, FOXR2 | reference | Mahalanobis (network) | auroc | 0.997 (0.995-0.999) | 39 |
| GSE90496 hidden: CNS NB, FOXR2 | reference | Network confidence | caught | 63.2% (49.6%-73.5%) | 39 |
| GSE90496 hidden: CNS NB, FOXR2 | reference | Network confidence | auroc | 0.952 (0.941-0.963) | 39 |
| GSE90496 hidden: HGNET, BCOR | reference | Confidence | caught | 100.0% (85.2%-100.0%)* | 23 |
| GSE90496 hidden: HGNET, BCOR | reference | Confidence | auroc | 1.000 (1.000-1.000) | 23 |
| GSE90496 hidden: HGNET, BCOR | reference | Mahalanobis | caught | 100.0% (85.2%-100.0%)* | 23 |
| GSE90496 hidden: HGNET, BCOR | reference | Mahalanobis | auroc | 0.997 (0.994-0.999) | 23 |
| GSE90496 hidden: HGNET, BCOR | reference | Single combined | caught | 100.0% (85.2%-100.0%)* | 23 |
| GSE90496 hidden: HGNET, BCOR | reference | Single combined | auroc | 0.997 (0.994-0.999) | 23 |
| GSE90496 hidden: HGNET, BCOR | reference | 1D-SSA | caught | 95.7% (84.1%-100.0%) | 23 |
| GSE90496 hidden: HGNET, BCOR | reference | 1D-SSA | auroc | 0.983 (0.975-0.990) | 23 |
| GSE90496 hidden: HGNET, BCOR | reference | OpenMax | caught | 2.9% (0.0%-10.1%) | 23 |
| GSE90496 hidden: HGNET, BCOR | reference | OpenMax | auroc | 0.825 (0.786-0.861) | 23 |
| GSE90496 hidden: HGNET, BCOR | reference | Mahalanobis (network) | caught | 100.0% (85.2%-100.0%)* | 23 |
| GSE90496 hidden: HGNET, BCOR | reference | Mahalanobis (network) | auroc | 0.997 (0.994-0.999) | 23 |
| GSE90496 hidden: HGNET, BCOR | reference | Network confidence | caught | 58.0% (43.5%-76.8%) | 23 |
| GSE90496 hidden: HGNET, BCOR | reference | Network confidence | auroc | 0.948 (0.930-0.964) | 23 |
| GSE90496 hidden: ATRT, MYC | reference | Confidence | caught | 17.2% (4.6%-34.5%) | 29 |
| GSE90496 hidden: ATRT, MYC | reference | Confidence | auroc | 0.885 (0.856-0.911) | 29 |
| GSE90496 hidden: ATRT, MYC | reference | Mahalanobis | caught | 100.0% (88.1%-100.0%)* | 29 |
| GSE90496 hidden: ATRT, MYC | reference | Mahalanobis | auroc | 0.986 (0.980-0.991) | 29 |
| GSE90496 hidden: ATRT, MYC | reference | Single combined | caught | 100.0% (88.1%-100.0%)* | 29 |
| GSE90496 hidden: ATRT, MYC | reference | Single combined | auroc | 0.986 (0.980-0.991) | 29 |
| GSE90496 hidden: ATRT, MYC | reference | 1D-SSA | caught | 70.1% (51.7%-86.2%) | 29 |
| GSE90496 hidden: ATRT, MYC | reference | 1D-SSA | auroc | 0.962 (0.949-0.973) | 29 |
| GSE90496 hidden: ATRT, MYC | reference | OpenMax | caught | 1.1% (0.0%-6.9%) | 29 |
| GSE90496 hidden: ATRT, MYC | reference | OpenMax | auroc | 0.832 (0.799-0.861) | 29 |
| GSE90496 hidden: ATRT, MYC | reference | Mahalanobis (network) | caught | 64.4% (50.6%-85.1%) | 29 |
| GSE90496 hidden: ATRT, MYC | reference | Mahalanobis (network) | auroc | 0.952 (0.935-0.969) | 29 |
| GSE90496 hidden: ATRT, MYC | reference | Network confidence | caught | 26.4% (12.6%-37.9%) | 29 |
| GSE90496 hidden: ATRT, MYC | reference | Network confidence | auroc | 0.864 (0.827-0.898) | 29 |
| GSE90496 hidden: ATRT, SHH | reference | Confidence | caught | 53.6% (35.5%-66.0%) | 46 |
| GSE90496 hidden: ATRT, SHH | reference | Confidence | auroc | 0.929 (0.908-0.947) | 46 |
| GSE90496 hidden: ATRT, SHH | reference | Mahalanobis | caught | 100.0% (92.3%-100.0%)* | 46 |
| GSE90496 hidden: ATRT, SHH | reference | Mahalanobis | auroc | 0.997 (0.995-0.999) | 46 |
| GSE90496 hidden: ATRT, SHH | reference | Single combined | caught | 100.0% (92.3%-100.0%)* | 46 |
| GSE90496 hidden: ATRT, SHH | reference | Single combined | auroc | 0.997 (0.995-0.999) | 46 |
| GSE90496 hidden: ATRT, SHH | reference | 1D-SSA | caught | 77.5% (63.0%-87.7%) | 46 |
| GSE90496 hidden: ATRT, SHH | reference | 1D-SSA | auroc | 0.952 (0.931-0.970) | 46 |
| GSE90496 hidden: ATRT, SHH | reference | OpenMax | caught | 27.5% (14.5%-42.8%) | 46 |
| GSE90496 hidden: ATRT, SHH | reference | OpenMax | auroc | 0.906 (0.881-0.928) | 46 |
| GSE90496 hidden: ATRT, SHH | reference | Mahalanobis (network) | caught | 94.9% (90.6%-99.3%) | 46 |
| GSE90496 hidden: ATRT, SHH | reference | Mahalanobis (network) | auroc | 0.988 (0.982-0.993) | 46 |
| GSE90496 hidden: ATRT, SHH | reference | Network confidence | caught | 29.7% (20.3%-39.9%) | 46 |
| GSE90496 hidden: ATRT, SHH | reference | Network confidence | auroc | 0.874 (0.851-0.895) | 46 |
| GSE90496 hidden: ATRT, TYR | reference | Confidence | caught | 1.8% (0.0%-5.4%) | 37 |
| GSE90496 hidden: ATRT, TYR | reference | Confidence | auroc | 0.736 (0.696-0.773) | 37 |
| GSE90496 hidden: ATRT, TYR | reference | Mahalanobis | caught | 95.5% (85.6%-100.0%) | 37 |
| GSE90496 hidden: ATRT, TYR | reference | Mahalanobis | auroc | 0.979 (0.971-0.986) | 37 |
| GSE90496 hidden: ATRT, TYR | reference | Single combined | caught | 90.1% (80.2%-96.4%) | 37 |
| GSE90496 hidden: ATRT, TYR | reference | Single combined | auroc | 0.972 (0.959-0.983) | 37 |
| GSE90496 hidden: ATRT, TYR | reference | 1D-SSA | caught | 75.7% (63.9%-86.5%) | 37 |
| GSE90496 hidden: ATRT, TYR | reference | 1D-SSA | auroc | 0.961 (0.944-0.975) | 37 |
| GSE90496 hidden: ATRT, TYR | reference | OpenMax | caught | 20.7% (9.0%-31.6%) | 37 |
| GSE90496 hidden: ATRT, TYR | reference | OpenMax | auroc | 0.866 (0.832-0.897) | 37 |
| GSE90496 hidden: ATRT, TYR | reference | Mahalanobis (network) | caught | 73.0% (56.8%-81.1%) | 37 |
| GSE90496 hidden: ATRT, TYR | reference | Mahalanobis (network) | auroc | 0.955 (0.942-0.967) | 37 |
| GSE90496 hidden: ATRT, TYR | reference | Network confidence | caught | 10.8% (4.5%-17.1%) | 37 |
| GSE90496 hidden: ATRT, TYR | reference | Network confidence | auroc | 0.719 (0.670-0.765) | 37 |
| GSE90496 hidden: HGNET, MN1 | reference | Confidence | caught | 100.0% (83.9%-100.0%)* | 21 |
| GSE90496 hidden: HGNET, MN1 | reference | Confidence | auroc | 1.000 (1.000-1.000) | 21 |
| GSE90496 hidden: HGNET, MN1 | reference | Mahalanobis | caught | 100.0% (83.9%-100.0%)* | 21 |
| GSE90496 hidden: HGNET, MN1 | reference | Mahalanobis | auroc | 0.994 (0.990-0.997) | 21 |
| GSE90496 hidden: HGNET, MN1 | reference | Single combined | caught | 100.0% (83.9%-100.0%)* | 21 |
| GSE90496 hidden: HGNET, MN1 | reference | Single combined | auroc | 0.994 (0.990-0.997) | 21 |
| GSE90496 hidden: HGNET, MN1 | reference | 1D-SSA | caught | 96.8% (90.5%-100.0%) | 21 |
| GSE90496 hidden: HGNET, MN1 | reference | 1D-SSA | auroc | 0.989 (0.982-0.994) | 21 |
| GSE90496 hidden: HGNET, MN1 | reference | OpenMax | caught | 3.2% (0.0%-9.5%) | 21 |
| GSE90496 hidden: HGNET, MN1 | reference | OpenMax | auroc | 0.817 (0.787-0.846) | 21 |
| GSE90496 hidden: HGNET, MN1 | reference | Mahalanobis (network) | caught | 98.4% (88.9%-100.0%) | 21 |
| GSE90496 hidden: HGNET, MN1 | reference | Mahalanobis (network) | auroc | 0.986 (0.980-0.992) | 21 |
| GSE90496 hidden: HGNET, MN1 | reference | Network confidence | caught | 74.6% (57.1%-84.1%) | 21 |
| GSE90496 hidden: HGNET, MN1 | reference | Network confidence | auroc | 0.959 (0.942-0.974) | 21 |
| GSE90496 hidden: EFT, CIC | reference | Confidence | caught | 100.0% (75.3%-100.0%)* | 13 |
| GSE90496 hidden: EFT, CIC | reference | Confidence | auroc | 0.998 (0.996-1.000) | 13 |
| GSE90496 hidden: EFT, CIC | reference | Mahalanobis | caught | 84.6% (64.1%-100.0%) | 13 |
| GSE90496 hidden: EFT, CIC | reference | Mahalanobis | auroc | 0.972 (0.954-0.986) | 13 |
| GSE90496 hidden: EFT, CIC | reference | Single combined | caught | 100.0% (75.3%-100.0%)* | 13 |
| GSE90496 hidden: EFT, CIC | reference | Single combined | auroc | 0.980 (0.972-0.988) | 13 |
| GSE90496 hidden: EFT, CIC | reference | 1D-SSA | caught | 94.9% (87.2%-100.0%) | 13 |
| GSE90496 hidden: EFT, CIC | reference | 1D-SSA | auroc | 0.988 (0.980-0.994) | 13 |
| GSE90496 hidden: EFT, CIC | reference | OpenMax | caught | 7.7% (0.0%-17.9%) | 13 |
| GSE90496 hidden: EFT, CIC | reference | OpenMax | auroc | 0.847 (0.817-0.879) | 13 |
| GSE90496 hidden: EFT, CIC | reference | Mahalanobis (network) | caught | 87.2% (69.2%-100.0%) | 13 |
| GSE90496 hidden: EFT, CIC | reference | Mahalanobis (network) | auroc | 0.977 (0.962-0.989) | 13 |
| GSE90496 hidden: EFT, CIC | reference | Network confidence | caught | 66.7% (41.0%-87.2%) | 13 |
| GSE90496 hidden: EFT, CIC | reference | Network confidence | auroc | 0.962 (0.941-0.980) | 13 |
| GSE90496 hidden: PLEX, PED A | reference | Confidence | caught | 37.8% (17.8%-62.2%) | 15 |
| GSE90496 hidden: PLEX, PED A | reference | Confidence | auroc | 0.918 (0.883-0.949) | 15 |
| GSE90496 hidden: PLEX, PED A | reference | Mahalanobis | caught | 86.7% (66.7%-100.0%) | 15 |
| GSE90496 hidden: PLEX, PED A | reference | Mahalanobis | auroc | 0.977 (0.953-0.994) | 15 |
| GSE90496 hidden: PLEX, PED A | reference | Single combined | caught | 86.7% (66.7%-100.0%) | 15 |
| GSE90496 hidden: PLEX, PED A | reference | Single combined | auroc | 0.964 (0.921-0.994) | 15 |
| GSE90496 hidden: PLEX, PED A | reference | 1D-SSA | caught | 75.6% (53.3%-93.3%) | 15 |
| GSE90496 hidden: PLEX, PED A | reference | 1D-SSA | auroc | 0.957 (0.934-0.978) | 15 |
| GSE90496 hidden: PLEX, PED A | reference | OpenMax | caught | 53.3% (31.1%-71.1%) | 15 |
| GSE90496 hidden: PLEX, PED A | reference | OpenMax | auroc | 0.946 (0.930-0.960) | 15 |
| GSE90496 hidden: PLEX, PED A | reference | Mahalanobis (network) | caught | 71.1% (51.1%-91.1%) | 15 |
| GSE90496 hidden: PLEX, PED A | reference | Mahalanobis (network) | auroc | 0.964 (0.947-0.979) | 15 |
| GSE90496 hidden: PLEX, PED A | reference | Network confidence | caught | 28.9% (11.1%-48.9%) | 15 |
| GSE90496 hidden: PLEX, PED A | reference | Network confidence | auroc | 0.855 (0.788-0.912) | 15 |
| GSE90496 hidden: PLEX, PED B | reference | Confidence | caught | 78.3% (65.2%-89.9%) | 46 |
| GSE90496 hidden: PLEX, PED B | reference | Confidence | auroc | 0.962 (0.944-0.978) | 46 |
| GSE90496 hidden: PLEX, PED B | reference | Mahalanobis | caught | 85.5% (75.4%-94.9%) | 46 |
| GSE90496 hidden: PLEX, PED B | reference | Mahalanobis | auroc | 0.977 (0.960-0.990) | 46 |
| GSE90496 hidden: PLEX, PED B | reference | Single combined | caught | 83.3% (73.2%-93.5%) | 46 |
| GSE90496 hidden: PLEX, PED B | reference | Single combined | auroc | 0.966 (0.943-0.987) | 46 |
| GSE90496 hidden: PLEX, PED B | reference | 1D-SSA | caught | 72.5% (57.2%-86.2%) | 46 |
| GSE90496 hidden: PLEX, PED B | reference | 1D-SSA | auroc | 0.952 (0.932-0.967) | 46 |
| GSE90496 hidden: PLEX, PED B | reference | OpenMax | caught | 31.2% (21.7%-43.5%) | 46 |
| GSE90496 hidden: PLEX, PED B | reference | OpenMax | auroc | 0.895 (0.873-0.915) | 46 |
| GSE90496 hidden: PLEX, PED B | reference | Mahalanobis (network) | caught | 89.1% (80.4%-96.4%) | 46 |
| GSE90496 hidden: PLEX, PED B | reference | Mahalanobis (network) | auroc | 0.981 (0.970-0.989) | 46 |
| GSE90496 hidden: PLEX, PED B | reference | Network confidence | caught | 54.3% (42.8%-65.2%) | 46 |
| GSE90496 hidden: PLEX, PED B | reference | Network confidence | auroc | 0.897 (0.853-0.933) | 46 |
| GSE90496 hidden: ATRT | reference | Confidence | caught | 100.0% (96.8%-100.0%)* | 112 |
| GSE90496 hidden: ATRT | reference | Confidence | auroc | 0.999 (0.998-1.000) | 112 |
| GSE90496 hidden: ATRT | reference | Mahalanobis | caught | 100.0% (96.8%-100.0%)* | 112 |
| GSE90496 hidden: ATRT | reference | Mahalanobis | auroc | 0.995 (0.993-0.997) | 112 |
| GSE90496 hidden: ATRT | reference | Single combined | caught | 100.0% (96.8%-100.0%)* | 112 |
| GSE90496 hidden: ATRT | reference | Single combined | auroc | 0.995 (0.993-0.997) | 112 |
| GSE90496 hidden: ATRT | reference | 1D-SSA | caught | 86.0% (77.7%-91.7%) | 112 |
| GSE90496 hidden: ATRT | reference | 1D-SSA | auroc | 0.973 (0.965-0.981) | 112 |
| GSE90496 hidden: ATRT | reference | OpenMax | caught | 4.5% (1.2%-9.5%) | 112 |
| GSE90496 hidden: ATRT | reference | OpenMax | auroc | 0.792 (0.768-0.816) | 112 |
| GSE90496 hidden: ATRT | reference | Mahalanobis (network) | caught | 99.7% (99.1%-100.0%) | 112 |
| GSE90496 hidden: ATRT | reference | Mahalanobis (network) | auroc | 0.994 (0.990-0.996) | 112 |
| GSE90496 hidden: ATRT | reference | Network confidence | caught | 71.1% (63.7%-78.6%) | 112 |
| GSE90496 hidden: ATRT | reference | Network confidence | auroc | 0.945 (0.929-0.959) | 112 |
| GSE90496 hidden: mean of hidden types | reference | Confidence | caught | 71.7% (69.0%-75.1%) | 312 |
| GSE90496 hidden: mean of hidden types | reference | Confidence | auroc | 0.948 (0.942-0.954) | 312 |
| GSE90496 hidden: mean of hidden types | reference | Mahalanobis | caught | 95.7% (92.6%-97.9%) | 312 |
| GSE90496 hidden: mean of hidden types | reference | Mahalanobis | auroc | 0.988 (0.985-0.991) | 312 |
| GSE90496 hidden: mean of hidden types | reference | Single combined | caught | 96.4% (93.8%-97.9%) | 312 |
| GSE90496 hidden: mean of hidden types | reference | Single combined | auroc | 0.986 (0.981-0.990) | 312 |
| GSE90496 hidden: mean of hidden types | reference | 1D-SSA | caught | 85.5% (81.5%-88.8%) | 312 |
| GSE90496 hidden: mean of hidden types | reference | 1D-SSA | auroc | 0.973 (0.969-0.977) | 312 |
| GSE90496 hidden: mean of hidden types | reference | OpenMax | caught | 14.4% (11.4%-17.4%) | 312 |
| GSE90496 hidden: mean of hidden types | reference | OpenMax | auroc | 0.857 (0.849-0.865) | 312 |
| GSE90496 hidden: mean of hidden types | reference | Mahalanobis (network) | caught | 88.9% (85.7%-91.9%) | 312 |
| GSE90496 hidden: mean of hidden types | reference | Mahalanobis (network) | auroc | 0.981 (0.978-0.984) | 312 |
| GSE90496 hidden: mean of hidden types | reference | Network confidence | caught | 45.0% (40.7%-48.5%) | 312 |
| GSE90496 hidden: mean of hidden types | reference | Network confidence | auroc | 0.889 (0.879-0.899) | 312 |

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
| GSE90496 mean of hidden types, caught: Mahalanobis - confidence | +24.0 pts (+20.0 pts to +27.0 pts) | 100.0% |
| GSE90496 mean of hidden types, caught: single combined - confidence | +24.7 pts (+21.2 pts to +27.2 pts) | 100.0% |
| GSE90496 mean of hidden types, AUROC: Mahalanobis - confidence | +0.040 (+0.035 to +0.045) | 100.0% |
| GSE90496 mean of hidden types, AUROC: Mahalanobis - OpenMax | +0.130 (+0.122 to +0.139) | 100.0% |
| GSE90496 hidden ATRT, TYR, caught: Mahalanobis - confidence | +93.7 pts (+83.8 pts to +99.1 pts) | 100.0% |
| Boldrini new types caught, local N=100: two thresholds - single combined | +19.6 pts (-1.4 pts to +43.2 pts) | 96.1% |
| Boldrini new types caught, local N=100: two thresholds - confidence | +15.0 pts (-10.3 pts to +45.3 pts) | 86.5% |
| Boldrini false alarms, reference threshold: confidence - Mahalanobis | +12.4 pts (+4.8 pts to +20.2 pts) | 99.7% |
