# New tumor types: recognising them from a few examples, and finding them

## Few examples: how many are needed to recognise a new type?

Recognised = share of the remaining tumors of the new type given its label (mean over draws, with the worst and best draw). Confident = also calibrated probability >= 0.9. False calls = average number of known-type tumors given the new label. Absorbed = average number of tumors of other, still-unknown types given the new label.

| New type | Examples added | Method | Recognised | Worst-best draw | Confident | False calls, other labs | False calls, same lab | Absorbed |
|---|---|---|---|---|---|---|---|---|
| PINNED | 1 | retrain | 93% | 77%-100% | 0% | 0.0 / 722 | - | 86.8 / 270 |
| PINNED | 1 | nearest | 81% | 38%-96% | - | 0.0 / 722 | - | 0.8 / 270 |
| PINNED | 2 | retrain | 100% | 100%-100% | 0% | 0.0 / 722 | - | 117.2 / 270 |
| PINNED | 2 | nearest | 97% | 96%-100% | - | 0.0 / 722 | - | 3.6 / 270 |
| PINNED | 3 | retrain | 100% | 100%-100% | 0% | 0.2 / 722 | - | 123.0 / 270 |
| PINNED | 3 | nearest | 98% | 96%-100% | - | 0.0 / 722 | - | 4.2 / 270 |
| PINNED | 5 | retrain | 100% | 100%-100% | 0% | 0.2 / 722 | - | 130.4 / 270 |
| PINNED | 5 | nearest | 97% | 95%-100% | - | 0.0 / 722 | - | 6.0 / 270 |
| PINNED | 10 | retrain | 100% | 100%-100% | 0% | 0.0 / 722 | - | 103.6 / 270 |
| PINNED | 10 | nearest | 100% | 100%-100% | - | 0.0 / 722 | - | 6.4 / 270 |
| EP300::BCOR | 1 | retrain | 52% | 32%-68% | 0% | 0.8 / 670 | 0.0 / 52 | 0.8 / 277 |
| EP300::BCOR | 1 | nearest | 59% | 11%-79% | - | 0.0 / 670 | 0.0 / 52 | 0.0 / 277 |
| EP300::BCOR | 2 | retrain | 81% | 72%-89% | 0% | 0.4 / 670 | 0.6 / 52 | 0.8 / 277 |
| EP300::BCOR | 2 | nearest | 60% | 28%-78% | - | 0.0 / 670 | 0.0 / 52 | 0.0 / 277 |
| EP300::BCOR | 3 | retrain | 88% | 82%-94% | 0% | 0.8 / 670 | 3.4 / 52 | 4.0 / 277 |
| EP300::BCOR | 3 | nearest | 75% | 65%-88% | - | 0.0 / 670 | 0.0 / 52 | 0.0 / 277 |
| EP300::BCOR | 5 | retrain | 96% | 93%-100% | 0% | 0.8 / 670 | 4.2 / 52 | 7.2 / 277 |
| EP300::BCOR | 5 | nearest | 81% | 73%-93% | - | 0.0 / 670 | 0.0 / 52 | 0.0 / 277 |
| EP300::BCOR | 10 | retrain | 96% | 90%-100% | 0% | 0.6 / 670 | 6.2 / 52 | 0.0 / 277 |
| EP300::BCOR | 10 | nearest | 88% | 80%-100% | - | 0.0 / 670 | 0.0 / 52 | 0.0 / 277 |

## Discovery: do flagged tumors group into their true types?

372 flagged tumors (297 of new types, 75 false alarms of known types) formed 12 clusters, 9 of them candidate new types. Unclustered: 30% of new-type tumors, 33% of false alarms. Agreement of clusters with true new groups (adjusted Rand index): 0.30.

| Group | Status | Flagged | In its main cluster | Unclustered | Cluster purity | Candidate? |
|---|---|---|---|---|---|---|
| Non-CNS: Neuroblastoma | novel | 68 | 93% | 7% | 48% | yes |
| Non-CNS: rhabdomyosarcoma | novel | 67 | 21% | 64% | 100% | yes |
| Non-CNS: Adrenocortical tumor | novel | 42 | 69% | 31% | 48% | yes |
| PINNED (new pineal tumor) | novel | 27 | 89% | 11% | 100% | yes |
| Non-CNS: Osteosarcoma | novel | 21 | 95% | 5% | 48% | yes |
| CNS tumor, EP300::BCOR fusion | novel | 20 | 95% | 5% | 90% | yes |
| Non-CNS: desmoplastic small round cell tumor | novel | 12 | 17% | 83% | 48% | yes |
| Non-CNS: synovial sarcoma | novel | 10 | 100% | 0% | 91% | yes |
| Non-CNS: myoepithelial tumor | novel | 9 | 11% | 78% | 48% | yes |
| Non-CNS: infantile fibrosarcoma | novel | 6 | 83% | 17% | 48% | yes |
| Medulloblastoma, non-WNT/non-SHH | known | 16 | 88% | 12% | 100% | no |
| Medulloblastoma, SHH-activated | known | 9 | 100% | 0% | 100% | no |
| Control brain | known | 8 | 100% | 0% | 100% | yes |
| atypical teratoid/rhabdoid tumor | known | 8 | 62% | 38% | 100% | no |
| HGNET, MN1 | known | 7 | 71% | 29% | 100% | yes |
| Pineoblastoma | known | 7 | 100% | 0% | 100% | yes |
| Supratentorial ependymoma, ZFTA-fusion positive | known | 5 | 0% | 100% | - | no |

| Cluster | Size | Main group (share) | Arrays | Nearest member r | Nearest reference r | Candidate? |
|---|---|---|---|---|---|---|
| 0 | 21 | CNS tumor, EP300::BCOR fusion (90%) | unknown (21) | 0.75 | 0.68 | yes |
| 1 | 8 | Control brain (100%) | unknown (8) | 0.95 | 0.91 | yes |
| 2 | 5 | atypical teratoid/rhabdoid tumor (100%) | unknown (5) | 0.75 | 0.76 | no |
| 3 | 14 | Medulloblastoma, non-WNT/non-SHH (100%) | unknown (14) | 0.66 | 0.76 | no |
| 4 | 9 | Medulloblastoma, SHH-activated (100%) | unknown (9) | 0.66 | 0.69 | no |
| 5 | 24 | PINNED (new pineal tumor) (100%) | EPIC (17); EPICv2 (4); 450K (3) | 0.75 | 0.53 | yes |
| 6 | 7 | Pineoblastoma (100%) | unknown (7) | 0.88 | 0.77 | yes |
| 7 | 5 | HGNET, MN1 (100%) | unknown (5) | 0.75 | 0.70 | yes |
| 8 | 8 | Non-CNS: rhabdomyosarcoma (100%) | unknown (8) | 0.78 | 0.41 | yes |
| 9 | 14 | Non-CNS: rhabdomyosarcoma (100%) | unknown (14) | 0.78 | 0.33 | yes |
| 10 | 132 | Non-CNS: Neuroblastoma (48%) | unknown (132) | 0.84 | 0.62 | yes |
| 11 | 11 | Non-CNS: synovial sarcoma (91%) | unknown (11) | 0.79 | 0.50 | yes |
